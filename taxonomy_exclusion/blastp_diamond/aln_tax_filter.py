"""
aln_tax_filter.py — Filter alignment hits by shared taxonomy rank.

For each taxonomic rank, writes a separate output file containing only hits
where the query and target do NOT share ancestry at that rank (i.e. the
same-taxonomy hits are removed / "ablated").

Parallelism: taxonomy and query_info are loaded once in the main process and
shared via fork (copy-on-write). Each rank worker reads the alignment file
independently — option A+B mix.
"""

import argparse
import os
import re
from multiprocessing import Pool


_ACELLULAR_NAMES = {"acellular root"}

# ---------------------------------------------------------------------------
# Shared state populated by pool initializer (fork-inherited, zero-copy)
# ---------------------------------------------------------------------------
_parent_map = None
_query_info = None
_id_pattern = None


def _init_worker(parent_map, query_info, id_pattern_str):
    global _parent_map, _query_info, _id_pattern
    _parent_map  = parent_map
    _query_info  = query_info
    _id_pattern  = re.compile(id_pattern_str) if id_pattern_str else None


def load_taxonomy(taxdmp_dir):
    nodes_path  = os.path.join(taxdmp_dir, "nodes.dmp")
    names_path  = os.path.join(taxdmp_dir, "names.dmp")
    merged_path = os.path.join(taxdmp_dir, "merged.dmp")
    parent_map, rank_map, name_map = {}, {}, {}

    with open(nodes_path, "r") as f:
        for line in f:
            parts = line.split("|")
            tid, pid, rank = parts[0].strip(), parts[1].strip(), parts[2].strip()
            parent_map[tid], rank_map[tid] = pid, rank

    if os.path.exists(names_path):
        with open(names_path, "r") as f:
            for line in f:
                parts = line.split("|")
                tid, name, name_class = parts[0].strip(), parts[1].strip(), parts[3].strip()
                if name_class == "scientific name":
                    name_map[tid] = name.lower()

    if os.path.exists(merged_path):
        with open(merged_path, "r") as f:
            for line in f:
                parts = line.split("|")
                parent_map[parts[0].strip()] = parts[1].strip()
    return parent_map, rank_map, name_map

def get_lca(tax1, tax2, parent_map):
    if tax1 == tax2: return tax1
    path1 = set()
    curr = tax1
    while curr in parent_map:
        path1.add(curr)
        if curr == parent_map[curr]: break
        curr = parent_map[curr]
    curr = tax2
    while curr in parent_map:
        if curr in path1: return curr
        if curr == parent_map[curr]: break
        curr = parent_map[curr]
    return "1"

def is_ancestor(potential_ancestor, child, parent_map):
    """Return True if potential_ancestor is an ancestor of (or equal to) child."""
    curr = child
    while curr in parent_map:
        if curr == potential_ancestor: return True
        if curr == parent_map[curr]: break
        curr = parent_map[curr]
    return False

# ---------------------------------------------------------------------------
# Per-rank worker: reads alignment independently, writes one output file
# ---------------------------------------------------------------------------
def _process_rank(task):
    rank, alignment, output, out_ext, tax_col, drop_extra_cols = task
    out_path = f"{output}{rank}{out_ext}"

    with open(alignment, "r") as f_in, open(out_path, "w") as f_out:
        for line in f_in:
            cols = line.rstrip("\n").split("\t")
            q_id_raw = cols[0]
            t_id_raw = cols[1]
            q_key = _id_pattern.search(q_id_raw).group(1) if _id_pattern else q_id_raw
            if q_key not in _query_info:
                continue
            t_tax = cols[tax_col]
            q_tax, q_lineage = _query_info[q_key]
            if q_id_raw == t_id_raw:
                # self-hit: always same taxonomy at every rank, regardless of
                # whether lineage lookup below succeeds.
                is_ablated = True
            else:
                lca = get_lca(q_tax, t_tax, _parent_map)
                q_rank_node = q_lineage.get(rank)
                # Unknown lineage must default to "ablate" (exclude), not
                # "keep" -- a row we can't verify as a *different* taxon
                # should never be treated as safely different.
                is_ablated = is_ancestor(q_rank_node, lca, _parent_map) if q_rank_node else True
            if not is_ablated:
                if drop_extra_cols:
                    # tsv2db-compatible: keep only columns before tax_col
                    # (drops taxid/go so downstream tsv2db doesn't choke on them)
                    end = tax_col if tax_col >= 0 else len(cols) + tax_col
                    f_out.write("\t".join(cols[:end]) + "\n")
                else:
                    f_out.write(line)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--taxdmp",    required=True, help="NCBI taxdmp directory (nodes.dmp, merged.dmp)")
    parser.add_argument("--qtax",      required=True, help="TSV: query_id<tab>taxid")
    parser.add_argument("--alignment", required=True, help="Alignment result file (m8 format)")
    parser.add_argument("--output",    required=True, help="Output prefix; one file per rank is created")
    parser.add_argument("--ranks",     nargs="+",
                        default=["phylum", "class", "order", "family", "genus", "species"],
                        help="Taxonomic ranks to filter on (default: phylum class order family genus species)")
    parser.add_argument("--out-ext",   default="",
                        help="Extension appended to each per-rank output file (default: none)")
    parser.add_argument("--tax-col",   type=int, default=-2,
                        help="Column index of taxid in alignment file, 0-based, negative OK (default: -2)")
    parser.add_argument("--drop-extra-cols", action="store_true", default=False,
                        help="Write only columns before --tax-col (drops taxid/go) so the "
                             "output is directly tsv2db-compatible")
    parser.add_argument("--query-id-regex", default=None,
                        help="Regex with one capture group to extract the lookup key from query IDs.")
    parser.add_argument("--log",       default=None, help="Optional log file path (single-process only)")
    parser.add_argument("--workers",   type=int, default=None,
                        help="Number of parallel workers (default: number of ranks)")
    args = parser.parse_args()

    ranks = args.ranks

    print("Loading taxonomy...")
    parent_map, rank_map, name_map = load_taxonomy(args.taxdmp)

    print("Building query lineage cache...")
    query_info = {}
    with open(args.qtax, "r") as f:
        for line in f:
            row = line.strip().split("\t")
            if len(row) < 2: continue
            q_id, q_tax = row[0], row[1]
            lineage = {}
            curr = q_tax
            while curr in parent_map:
                r = rank_map.get(curr)
                if r in ranks:
                    lineage[r] = curr
                elif "domain" in ranks and "domain" not in lineage \
                        and (r == "superkingdom" or name_map.get(curr) in _ACELLULAR_NAMES):
                    lineage["domain"] = curr
                if curr == parent_map[curr]: break
                curr = parent_map[curr]
            query_info[q_id] = (q_tax, lineage)

    tasks = [
        (rank, args.alignment, args.output, args.out_ext, args.tax_col, args.drop_extra_cols)
        for rank in ranks
    ]
    n_workers = args.workers or len(ranks)

    print(f"Processing alignment ({n_workers} workers, one per rank)...")
    with Pool(
        processes=n_workers,
        initializer=_init_worker,
        initargs=(parent_map, query_info, args.query_id_regex),
    ) as pool:
        pool.map(_process_rank, tasks)

    print("Done.")

if __name__ == "__main__":
    main()
