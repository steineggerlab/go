#!/usr/bin/env python3
"""
folddisco_tax_exclusion.py - Taxonomic exclusion of Folddisco hits.

For every hit, LCA(query taxid, target taxid) is computed on the NCBI tree. Tracing up
from the LCA (LCA included) to the root, if a node of rank R is met, query and target
share rank R and the hit is excluded from the rank-R output. Otherwise it is kept.

Rules
  - Ranks default: species genus phylum domain (NCBI rank names).
  - Viruses (taxid 10239, rank 'acellular root') is treated as a domain node, like
    Bacteria / Archaea / Eukaryota (rank 'domain' in current taxdump; 'superkingdom'
    in older dumps is accepted as domain too).
  - Cumulative: sharing a lower rank implies sharing every higher requested rank, even
    when the lineage skips that rank (e.g. 'Pseudomonas sp. CBS3' has no genus node, so a
    same-species hit is still excluded from the genus output).
  - A rank missing from the query lineage excludes nothing by itself.
  - Hits whose target taxid is unknown are kept in every output (cannot be decided).
  - Merged taxids are resolved with merged.dmp.
  This keeps  out_domain <= out_phylum <= out_genus <= out_species  for every query.

Input: Folddisco query output TSVs (one file per query, header line, first column tid,
e.g. AF-P56868-F1-model_v4). Folddisco output has no query or taxid column, so
  - the query id is taken from the file name (--query-from-filename regex, group 1),
  - target accession is parsed from tid (--target-regex, group 1),
  - accession -> taxid comes from --acc2tax: TSV accession<TAB>taxid, or a TSV with a
    header naming "accession" and "taxid" columns (e.g. an extract of UniProt OX lines).

Output: OUT_DIR/results_<rank>/<same file name>, with 4 columns appended:
  target_taxid, lca_taxid, lca_name, lca_rank        plus OUT_DIR/tax_exclusion.log

Parallelism: one worker process per input file; taxonomy is loaded once and shared
by fork (copy-on-write).

example
  python3 folddisco_tax_exclusion.py --taxdmp ncbi_taxonomy \
      --acc2tax sprot_accession_taxid.tsv --input-dir results --out-dir . \
      --query-from-filename '^M\\d+_(.+)\\.tsv$' --workers 16
"""
import argparse
import glob
import os
import re
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed

VIRUSES = "10239"
ACC2TAX, LINEAGE, RANK, NAME = {}, {}, {}, {}
CFG = {}


def load(taxdmp, acc2tax_path, extra_query_tax):
    merged = {}
    mp = os.path.join(taxdmp, "merged.dmp")
    if os.path.exists(mp):
        with open(mp) as f:
            for l in f:
                p = l.split("\t|\t")
                merged[p[0].strip()] = p[1].split("\t")[0].strip()
    parent, rank = {}, {}
    with open(os.path.join(taxdmp, "nodes.dmp")) as f:
        for l in f:
            p = l.split("\t|\t", 3)
            parent[p[0]] = p[1]
            rank[p[0]] = "domain" if p[2] == "superkingdom" else p[2]
    rank[VIRUSES] = "domain"
    fix = lambda t: merged.get(t, t)
    with open(acc2tax_path) as f:
        first = f.readline().rstrip("\n").split("\t")
        low = [c.lower() for c in first]
        if "taxid" in low:  # header: use named columns (accession defaults to the first column)
            ia = low.index("accession") if "accession" in low else 0
            it = low.index("taxid")
            lines = f
        else:  # no header: accession<TAB>taxid
            ia, it = 0, 1
            lines = [("\t".join(first))] + list(f)
        for l in lines:
            p = l.rstrip("\n").split("\t")
            if len(p) <= max(ia, it) or not p[it].isdigit():
                continue
            t = fix(p[it])
            if t in parent:
                ACC2TAX[p[ia]] = t
    for q, t in extra_query_tax.items():
        t = fix(t)
        if t in parent:
            ACC2TAX[q] = t
    for t in set(ACC2TAX.values()):
        lin, x = [], t
        while True:
            lin.append(x)
            RANK[x] = rank[x]
            if x == "1" or parent[x] == x:
                break
            x = parent[x]
        LINEAGE[t] = lin
    np_ = os.path.join(taxdmp, "names.dmp")
    if os.path.exists(np_):
        need = set(RANK)
        with open(np_) as f:
            for l in f:
                p = l.split("\t|\t")
                if p[0] in need and p[3].startswith("scientific name"):
                    NAME[p[0]] = p[1]


def lca(q, t):
    qs = set(LINEAGE[q])
    for x in LINEAGE[t]:
        if x in qs:
            return x
    return "1"


def classify(q_tax, t_tax, ranks):
    """-> (appended columns, set of ranks the pair shares = ranks to exclude from)"""
    a = lca(q_tax, t_tax)
    up = LINEAGE[q_tax][LINEAGE[q_tax].index(a):]  # LCA and its ancestors
    met = {RANK[x] for x in up}
    shared = set()
    for i, r in enumerate(ranks):  # ranks ordered low -> high
        if r in met:
            shared.update(ranks[i:])  # cumulative
            break
    return f"\t{t_tax}\t{a}\t{NAME.get(a, '')}\t{RANK.get(a, '')}", shared


def process(src):
    ranks, out_dir = CFG["ranks"], CFG["out_dir"]
    name = os.path.basename(src)
    m = CFG["qre"].search(name)
    qid = m.group(1) if m else name
    q_tax = ACC2TAX.get(qid)
    outs = {r: open(os.path.join(out_dir, f"results_{r}", name + ".tmp"), "w", buffering=1 << 20) for r in ranks}
    kept = dict.fromkeys(ranks, 0)
    cache, rows, unknown = {}, 0, 0
    with open(src) as fi:
        header = fi.readline().rstrip("\n") + "\ttarget_taxid\tlca_taxid\tlca_name\tlca_rank\n"
        for o in outs.values():
            o.write(header)
        for line in fi:
            rows += 1
            tid = line[:line.index("\t")]
            c = cache.get(tid)
            if c is None:
                tm = CFG["tre"].search(tid)
                t_tax = ACC2TAX.get(tm.group(1) if tm else tid)
                if t_tax is None or q_tax is None:
                    c = ("\t\t\t\t", set(), True)
                else:
                    c = classify(q_tax, t_tax, ranks) + (False,)
                cache[tid] = c
            extra, shared, unk = c
            unknown += unk
            row = line.rstrip("\n") + extra + "\n"
            for r in ranks:
                if r not in shared:
                    outs[r].write(row)
                    kept[r] += 1
    for r, o in outs.items():
        o.close()
        os.replace(os.path.join(out_dir, f"results_{r}", name + ".tmp"), os.path.join(out_dir, f"results_{r}", name))
    return name, qid, q_tax, rows, unknown, kept


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--taxdmp", required=True, help="NCBI taxdump dir (nodes.dmp, names.dmp, merged.dmp)")
    ap.add_argument("--acc2tax", required=True, help="TSV accession<TAB>taxid for targets (and queries)")
    ap.add_argument("--qtax", default=None, help="optional TSV query_id<TAB>taxid (overrides --acc2tax for queries)")
    ap.add_argument("--input-dir", required=True, help="dir of Folddisco result TSVs (one per query)")
    ap.add_argument("--out-dir", required=True, help="writes OUT_DIR/results_<rank>/")
    ap.add_argument("--ranks", nargs="+", default=["species", "genus", "phylum", "domain"],
                    help="ranks, any order (sorted low -> high internally)")
    ap.add_argument("--query-from-filename", default=r"^(?:M\d+_)?(.+?)\.tsv$",
                    help="regex; group 1 = query id in --acc2tax/--qtax (default strips 'M####_' and '.tsv')")
    ap.add_argument("--target-regex", default=r"^AF-(.+?)-F\d+",
                    help="regex on tid; group 1 = target accession (default AFDB ids)")
    ap.add_argument("--glob", default="*.tsv")
    ap.add_argument("--workers", type=int, default=16)
    a = ap.parse_args()

    order = ["species", "genus", "family", "order", "class", "phylum", "kingdom", "domain"]
    ranks = sorted(a.ranks, key=lambda r: order.index(r) if r in order else len(order))
    qtax = {}
    if a.qtax:
        with open(a.qtax) as f:
            for l in f:
                p = l.rstrip("\n").split("\t")
                if len(p) >= 2 and p[1].isdigit():
                    qtax[p[0]] = p[1]
    print("loading taxonomy ...", file=sys.stderr)
    load(a.taxdmp, a.acc2tax, qtax)
    CFG.update(ranks=ranks, out_dir=a.out_dir, qre=re.compile(a.query_from_filename), tre=re.compile(a.target_regex))
    for r in ranks:
        os.makedirs(os.path.join(a.out_dir, f"results_{r}"), exist_ok=True)
    files = sorted(glob.glob(os.path.join(a.input_dir, a.glob)))
    tot = {"rows": 0, "unknown": 0, **dict.fromkeys(ranks, 0)}
    with ProcessPoolExecutor(max_workers=a.workers) as ex, open(os.path.join(a.out_dir, "tax_exclusion.log"), "w") as log:
        log.write("file\tquery_id\tquery_taxid\trows\tunknown_target_tax\t" + "\t".join(f"kept_{r}" for r in ranks) + "\n")
        futs = [ex.submit(process, f) for f in files]
        for i, fut in enumerate(as_completed(futs), 1):
            name, qid, q, rows, unk, kept = fut.result()
            log.write(f"{name}\t{qid}\t{q or ''}\t{rows}\t{unk}\t" + "\t".join(str(kept[r]) for r in ranks) + "\n")
            tot["rows"] += rows; tot["unknown"] += unk
            for r in ranks:
                tot[r] += kept[r]
            if i % 100 == 0:
                print(f"{i}/{len(files)}", file=sys.stderr, flush=True)
        log.write(f"TOTAL\t\t\t{tot['rows']}\t{tot['unknown']}\t" + "\t".join(str(tot[r]) for r in ranks) + "\n")
    print("rows", tot["rows"], "unknown_target_tax", tot["unknown"],
          " ".join(f"kept_{r}={tot[r]}" for r in ranks))


if __name__ == "__main__":
    main()
