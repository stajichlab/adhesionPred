"""Is a protein set present in a genome? Summarises miniprot PAF output per target genome.

For every query protein the best alignment (by positive residues, tag np:i) gives query coverage and positive fraction;
a query counts as present when coverage >= 0.5 and positive fraction >= 0.3 (the thresholds of assembly_support.py).
Output: one row per target genome with the number of queries present, and a per-query table.

    python3 presence_check.py --paf-dir DIR --queries q.faa --out summary.tsv --per-query per_query.tsv
"""

import argparse
import csv
import glob
import os

COV, POS = 0.5, 0.3


def best_hits(paf_path):
    best = {}
    with open(paf_path) as handle:
        for line in handle:
            f = line.rstrip("\n").split("\t")
            if len(f) < 12:
                continue
            qlen = int(f[1])
            np_ = next((int(t[5:]) for t in f[12:] if t.startswith("np:i:")), 0)
            cov = (int(f[3]) - int(f[2])) / qlen
            cur = best.get(f[0])
            if cur is None or np_ / qlen > cur[1]:
                best[f[0]] = (cov, np_ / qlen)
    return best


def present(hit):
    return hit is not None and hit[0] >= COV and hit[1] >= POS


def read_ids(path):
    with open(path) as handle:
        return [ln[1:].split()[0] for ln in handle if ln.startswith(">")]


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    for name in ("paf-dir", "queries", "out", "per-query"):
        p.add_argument("--" + name, required=True)
    args = p.parse_args(argv)
    queries = read_ids(args.queries)
    hits = {
        os.path.basename(f)[:-4]: best_hits(f)
        for f in sorted(glob.glob(os.path.join(args.paf_dir, "*.paf")))
    }
    with open(args.out, "w", newline="") as h:
        w = csv.writer(h, delimiter="\t", lineterminator="\n")
        w.writerow(["target", "queries", "present"])
        for t, b in hits.items():
            w.writerow([t, len(queries), sum(present(b.get(q)) for q in queries)])
    with open(args.per_query, "w", newline="") as h:
        w = csv.writer(h, delimiter="\t", lineterminator="\n")
        w.writerow(["query"] + [f"{t}_cov/pos" for t in hits])
        for q in queries:
            w.writerow(
                [q] + [f"{b[q][0]:.2f}/{b[q][1]:.2f}" if q in b else "-" for b in hits.values()]
            )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
