"""Orthogroups whose copy number separates two groups of strains (a within-species OrthoFinder run).

Reads Orthogroups.GeneCount.tsv (and Orthogroups_UnassignedGenes.tsv, which holds strain-private genes) and reports, per
group, whether every strain of the first set differs from every strain of the second: absent in one set, or a higher
copy number in one set. Strains are matched by the substring in the OrthoFinder column name (for example DBVPG_3769).

    python3 pangenome_groups.py --counts GeneCount.tsv [--unassigned UnassignedGenes.tsv] \
        --a DBVPG_3769,DBVPG_3771 --b DBVPG_3768,DBVPG_3770 --out FILE
"""

import argparse
import csv


def read_counts(path):
    with open(path, newline="") as handle:
        rows = list(csv.reader(handle, delimiter="\t"))
    head = rows[0]
    cols = [c for c in head[1:] if c != "Total"]
    return {r[0]: {c: int(r[1 + i] or 0) for i, c in enumerate(cols)} for r in rows[1:]}


def read_unassigned(path):
    with open(path, newline="") as handle:
        rows = list(csv.reader(handle, delimiter="\t"))
    cols = rows[0][1:]
    return {
        r[0]: {
            c: len([g for g in (r[1 + i] if 1 + i < len(r) else "").split(", ") if g])
            for i, c in enumerate(cols)
        }
        for r in rows[1:]
    }


def column_for(columns, strain):
    hits = [c for c in columns if strain in c]
    if len(hits) != 1:
        raise ValueError(f"{strain!r} matches {len(hits)} columns: {hits}")
    return hits[0]


def classify(counts, a_cols, b_cols):
    a = [counts[c] for c in a_cols]
    b = [counts[c] for c in b_cols]
    if max(a) == 0 and min(b) >= 1:
        return "absent_in_A"
    if max(b) == 0 and min(a) >= 1:
        return "absent_in_B"
    if min(a) > max(b):
        return "more_copies_in_A"
    if min(b) > max(a):
        return "more_copies_in_B"
    return ""


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--counts", required=True)
    p.add_argument("--unassigned")
    p.add_argument("--a", required=True, help="strains of set A (for example the wrinkle strains)")
    p.add_argument("--b", required=True)
    p.add_argument("--out", required=True)
    args = p.parse_args(argv)
    table = read_counts(args.counts)
    if args.unassigned:
        table.update(read_unassigned(args.unassigned))
    columns = list(next(iter(table.values())))
    a_cols = [column_for(columns, s) for s in args.a.split(",")]
    b_cols = [column_for(columns, s) for s in args.b.split(",")]
    n = 0
    with open(args.out, "w", newline="") as handle:
        w = csv.writer(handle, delimiter="\t", lineterminator="\n")
        w.writerow(["group", "class"] + a_cols + b_cols)
        for og, counts in sorted(table.items()):
            cls = classify(counts, a_cols, b_cols)
            if cls:
                n += 1
                w.writerow([og, cls] + [counts[c] for c in a_cols + b_cols])
    print(f"groups separating A from B: {n}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
