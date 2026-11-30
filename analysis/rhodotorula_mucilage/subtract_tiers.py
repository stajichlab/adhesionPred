"""Tier A and Tier B subtraction on the OrthoFinder orthogroups (plan Step 2, first pass).

Plan: docs/superpowers/plans/2026-11-28-rhodotorula-mucilage-candidate-discovery.md

Classes come from the build_orthofinder_input manifest: 'muc' = focal proteomes labelled R. mucilaginosa,
'rhodo' = the other focal Rhodotorula (including aff. mucilaginosa), 'outgroup' = BFD proteomes.
  * Tier A: orthogroups with R. mucilaginosa members and no other Rhodotorula member.
  * Tier B: orthogroups with Rhodotorula (muc or rhodo) members and no outgroup member.
  * Both: A and B together, the strictest class.
An orthogroup counts only if it is present in at least --min-muc of the mucilaginosa proteomes (Tier A) or
--min-focal of the focal species (Tier B); unassigned genes are single-gene groups and are listed apart,
because a gene missing from every other proteome may be an annotation difference, not biology.

This is a first pass on proteomes alone. The proteomes come from two annotation pipelines, so a candidate
is not an orphan until the assembly-level search (miniprot/tblastn against every other assembly) agrees.

    python3 analysis/rhodotorula_mucilage/subtract_tiers.py --orthogroups Orthogroups.tsv \
        --unassigned Orthogroups_UnassignedGenes.tsv --manifest of_input.manifest.tsv --out-dir DIR
"""

import argparse
import csv
import os
import sys

MUC = "Rhodotorula mucilaginosa"


class SubtractError(Exception):
    pass


def classify(manifest_rows):
    """Map orthofinder column name (file stem + '.proteins' minus '.fa') to its class."""
    out = {}
    for r in manifest_rows:
        col = r["file"][: -len(".fa")]
        if r["tier"] == "outgroup":
            out[col] = "outgroup"
        elif r["species"] == MUC:
            out[col] = "muc"
        else:
            out[col] = "rhodo"
    return out


def read_groups(path, classes):
    """Yield (group_id, {column: [genes]}) from an OrthoFinder orthogroups table."""
    with open(path, newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader)
        cols = header[1:]
        missing = [c for c in cols if c not in classes]
        if missing:
            raise SubtractError(f"columns not in manifest: {missing[:3]}")
        for row in reader:
            genes = {}
            for col, cell in zip(cols, row[1:]):  # noqa: B905 (HPCC python3 is older than 3.10)
                items = [g.strip() for g in cell.split(", ") if g.strip()]
                if items:
                    genes[col] = items
            yield row[0], genes


def summarize(group_id, genes, classes, species_of):
    present = {"muc": set(), "rhodo": set(), "outgroup": set()}
    count = {"muc": 0, "rhodo": 0, "outgroup": 0}
    for col, items in genes.items():
        k = classes[col]
        present[k].add(col)
        count[k] += len(items)
    return {
        "group": group_id,
        "n_muc_proteomes": len(present["muc"]),
        "n_rhodo_species": len({species_of[c] for c in present["rhodo"]}),
        "n_outgroup_species": len({species_of[c] for c in present["outgroup"]}),
        "genes_muc": count["muc"],
        "genes_rhodo": count["rhodo"],
        "genes_outgroup": count["outgroup"],
    }


def flags(s, min_muc, min_focal):
    focal_species = s["n_rhodo_species"] + (1 if s["n_muc_proteomes"] else 0)
    tier_a = s["n_muc_proteomes"] >= min_muc and s["n_rhodo_species"] == 0
    tier_b = focal_species >= min_focal and s["n_outgroup_species"] == 0
    return tier_a, tier_b


def run(orthogroups, unassigned, manifest_rows, out_dir, min_muc=3, min_focal=3):
    classes = classify(manifest_rows)
    species_of = {r["file"][: -len(".fa")]: r["species"] for r in manifest_rows}
    os.makedirs(out_dir)
    totals = {"groups": 0, "A": 0, "B": 0, "both": 0}
    with (
        open(os.path.join(out_dir, "group_summary.tsv"), "w", newline="") as gs,
        open(os.path.join(out_dir, "candidate_genes.tsv"), "w", newline="") as cg,
    ):
        w = csv.writer(gs, delimiter="\t", lineterminator="\n")
        c = csv.writer(cg, delimiter="\t", lineterminator="\n")
        w.writerow(
            "group n_muc_proteomes n_rhodo_species n_outgroup_species genes_muc genes_rhodo genes_outgroup tier_A tier_B".split()
        )
        c.writerow("gene proteome class group tier_A tier_B".split())
        for gid, genes in read_groups(orthogroups, classes):
            s = summarize(gid, genes, classes, species_of)
            a, b = flags(s, min_muc, min_focal)
            totals["groups"] += 1
            totals["A"] += a
            totals["B"] += b
            totals["both"] += a and b
            w.writerow([*[s[k] for k in list(s)], int(a), int(b)])
            if a or b:
                for col, items in genes.items():
                    if classes[col] != "outgroup":
                        for g in items:
                            c.writerow([g, col, classes[col], gid, int(a), int(b)])
    singles = {"muc": 0, "rhodo": 0, "outgroup": 0}
    with open(os.path.join(out_dir, "unassigned_focal.tsv"), "w", newline="") as handle:
        u = csv.writer(handle, delimiter="\t", lineterminator="\n")
        u.writerow("gene proteome class".split())
        for _gid, genes in read_groups(unassigned, classes):
            for col, items in genes.items():
                singles[classes[col]] += len(items)
                if classes[col] != "outgroup":
                    for g in items:
                        u.writerow([g, col, classes[col]])
    totals["unassigned"] = singles
    return totals


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--orthogroups", required=True)
    p.add_argument("--unassigned", required=True)
    p.add_argument("--manifest", required=True)
    p.add_argument("--out-dir", required=True)
    p.add_argument("--min-muc", type=int, default=3)
    p.add_argument("--min-focal", type=int, default=3)
    args = p.parse_args(argv)
    if os.path.exists(args.out_dir):
        print(f"FATAL: {args.out_dir} exists; nothing is overwritten", file=sys.stderr)
        raise SystemExit(1)
    with open(args.manifest, newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    print(run(args.orthogroups, args.unassigned, rows, args.out_dir, args.min_muc, args.min_focal))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
