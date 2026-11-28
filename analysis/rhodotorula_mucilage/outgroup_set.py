"""Pick the Tier B outgroup proteomes from the BFD table, by rules declared in the plan.

Plan: docs/superpowers/plans/2026-11-28-rhodotorula-mucilage-candidate-discovery.md ("Genome set").

Rules (declared before looking at which genomes pass):
  * Pucciniomycotina only; the focal genus (Rhodotorula) is NOT an outgroup, it is handled separately.
  * No metagenome-assembled or uncultured material (names with bin, MAG, CONCOCT, metaWRAP, uncultured).
  * A proteome must reach `--min-complete` BUSCO completeness (fungi_odb12, protein mode). The gate is
    chosen from the printed distribution, not guessed: run once with --report-only, read it, then rerun.
  * One genome per species, the highest BUSCO complete (ties go to fewer duplicated).
  * At most `--per-genus` genomes per genus and `--per-order-cap` for orders in ORDER_CAPS (Pucciniales
    proteomes are large and annotated differently, so they get a small cap).

BUSCO summaries are named by LOCUSTAG inside hashed directories, so the tree is walked once.

    python3 analysis/rhodotorula_mucilage/outgroup_set.py --samples samples.csv \
        --busco-root results/genome_stats/BUSCO_protein --out OUT.tsv [--min-complete 90]
"""

import argparse
import csv
import os
import re
import sys

BUSCO_LINE = re.compile(r"C:([\d.]+)%\[S:([\d.]+)%,D:([\d.]+)%\],F:([\d.]+)%,M:([\d.]+)%")
MAG_WORDS = re.compile(r"(bin[._]|_bin|\bMAG\b|_MAG|CONCOCT|metaWRAP|uncultured)", re.I)
ORDER_CAPS = {"Pucciniales": 3}
FOCAL_GENUS = "Rhodotorula"


class OutgroupError(Exception):
    pass


def parse_busco(text):
    """Return dict of complete/single/duplicated/fragmented/missing percentages, or None."""
    match = BUSCO_LINE.search(text)
    if not match:
        return None
    c, s, d, f, m = (float(x) for x in match.groups())
    return {"complete": c, "single": s, "duplicated": d, "fragmented": f, "missing": m}


def is_mag(row):
    blob = " ".join(row.get(k, "") for k in ("ASMID", "SPECIES_IN", "STRAIN", "SPECIES"))
    return bool(MAG_WORDS.search(blob))


def index_busco(root):
    """Map LOCUSTAG to the path of its BUSCO summary, walking the hashed tree once."""
    found = {}
    for directory, _dirs, files in os.walk(root):
        for name in files:
            if name.endswith(".txt") and ".BUSCO_summary" in name:
                found[name.split(".")[0]] = os.path.join(directory, name)
    return found


def load_candidates(samples_path, busco_paths):
    """Pucciniomycotina rows with BUSCO attached; rows without a summary are kept, flagged."""
    out = []
    with open(samples_path, newline="") as fh:
        for row in csv.DictReader(fh):
            if row.get("SUBPHYLUM") != "Pucciniomycotina":
                continue
            busco = None
            path = busco_paths.get(row.get("LOCUSTAG", ""))
            if path:
                with open(path) as bh:
                    busco = parse_busco(bh.read())
            row = dict(row)
            row["busco"] = busco
            row["mag"] = is_mag(row)
            out.append(row)
    return out


def select(rows, min_complete, per_genus=4, per_order_caps=None):
    """Apply the declared rules. Returns (selected rows, reasons dict for every excluded row count)."""
    caps = ORDER_CAPS if per_order_caps is None else per_order_caps
    reasons = {"focal_genus": 0, "mag": 0, "no_busco": 0, "below_gate": 0, "no_species": 0}
    pool = []
    for r in rows:
        if r.get("GENUS") == FOCAL_GENUS:
            reasons["focal_genus"] += 1
        elif r["mag"]:
            reasons["mag"] += 1
        elif r["busco"] is None:
            reasons["no_busco"] += 1
        elif r["busco"]["complete"] < min_complete:
            reasons["below_gate"] += 1
        elif not r.get("SPECIES"):
            reasons["no_species"] += 1
        else:
            pool.append(r)
    best = {}
    for r in pool:
        key = r["SPECIES"]
        rank = (r["busco"]["complete"], -r["busco"]["duplicated"])
        if key not in best or rank > best[key][0]:
            best[key] = (rank, r)
    ordered = sorted(
        (v[1] for v in best.values()), key=lambda r: (-r["busco"]["complete"], r["SPECIES"])
    )
    chosen, genus_n, order_n = [], {}, {}
    for r in ordered:
        genus, order = r.get("GENUS", ""), r.get("ORDER", "")
        if genus and genus_n.get(genus, 0) >= per_genus:
            continue
        if order in caps and order_n.get(order, 0) >= caps[order]:
            continue
        genus_n[genus] = genus_n.get(genus, 0) + 1
        order_n[order] = order_n.get(order, 0) + 1
        chosen.append(r)
    return chosen, reasons


def distribution(rows):
    """BUSCO complete percentiles over non-MAG, non-focal Pucciniomycotina, to choose the gate from."""
    vals = sorted(
        r["busco"]["complete"]
        for r in rows
        if r["busco"] and not r["mag"] and r.get("GENUS") != FOCAL_GENUS
    )
    if not vals:
        raise OutgroupError("no genome with a BUSCO summary")
    pick = lambda q: vals[min(len(vals) - 1, int(q * len(vals)))]  # noqa: E731
    return {"n": len(vals), **{f"p{int(q * 100)}": pick(q) for q in (0.05, 0.1, 0.25, 0.5, 0.75)}}


COLUMNS = ["ASMID", "SPECIES", "STRAIN", "CLASS", "ORDER", "GENUS", "LOCUSTAG"]


def write(path, rows):
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow([*COLUMNS, "busco_complete", "busco_duplicated"])
        for r in rows:
            w.writerow(
                [r.get(c, "") for c in COLUMNS] + [r["busco"]["complete"], r["busco"]["duplicated"]]
            )


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--samples", required=True)
    p.add_argument("--busco-root", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--min-complete", type=float)
    p.add_argument("--per-genus", type=int, default=4)
    p.add_argument(
        "--report-only", action="store_true", help="print the BUSCO distribution and stop"
    )
    args = p.parse_args(argv)
    if os.path.exists(args.out):
        print(f"FATAL: {args.out} exists; nothing is overwritten", file=sys.stderr)
        raise SystemExit(1)
    rows = load_candidates(args.samples, index_busco(args.busco_root))
    print(
        f"pucciniomycotina rows: {len(rows)}; with BUSCO: {sum(r['busco'] is not None for r in rows)}"
    )
    print("distribution:", distribution(rows))
    if args.report_only:
        return 0
    if args.min_complete is None:
        print("FATAL: --min-complete is required (read the distribution first)", file=sys.stderr)
        raise SystemExit(1)
    chosen, reasons = select(rows, args.min_complete, per_genus=args.per_genus)
    write(args.out, chosen)
    print(f"selected {len(chosen)} genomes; excluded before species pick: {reasons}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
