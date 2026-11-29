"""Pick the focal Rhodotorula proteomes for the OrthoFinder run, by rules declared in the plan.

Plan: docs/superpowers/plans/2026-11-28-rhodotorula-mucilage-candidate-discovery.md ("Genome set").

Rules (declared before looking at which genomes pass):
  * Source is the Rodeo proteome set (funannotate predictions): genomes.csv gives the current species
    labels (they were relabelled on 2026-10-04, so the proteome file names are not trusted for species),
    BUSCO fungi_odb12 protein summaries give quality.
  * Only genus Rhodotorula. Rodeo's own outgroups (Cystobasidium, Pseudomicrostroma, Curvibasidium,
    Sporobolomyces) are left to the BFD outgroup set.
  * A proteome needs BUSCO complete >= --min-complete.
  * Hybrid or inflated proteomes (more than --max-proteins, or BUSCO duplicated above 10 percent) are
    not used unless a
    species has nothing else; then the best one is taken and flagged.
  * One proteome per non-mucilaginosa species or lineage: highest BUSCO complete, ties to fewer duplicated.
  * R. mucilaginosa: the reference strain, then the best proteome of each population cluster of the
    population-genomics project that the reference does not already cover.

    python3 analysis/rhodotorula_mucilage/focal_set.py --genomes genomes.csv --pep-dir input/pep \
        --busco-dir results/genome_stats/BUSCO_protein --pop Rmuc_PopAssigned.csv --out OUT.tsv
"""

import argparse
import csv
import os
import re
import sys

BUSCO_LINE = re.compile(r"C:([\d.]+)%\[S:([\d.]+)%,D:([\d.]+)%\]")
MUC = "Rhodotorula mucilaginosa"
REFERENCE = "NRRL_Y-2510"
COLUMNS = "proteome species strain pop n_proteins busco_complete busco_duplicated role flag".split()


class FocalError(Exception):
    pass


def parse_busco(text):
    match = BUSCO_LINE.search(text)
    if not match:
        return None
    return float(match.group(1)), float(match.group(3))


def count_fasta(path):
    n = 0
    with open(path) as handle:
        for line in handle:
            if line.startswith(">"):
                n += 1
    return n


HAP_SUFFIX = re.compile(r"_hap\d+$")


def match_strain(name, strains):
    """The genomes.csv row whose strain ends the proteome name (longest match wins)."""
    name = HAP_SUFFIX.sub("", name)
    best = None
    for species, strain in strains:
        if name.endswith("_" + strain.replace(" ", "_")) and (
            best is None or len(strain) > len(best[1])
        ):
            best = (species, strain)
    return best


def load(genomes_csv, pep_dir, busco_dirs, pop_csv):
    with open(genomes_csv, newline="", encoding="utf-8-sig") as handle:
        strains = [(r["Species"], r["Strain"]) for r in csv.DictReader(handle)]
    with open(pop_csv, newline="", encoding="utf-8-sig") as handle:
        pops = {r["Strain"]: r["Pop"] for r in csv.DictReader(handle)}
    rows = []
    for fname in sorted(os.listdir(pep_dir)):
        if not fname.endswith(".proteins.fa"):
            continue
        name = fname[: -len(".proteins.fa")]
        hit = match_strain(name, strains)
        busco = None
        for busco_dir in busco_dirs:
            bpath = os.path.join(busco_dir, f"{name}.BUSCO_summary.fungi_odb12.txt")
            if busco is None and os.path.exists(bpath):
                with open(bpath) as handle:
                    busco = parse_busco(handle.read())
        rows.append(
            {
                "proteome": name,
                "species": hit[0] if hit else None,
                "strain": hit[1] if hit else None,
                "pop": pops.get(hit[1], "") if hit else "",
                "n_proteins": count_fasta(os.path.join(pep_dir, fname)),
                "busco": busco,
            }
        )
    return rows


def is_flagged(row, max_proteins, max_dup=10.0):
    """Inflated or doubled: too many proteins, or BUSCO duplicated above max_dup percent."""
    dup = row["busco"][1] if row["busco"] else 0.0
    return row["n_proteins"] > max_proteins or dup > max_dup


def better(row):
    c, d = row["busco"]
    return (-c, d, row["proteome"])


def select(rows, min_complete=90.0, max_proteins=9000, exclude=(), drop_flagged=False):
    """Return (chosen, notes). Chosen rows get 'role' and 'flag'."""
    eligible = [
        r
        for r in rows
        if r["proteome"] not in exclude
        and r["species"]
        and r["species"].startswith("Rhodotorula ")
        and r["busco"] is not None
        and r["busco"][0] >= min_complete
    ]
    notes = {"no_species": sum(r["species"] is None for r in rows)}
    chosen = []

    def best(pool):
        clean = [r for r in pool if not is_flagged(r, max_proteins)]
        if clean:
            return min(clean, key=better), ""
        if pool and not drop_flagged:
            return min(pool, key=better), "inflated_or_hybrid"
        return None, ""

    by_species = {}
    for r in eligible:
        by_species.setdefault(r["species"], []).append(r)
    for species in sorted(by_species):
        if species == MUC:
            continue
        pick, flag = best(by_species[species])
        if pick is None:
            continue
        chosen.append({**pick, "role": "species_rep", "flag": flag})

    muc = by_species.get(MUC, [])
    ref = [r for r in muc if r["strain"] == REFERENCE]
    covered = set()
    if ref:
        chosen.append(
            {
                **ref[0],
                "role": "reference",
                "flag": "inflated_or_hybrid" if is_flagged(ref[0], max_proteins) else "",
            }
        )
        covered.add(ref[0]["pop"])
    else:
        notes["reference_missing"] = REFERENCE
    pops = sorted({r["pop"] for r in muc if r["pop"]})
    for pop in pops:
        if pop in covered:
            continue
        pick, flag = best([r for r in muc if r["pop"] == pop])
        if pick is None:
            notes.setdefault("pops_without_clean_proteome", []).append(pop)
            continue
        chosen.append({**pick, "role": "pop_rep", "flag": flag})
    notes["muc_without_pop"] = sum(1 for r in muc if not r["pop"])
    return chosen, notes


def write(path, chosen):
    with open(path, "w", newline="") as handle:
        out = csv.writer(handle, delimiter="\t", lineterminator="\n")
        out.writerow(COLUMNS)
        for r in chosen:
            out.writerow(
                [
                    r["proteome"],
                    r["species"],
                    r["strain"],
                    r["pop"],
                    r["n_proteins"],
                    r["busco"][0],
                    r["busco"][1],
                    r["role"],
                    r["flag"],
                ]
            )


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--genomes", required=True)
    p.add_argument("--pep-dir", required=True)
    p.add_argument(
        "--busco-dir", required=True, action="append", help="repeatable; first match wins"
    )
    p.add_argument("--pop", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--min-complete", type=float, default=90.0)
    p.add_argument("--max-proteins", type=int, default=9000)
    p.add_argument(
        "--drop-flagged",
        action="store_true",
        help="leave out species and clusters whose only proteomes are inflated or doubled",
    )
    p.add_argument(
        "--exclude", action="append", default=[], help="proteome name to drop (repeatable)"
    )
    args = p.parse_args(argv)
    if os.path.exists(args.out):
        print(f"FATAL: {args.out} exists; nothing is overwritten", file=sys.stderr)
        raise SystemExit(1)
    rows = load(args.genomes, args.pep_dir, args.busco_dir, args.pop)
    chosen, notes = select(
        rows, args.min_complete, args.max_proteins, set(args.exclude), args.drop_flagged
    )
    write(args.out, chosen)
    print(f"proteomes read: {len(rows)}; selected {len(chosen)}; notes: {notes}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
