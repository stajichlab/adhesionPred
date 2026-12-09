"""Pick proteomes from Fungi_BFD and extract their signal-peptide proteins for embedding. Standard library only.

  select_secreted.py --bfd /bigdata/.../Fungi_BFD --out DIR --n-species 50 --seed 1

Species are the `Genus_species` part of the proteome file names; one proteome per species is kept (the first in
sorted order). The pilot draws N distinct genera at random (seeded) and takes one species from each, so the
sample is spread over genera rather than over the few genera with thousands of strains.

Output: secreted.faa (ids `<proteome>|<protein>`), cleavage.tsv (id, cleavage = last residue of the signal peptide),
manifest.tsv (per proteome: proteins, secreted, status). A proteome without a SignalP gff3 is listed with
status `no_signalp` and skipped, never guessed.
"""

import argparse
import gzip
import random
from pathlib import Path

SUFFIX = ".proteins.fa.gz"


def species_of(name):
    """`Genus_species` of a proteome file name (strain and further parts dropped)."""
    parts = name[: -len(SUFFIX)].split("_")
    return "_".join(parts[:2])


def pick_one_per_species(names):
    """{species: first proteome file name in sorted order}."""
    out = {}
    for n in sorted(names):
        out.setdefault(species_of(n), n)
    return out


def sample_species(per_species, n, seed):
    """n species from n distinct genera, drawn with a seeded generator (or all genera if fewer)."""
    by_genus = {}
    for sp in sorted(per_species):
        by_genus.setdefault(sp.split("_")[0], []).append(sp)
    rng = random.Random(seed)
    genera = sorted(by_genus)
    rng.shuffle(genera)
    return sorted(rng.choice(by_genus[g]) for g in genera[:n])


def read_signal_peptides(gff3_path):
    """{protein id: cleavage} from a SignalP 6 gff3 (first word of column 1; end of the signal_peptide feature)."""
    out = {}
    with gzip.open(gff3_path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) >= 5 and f[2] == "signal_peptide":
                out[f[0].split()[0]] = int(f[4])
    return out


def read_fasta_gz(path):
    pid, parts = None, []
    with gzip.open(path, "rt") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if pid is not None:
                    yield pid, "".join(parts)
                pid, parts = line[1:].split()[0], []
            elif pid is not None:
                parts.append(line.strip())
    if pid is not None:
        yield pid, "".join(parts)


def signalp_index(bfd):
    """{locus-tag prefix: gff3 path} for every SignalP result in the canonical store (results/function/signalp/<bucket>/)."""
    index = {}
    for p in (Path(bfd) / "results" / "function" / "signalp").glob("*/*.signalp.gff3.gz"):
        index[p.name.split(".")[0]] = p
    return index


def locus_prefix(protein_id):
    """`FE9C2CC8` from `FE9C2CC8_000027-T1` (the key of the canonical result files)."""
    return protein_id.split("_")[0]


SCOPES = ("sample", "all-species", "all-proteomes", "list")


def choose_proteomes(names, scope, n_species=50, seed=1, listed=None):
    """Proteome file names to embed.

    sample: the pilot, n_species genera drawn at random, one species each.
    all-species: one proteome per species (the first in sorted order), every species.
    all-proteomes: every proteome file (strains included).
    list: exactly the file names in listed (must all exist in names).
    """
    if scope not in SCOPES:
        raise ValueError(f"scope must be one of {SCOPES}, got {scope!r}")
    if scope == "list":
        if not listed:
            raise ValueError("scope list needs proteome file names")
        missing = sorted(set(listed) - set(names))
        if missing:
            raise ValueError(f"not in input/pep: {missing[:5]}")
        return sorted(set(listed))
    per = pick_one_per_species(names)
    if scope == "sample":
        return [per[sp] for sp in sample_species(per, n_species, seed)]
    if scope == "all-species":
        return [per[sp] for sp in sorted(per)]
    return sorted(names)


def signalp_index_dir(path):
    """{locus-tag prefix: gff3 path} for SignalP gff3 files in one folder (outside the shared store)."""
    return {p.name.split(".")[0]: p for p in Path(path).glob("*.signalp.gff3.gz")}


def run(bfd, out, n_species, seed, scope="sample", listed=None, signalp_extra=None):
    names = [p.name for p in (Path(bfd) / "input" / "pep").iterdir() if p.name.endswith(SUFFIX)]
    todo = choose_proteomes(names, scope, n_species, seed, listed)
    index = signalp_index(bfd)
    if signalp_extra:
        index.update(signalp_index_dir(signalp_extra))
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    rows = []
    with open(out / "secreted.faa", "w") as fa, open(out / "cleavage.tsv", "w") as cl:
        cl.write("id\tcleavage\n")
        for name in todo:
            stem = name[: -len(SUFFIX)]
            records = list(read_fasta_gz(Path(bfd) / "input" / "pep" / name))
            sp_path = index.get(locus_prefix(records[0][0])) if records else None
            if sp_path is None:
                rows.append((stem, len(records), 0, "no_signalp"))
                continue
            sig = read_signal_peptides(sp_path)
            n_all = n_sec = 0
            for pid, seq in records:
                n_all += 1
                if pid in sig and seq:
                    n_sec += 1
                    uid = f"{stem}|{pid}"
                    fa.write(
                        f">{uid}\n"
                        + "\n".join(seq[i : i + 80] for i in range(0, len(seq), 80))
                        + "\n"
                    )
                    cl.write(f"{uid}\t{sig[pid]}\n")
            rows.append((stem, n_all, n_sec, "ok"))
    with open(out / "manifest.tsv", "w") as mf:
        mf.write("proteome\tproteins\tsecreted\tstatus\n")
        for r in rows:
            mf.write("\t".join(map(str, r)) + "\n")
    return rows


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--bfd", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--n-species", type=int, default=50, help="sample scope only")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument(
        "--scope",
        choices=SCOPES,
        default="sample",
        help="sample (pilot), all-species (one proteome per species), all-proteomes, list (with --proteomes)",
    )
    ap.add_argument(
        "--proteomes", help="file of proteome file names, one per line (sets scope to list)"
    )
    ap.add_argument(
        "--signalp-extra",
        help="folder of extra SignalP gff3 files (<prefix>.signalp.gff3.gz), used with the shared store",
    )
    a = ap.parse_args(argv)
    listed = None
    scope = a.scope
    if a.proteomes:
        listed = [line.strip() for line in open(a.proteomes) if line.strip()]
        scope = "list"
    rows = run(a.bfd, a.out, a.n_species, a.seed, scope, listed, a.signalp_extra)
    ok = [r for r in rows if r[3] == "ok"]
    print(
        f"{len(ok)} proteomes, {sum(r[2] for r in ok)} secreted of {sum(r[1] for r in ok)} proteins; {len(rows) - len(ok)} skipped"
    )


if __name__ == "__main__":
    main()
