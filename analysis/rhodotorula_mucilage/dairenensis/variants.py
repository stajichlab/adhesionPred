"""Strain-vs-reference variants from nucmer alignments, with coding effects, and which variants separate phenotype groups.

Input: one `show-snps -ClrT` file per strain (named STRAIN.snps) made against one reference assembly, the reference
FASTA and its funannotate GFF3. Output: variants.tsv (every SNP and indel inside a CDS), gene_summary.tsv and
shared_matrix.tsv (variants shared by each pair of strains, a relatedness measure).

Limits: assembly-to-assembly calls (no read support), so repeats and collapsed regions give false variants; only 1-to-1
alignments are used; several SNPs in one codon are classified one at a time; transcripts whose first CDS has phase
other than 0 are left unclassified; standard genetic code.

    python3 variants.py --ref ref.fa --gff ref.gff3 --snps-dir DIR --out OUT_DIR \
        --wrinkle DBVPG_3769,DBVPG_3771 --nonwrinkle DBVPG_3768,DBVPG_3770 [--exclude-strains X,Y]
"""

import argparse
import csv
import os
import re
import sys

BASES = "TCAG"
AMINO = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON = {
    a + b + c: AMINO[i]
    for i, (a, b, c) in enumerate((x, y, z) for x in BASES for y in BASES for z in BASES)
}
COMP = str.maketrans("ACGTacgt", "TGCAtgca")
HIGH = ("missense", "nonsense", "stop_lost", "frameshift", "inframe_indel")


def read_fasta(path):
    seqs, name, parts = {}, None, []
    with open(path) as handle:
        for line in handle:
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(parts)
                name, parts = line[1:].split()[0], []
            else:
                parts.append(line.strip())
    if name is not None:
        seqs[name] = "".join(parts)
    return seqs


def n50(seqs):
    lengths = sorted((len(s) for s in seqs.values()), reverse=True)
    half, total = sum(lengths) / 2, 0
    for n in lengths:
        total += n
        if total >= half:
            return n
    return 0


def parse_snps(path):
    """Return (snps, indels): snps are (chrom, pos, ref, alt); indels are (chrom, pos, kind, length), pos = first
    reference base affected (deletion) or the reference base before the insertion."""
    snps, raw = [], []
    with open(path) as handle:
        for line in handle:
            f = line.rstrip("\n").split("\t")
            if len(f) < 8 or not f[0].isdigit() or len(f[1]) != 1 or len(f[2]) != 1:
                continue
            chrom, pos, ref, alt = f[-2], int(f[0]), f[1].upper(), f[2].upper()
            if ref in "ACGT" and alt in "ACGT":
                snps.append((chrom, pos, ref, alt))
            elif alt == ".":
                raw.append((chrom, pos, "del"))
            elif ref == ".":
                raw.append((chrom, pos, "ins"))
    indels, run = [], None
    for chrom, pos, kind in sorted(raw):
        if (
            run
            and run[0] == chrom
            and run[2] == kind
            and (pos == run[1] + 1 if kind == "del" else pos == run[1])
        ):
            run = (chrom, pos, kind, run[3], run[4] + 1)
        else:
            if run:
                indels.append((run[0], run[3], run[2], run[4]))
            run = (chrom, pos, kind, pos, 1)
    if run:
        indels.append((run[0], run[3], run[2], run[4]))
    return snps, indels


def read_cds(path):
    """{transcript: (chrom, strand, first_phase, [(start, end), ...] in transcript order, gene)}"""
    tx = {}
    with open(path) as handle:
        for line in handle:
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "CDS":
                continue
            m = re.search(r"Parent=([^;]+)", f[8])
            if not m:
                continue
            tid = m.group(1)
            rec = tx.setdefault(tid, [f[0], f[6], []])
            rec[2].append((int(f[3]), int(f[4]), f[7]))
    out = {}
    for tid, (chrom, strand, ex) in tx.items():
        ex.sort(reverse=(strand == "-"))
        gene = re.sub(r"-T\d+$", "", tid)
        out[tid] = (chrom, strand, ex[0][2], [(s, e) for s, e, _ in ex], gene)
    return out


def index_cds(cds):
    """{chrom: [(start, end, transcript)]} for overlap lookups."""
    idx = {}
    for tid, (chrom, _strand, _ph, exons, _g) in cds.items():
        for s, e in exons:
            idx.setdefault(chrom, []).append((s, e, tid))
    for v in idx.values():
        v.sort()
    return idx


def hits(idx, chrom, pos, end=None):
    end = pos if end is None else end
    return sorted({t for s, e, t in idx.get(chrom, []) if s <= end and e >= pos})


def cds_sequence(genome, chrom, strand, exons):
    seq = "".join(genome[chrom][s - 1 : e] for s, e in sorted(exons))
    return seq.translate(COMP)[::-1].upper() if strand == "-" else seq.upper()


def snp_effect(genome, cds, tid, pos, ref, alt):
    chrom, strand, phase, exons, _gene = cds[tid]
    if phase != "0":
        return "unclassified", ""
    offset = 0
    for s, e in exons:
        if s <= pos <= e:
            offset += (e - pos) if strand == "-" else (pos - s)
            break
        offset += e - s + 1
    seq = cds_sequence(genome, chrom, strand, exons)
    i = offset - offset % 3
    codon = seq[i : i + 3]
    if len(codon) < 3:
        return "unclassified", ""
    r, a = (ref.translate(COMP), alt.translate(COMP)) if strand == "-" else (ref, alt)
    if codon[offset % 3] != r:
        return "unclassified", ""
    new = codon[: offset % 3] + a + codon[offset % 3 + 1 :]
    aa0, aa1 = CODON.get(codon, "X"), CODON.get(new, "X")
    if aa0 == aa1:
        return "synonymous", f"{aa0}{i // 3 + 1}{aa1}"
    kind = "nonsense" if aa1 == "*" else "stop_lost" if aa0 == "*" else "missense"
    return kind, f"{aa0}{i // 3 + 1}{aa1}"


def strain_variants(snps, indels, genome, cds, idx):
    """Rows (chrom, pos, ref, alt, transcript, gene, effect, change) for variants inside a CDS."""
    rows = []
    for chrom, pos, ref, alt in snps:
        for tid in hits(idx, chrom, pos):
            eff, chg = snp_effect(genome, cds, tid, pos, ref, alt)
            rows.append((chrom, pos, ref, alt, tid, cds[tid][4], eff, chg))
    for chrom, pos, kind, n in indels:
        end = pos + n - 1 if kind == "del" else pos + 1
        for tid in hits(idx, chrom, pos, end):
            eff = "inframe_indel" if n % 3 == 0 else "frameshift"
            rows.append(
                (chrom, pos, "-" if kind == "del" else "+", f"{kind}{n}", tid, cds[tid][4], eff, "")
            )
    return rows


def separating(variants, wrinkle, other):
    """Genes with a high-impact variant in every wrinkle strain and in no other strain; and the same at identical alleles."""
    by_gene = {}
    for strain, rows in variants.items():
        for chrom, pos, _ref, alt, _t, gene, eff, _c in rows:
            if eff in HIGH:
                by_gene.setdefault(gene, {}).setdefault(strain, set()).add((chrom, pos, alt))
    out = []
    for gene, per in sorted(by_gene.items()):
        if not all(s in per for s in wrinkle) or any(s in per for s in other):
            continue
        same = set.intersection(*(per[s] for s in wrinkle))
        out.append((gene, len(same)))
    return out


def shared_matrix(allelic):
    names = sorted(allelic)
    return names, [[len(allelic[a] & allelic[b]) for b in names] for a in names]


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    for name in ("ref", "gff", "snps-dir", "out"):
        p.add_argument("--" + name, required=True)
    p.add_argument("--wrinkle", required=True)
    p.add_argument("--nonwrinkle", required=True)
    p.add_argument("--exclude-strains", default="")
    args = p.parse_args(argv)
    if os.path.exists(args.out):
        print(f"FATAL: {args.out} exists; nothing is overwritten", file=sys.stderr)
        return 1
    wrinkle = [s for s in args.wrinkle.split(",") if s]
    other = [s for s in args.nonwrinkle.split(",") if s]
    skip = set(args.exclude_strains.split(","))
    genome = read_fasta(args.ref)
    cds = read_cds(args.gff)
    idx = index_cds(cds)
    variants, allelic = {}, {}
    for fn in sorted(os.listdir(args.snps_dir)):
        if not fn.endswith(".snps") or fn[:-5] in skip:
            continue
        strain = fn[:-5]
        snps, indels = parse_snps(os.path.join(args.snps_dir, fn))
        variants[strain] = strain_variants(snps, indels, genome, cds, idx)
        allelic[strain] = {("s", c, p_, a) for c, p_, _r, a in snps} | {
            ("i", c, p_, f"{k}{n}") for c, p_, k, n in indels
        }
        print(f"{strain}: {len(snps)} SNPs, {len(indels)} indels, {len(variants[strain])} in CDS")
    missing = [s for s in wrinkle + other if s not in variants]
    if missing:
        print(f"FATAL: no variants file for {missing}", file=sys.stderr)
        return 1
    os.makedirs(args.out)
    with open(os.path.join(args.out, "variants.tsv"), "w", newline="") as h:
        w = csv.writer(h, delimiter="\t", lineterminator="\n")
        w.writerow("strain chrom pos ref alt transcript gene effect change".split())
        for strain, rows in sorted(variants.items()):
            for r in rows:
                w.writerow([strain, *r])
    with open(os.path.join(args.out, "gene_summary.tsv"), "w", newline="") as h:
        w = csv.writer(h, delimiter="\t", lineterminator="\n")
        w.writerow(
            [
                "gene",
                "n_wrinkle_strains_high",
                "n_other_strains_high",
                "identical_alleles_in_all_wrinkle",
            ]
        )
        per_gene = {}
        for strain, rows in variants.items():
            for r in rows:
                if r[6] in HIGH:
                    per_gene.setdefault(r[5], set()).add(strain)
        sep = dict(separating(variants, wrinkle, other))
        for gene, strains in sorted(per_gene.items()):
            nw = len(strains & set(wrinkle))
            if nw:
                w.writerow([gene, nw, len(strains & set(other)), sep.get(gene, "")])
    names, mat = shared_matrix(allelic)
    with open(os.path.join(args.out, "shared_matrix.tsv"), "w", newline="") as h:
        w = csv.writer(h, delimiter="\t", lineterminator="\n")
        w.writerow([""] + names)
        for n_, row in zip(names, mat):  # noqa: B905
            w.writerow([n_] + row)
    print(f"separating genes: {len(separating(variants, wrinkle, other))}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
