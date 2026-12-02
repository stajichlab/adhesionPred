#!/usr/bin/bash -l
#SBATCH --job-name=dair_blockpres
#SBATCH --partition=intel
#SBATCH --cpus-per-task=4
#SBATCH --mem=8gb
#SBATCH --time=01:00:00
#SBATCH --output=%x.%j.log
# Are the R. dairenensis DBVPG 3773 accessory-scaffold genes (scaffold_53, and the part of scaffold_27 that does not align to
# DBVPG 3768) present in each genome, or only unannotated? miniprot of those proteins plus 60 control genes against every
# strain's assembly. Needs the nucmer coords of DBVPG 3773 against 3768 (variants_ref3768/DBVPG_3773.coords).
# Submit (after the owner's go-ahead):  OUT=/path/new HERE=.../code COORDS=.../DBVPG_3773.coords sbatch .../block_presence.sbatch
set -euo pipefail
OUT=${OUT:?}; HERE=${HERE:?}; COORDS=${COORDS:?}
P=/bigdata/stajichlab/shared/projects/Rhodotorula/Rhodotorula_Rodeo/input
[[ ! -e $OUT ]] || { echo "$OUT exists" >&2; exit 1; }
mkdir -p "$OUT/paf"
/usr/bin/python3.12 - "$P" "$COORDS" "$OUT" <<'EOF'
import random, re, sys
P, COORDS, OUT = sys.argv[1:]
genes = {}
for ln in open(P + "/gff3/Rhodotorula_dairenensis_DBVPG_3773.gff3"):
    f = ln.split("\t")
    if len(f) > 8 and f[2] == "gene":
        genes[re.search(r"ID=([^;]+)", f[8]).group(1)] = (f[0], int(f[3]), int(f[4]))
al = {}
for ln in open(COORDS):
    f = ln.split("\t")
    if len(f) >= 9:
        s, e = sorted((int(f[2]), int(f[3])))
        al.setdefault(f[-1].strip(), []).append((s, e))
cov = lambda c, s, e: sum(max(0, min(b, e) - max(a, s) + 1) for a, b in al.get(c, [])) / (e - s + 1)
block = {g for g, v in genes.items() if v[0] == "scaffold_53" or (v[0] == "scaffold_27" and cov(*v) < 0.5)}
rest = sorted(g for g in genes if g not in block and cov(*genes[g]) >= 0.9)  # filtered to coding genes below
seqs, name = {}, None
for ln in open(P + "/pep/Rhodotorula_dairenensis_DBVPG_3773.proteins.fa"):
    if ln.startswith(">"):
        name = re.sub(r"-T\d+$", "", ln[1:].split()[0]); seqs[name] = []
    else:
        seqs[name].append(ln.strip())
random.seed(1)
control = set(random.sample([g for g in rest if g in seqs], 60))
with open(OUT + "/queries.faa", "w") as o:
    for g in sorted(g for g in block | control if g in seqs):
        tag = "block" if g in block else "control"
        o.write(f">{g}|{tag}\n{''.join(seqs[g])}\n")
print(len(block), "block genes;", len(control), "control genes")
EOF
module load miniprot
for s in DBVPG_3768 DBVPG_3769 DBVPG_3770 DBVPG_3771 DBVPG_3772 DBVPG_3773 DBVPG_3853 NRRL_Y-2504 TFCN_7W-292-3; do
    miniprot -t 4 -N 5 "$P/dna/Rhodotorula_dairenensis_$s.scaffolds.fa" "$OUT/queries.faa" > "$OUT/paf/$s.paf"
done
/usr/bin/python3.12 "$HERE/presence_check.py" --paf-dir "$OUT/paf" --queries "$OUT/queries.faa" --out "$OUT/summary_all.tsv" --per-query "$OUT/per_query.tsv"
grep '|block' "$OUT/queries.faa" | sed 's/>//' > "$OUT/block_ids.txt"
awk 'NR==1 || $1 ~ /\|block$/' "$OUT/per_query.tsv" > "$OUT/per_query_block.tsv"
echo "wrote $OUT"
