#!/usr/bin/bash -l
#SBATCH --job-name=dair_variants
#SBATCH --partition=intel
#SBATCH --cpus-per-task=8
#SBATCH --mem=24gb
#SBATCH --time=04:00:00
#SBATCH --output=%x.%j.log
# nucmer (1-to-1) of the R. dairenensis assemblies against one reference, then variants.py. The reference is the non-wrinkle
# strain with the best contig N50 (candidates: strains the owner reported as not wrinkled under either reading).
# Set REF=<strain> to choose the reference instead (the best-N50 strain, NRRL Y-2504, is the most divergent one; the
# DBVPG strains are near-identical, so a DBVPG reference makes their differences easy to read).
# Two groupings are run: A = wrinkle is 3769 and 3771 only; B = wrinkle also includes 3773 and 3853 (the plate image labels all
# four as wrinkled colonies). Submit (after the owner's go-ahead):  OUT=/path/new_dir sbatch .../variants.sbatch
set -euo pipefail
OUT=${OUT:?set OUT to a new folder}
HERE=${HERE:?set HERE to the analysis/rhodotorula_mucilage/dairenensis folder}
P=/bigdata/stajichlab/shared/projects/Rhodotorula/Rhodotorula_Rodeo/input
PY=/usr/bin/python3.12
ALL="DBVPG_3768 DBVPG_3769 DBVPG_3770 DBVPG_3771 DBVPG_3772 DBVPG_3773 DBVPG_3853 NRRL_Y-2504 TFCN_7W-292-3"
CAND="DBVPG_3768 DBVPG_3770 DBVPG_3772 NRRL_Y-2504 TFCN_7W-292-3"
[[ ! -e $OUT ]] || { echo "$OUT exists; nothing is overwritten" >&2; exit 1; }
mkdir -p "$OUT/snps"
REF=${REF:-$($PY - <<EOF
import sys
sys.path.insert(0, "$HERE")
import variants
best = max("$CAND".split(), key=lambda s: variants.n50(variants.read_fasta("$P/dna/Rhodotorula_dairenensis_%s.scaffolds.fa" % s)))
print(best)
EOF
)}
echo "reference: $REF"; echo "$REF" > "$OUT/reference.txt"
REFA=$P/dna/Rhodotorula_dairenensis_$REF.scaffolds.fa; GFF=$P/gff3/Rhodotorula_dairenensis_$REF.gff3
[[ -s $GFF ]] || { echo "no GFF3 for $REF" >&2; exit 1; }
module load mummer/4.0.0
for s in $ALL; do
    [[ $s == "$REF" ]] && continue
    q=$P/dna/Rhodotorula_dairenensis_$s.scaffolds.fa
    nucmer -t 8 --prefix="$OUT/$s" "$REFA" "$q"
    delta-filter -1 "$OUT/$s.delta" > "$OUT/$s.1delta"
    show-snps -ClrT "$OUT/$s.1delta" > "$OUT/snps/$s.snps"
    show-coords -rTH "$OUT/$s.1delta" > "$OUT/$s.coords"
done
others() { for s in $ALL; do [[ $s == "$REF" ]] && continue; [[ ,$1, == *,$s,* ]] || printf '%s,' "$s"; done | sed 's/,$//'; }
A=DBVPG_3769,DBVPG_3771;                          $PY "$HERE/variants.py" --ref "$REFA" --gff "$GFF" --snps-dir "$OUT/snps" --out "$OUT/groupA" --wrinkle "$A" --nonwrinkle "$(others $A)"
B=DBVPG_3769,DBVPG_3771,DBVPG_3773,DBVPG_3853;    $PY "$HERE/variants.py" --ref "$REFA" --gff "$GFF" --snps-dir "$OUT/snps" --out "$OUT/groupB" --wrinkle "$B" --nonwrinkle "$(others $B)"
echo "wrote $OUT"
