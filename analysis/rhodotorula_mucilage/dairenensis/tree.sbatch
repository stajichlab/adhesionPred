#!/usr/bin/bash -l
#SBATCH --job-name=dair_tree
#SBATCH --partition=intel
#SBATCH --cpus-per-task=4
#SBATCH --mem=8gb
#SBATCH --time=01:00:00
#SBATCH --output=%x.%j.log
# Whole-assembly Mash distances among the 9 R. dairenensis strains and R. mucilaginosa DBVPG 3381, UPGMA newick.
# Do the wrinkle strains cluster? Submit (after the owner's go-ahead):  OUT=/path/new_dir HERE=... sbatch .../tree.sbatch
set -euo pipefail
OUT=${OUT:?set OUT to a new folder}
HERE=${HERE:?set HERE to the analysis/rhodotorula_mucilage/dairenensis folder}
P=/bigdata/stajichlab/shared/projects/Rhodotorula/Rhodotorula_Rodeo/input/dna
[[ ! -e $OUT ]] || { echo "$OUT exists; nothing is overwritten" >&2; exit 1; }
mkdir -p "$OUT"
module load mash/2.3
for s in dairenensis_DBVPG_3768 dairenensis_DBVPG_3769 dairenensis_DBVPG_3770 dairenensis_DBVPG_3771 dairenensis_DBVPG_3772 \
         dairenensis_DBVPG_3773 dairenensis_DBVPG_3853 dairenensis_NRRL_Y-2504 dairenensis_TFCN_7W-292-3 mucilaginosa_DBVPG_3381; do
    mash sketch -s 100000 -k 21 -o "$OUT/$s" "$P/Rhodotorula_$s.scaffolds.fa" > /dev/null
done
mash triangle "$OUT"/*.msh | sed -E 's#^[^\t]*/Rhodotorula_##; s#\.scaffolds\.fa##' > "$OUT/triangle.phylip"
mash dist "$OUT"/*.msh "$OUT"/*.msh > "$OUT/dist_all_pairs.tsv"
/usr/bin/python3.12 "$HERE/strain_tree.py" "$OUT/triangle.phylip" > "$OUT/mash_upgma.nwk"
cat "$OUT/mash_upgma.nwk"
