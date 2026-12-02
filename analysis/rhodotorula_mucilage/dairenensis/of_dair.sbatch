#!/usr/bin/bash -l
#SBATCH --job-name=of_dair
#SBATCH --partition=intel
#SBATCH --cpus-per-task=16
#SBATCH --mem=48gb
#SBATCH --time=08:00:00
#SBATCH --output=%x.%j.log
# Within-species OrthoFinder: the 9 R. dairenensis proteomes, R. mucilaginosa DBVPG 3381 (odd morphology) and NRRL Y-2510
# and DBVPG 5225 (contrast), R. diobovata DBVPG 6202 (outgroup). Settings as in orthofinder_tiers.sbatch.
# Submit (after the owner's go-ahead):  OUT=/path/new_dir sbatch analysis/rhodotorula_mucilage/dairenensis/of_dair.sbatch
set -euo pipefail
OUT=${OUT:?set OUT to a new folder}
PEP=/bigdata/stajichlab/shared/projects/Rhodotorula/Rhodotorula_Rodeo/input/pep
[[ ! -e $OUT ]] || { echo "$OUT exists; nothing is overwritten" >&2; exit 1; }
mkdir -p "$OUT/input"
for s in dairenensis_DBVPG_3768 dairenensis_DBVPG_3769 dairenensis_DBVPG_3770 dairenensis_DBVPG_3771 dairenensis_DBVPG_3772 \
         dairenensis_DBVPG_3773 dairenensis_DBVPG_3853 dairenensis_NRRL_Y-2504 dairenensis_TFCN_7W-292-3 \
         mucilaginosa_DBVPG_3381 mucilaginosa_NRRL_Y-2510 mucilaginosa_DBVPG_5225 diobovata_DBVPG_6202; do
    f=$PEP/Rhodotorula_$s.proteins.fa
    [[ -s $f ]] || { echo "missing $f" >&2; exit 1; }
    cp "$f" "$OUT/input/"
done
n=$(ls "$OUT/input" | wc -l); echo "proteomes: $n"
# locus-tag prefixes must be distinct, or OrthoFinder merges genes of different proteomes
dups=$(for f in "$OUT"/input/*.fa; do grep -m1 '>' "$f" | cut -c2- | cut -d_ -f1; done | sort | uniq -d)
[[ -z $dups ]] || { echo "duplicate locus-tag prefix: $dups" >&2; exit 1; }
module load orthofinder/3.1.0
ulimit -n 80000
module load workspace/scratch
export TMPDIR=$SCRATCH
orthofinder -f "$OUT/input" -o "$OUT/results" -t 16 -a 16 -S diamond -M dendroblast --no-fix-files
echo "wrote $OUT/results"
