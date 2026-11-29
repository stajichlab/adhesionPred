#!/usr/bin/bash -l
#SBATCH --job-name=of_rhodo_tiers
#SBATCH --partition=intel
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=96gb
#SBATCH --time=3-00:00:00
#SBATCH --output=%x.%j.log
# OrthoFinder on the two-tier subtraction set: focal Rhodotorula + BFD outgroups (plan Step 2).
# Input:  IN  = folder made by build_orthofinder_input.py (one plain FASTA per genome), with IN.manifest.tsv beside it.
# Output: OUT = folder for OrthoFinder's Results_<date> (must not exist yet).
# Settings follow the lab's Rhodotorula pangenome precedent (Rhodotorula_Pangenome/Scripts/FindOrthogroupsSubset.sh):
#   -S diamond      DIAMOND --more-sensitive (about 2.7x faster than ultra-sensitive on a Rhodotorula pair, their L-012)
#   -M dendroblast  as in their full run; --no-fix-files because 3.1.0 crashes at its last step with dendroblast and
#                   leaves orthologues/duplications empty (their L-019)
#   ulimit -n       OrthoFinder opens many files at once; TMPDIR on node scratch
#   intel partition has its own CPU cap, separate from short's (their L-018)
# If the run dies after the searches, restart from them with RESUME_WD=<OUT>/.../WorkingDirectory through a short symlink
# in $SCRATCH (fastme fails on paths over about 250 characters, their L-020).
# Submit (after the owner's go-ahead):  IN=... OUT=... sbatch analysis/rhodotorula_mucilage/orthofinder_tiers.sbatch
set -euo pipefail
IN=${IN:?set IN to the input folder}
OUT=${OUT:?set OUT to the result folder}
module load orthofinder/3.1.0
ulimit -n 80000
module load workspace/scratch
export TMPDIR=$SCRATCH

n=$(ls "$IN"/*.proteins.fa | wc -l)
m=$(( $(grep -c . "$IN.manifest.tsv") - 1 ))
[[ $n -eq $m && $(ls "$IN" | wc -l) -eq $n ]] || { echo "check $IN against $IN.manifest.tsv ($n files, $m manifest rows)" >&2; exit 1; }
echo "proteomes: $n; searches: $((n * n))"

if [[ -n ${RESUME_WD:-} ]]; then
    [[ $(ls "$RESUME_WD"/Blast*_*.txt.gz | wc -l) -eq $((n * n)) ]] || { echo "expected $((n * n)) search files in $RESUME_WD" >&2; exit 1; }
    ln -s "$(realpath "$RESUME_WD")" "$SCRATCH/wd"
    orthofinder -b "$SCRATCH/wd" -t 32 -a 32 -M dendroblast --no-fix-files
else
    [[ ! -e $OUT ]] || { echo "$OUT exists; nothing is overwritten" >&2; exit 1; }
    orthofinder -f "$IN" -o "$OUT" -t 32 -a 32 -S diamond -M dendroblast --no-fix-files
fi
