#!/bin/bash
# CPU step for the scale-up: pick proteomes, extract signal-peptide proteins, cut into chunks.
# Submit from the run folder:  cd $WORK && sbatch --export=ALL,WORK=$WORK <path>/select_scale.sbatch
# Env: WORK (run folder with code/ copied in), SCOPE (all-species | all-proteomes; default all-species),
#      MAX_PROTEINS (chunk size; default 250000), BFD (default Fungi_BFD).
#SBATCH --job-name=embed_select
#SBATCH --partition=short
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=logs/select_%j.out
set -euo pipefail
: "${WORK:?set WORK to the run folder}"
BFD="${BFD:-/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD}"
PY="$HOME/.conda/envs/adhesionPred/bin/python"
cd "$WORK"
"$PY" code/select_secreted.py --bfd "$BFD" --out data --scope "${SCOPE:-all-species}"
"$PY" code/split_chunks.py --fasta data/secreted.faa --cleavage data/cleavage.tsv --out chunks --max-proteins "${MAX_PROTEINS:-250000}"
echo done
