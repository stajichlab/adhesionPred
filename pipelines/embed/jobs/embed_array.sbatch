#!/bin/bash
# GPU step for the scale-up: one array task per chunk from split_chunks.py.
# Submit from the run folder, with the array range set to the number of chunks minus one:
#   cd $WORK && sbatch --array=0-18 --export=ALL,WORK=$WORK <path>/embed_array.sbatch
# Each task skips a chunk that has a DONE marker, so a resubmission only redoes unfinished chunks.
# Time: 2 h fits short_gpu. For longer tasks on exfab (30-day limit, gpu12 has 2 Ada 6000s):
#   sbatch --partition=exfab --gres=gpu:ada6000:1 --time=... (same script)
#SBATCH --job-name=embed_scale
#SBATCH --partition=short_gpu
#SBATCH --gres=gpu:a100:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=logs/embed_%A_%a.out
set -euo pipefail
: "${WORK:?set WORK to the run folder}"
PY="$HOME/.conda/envs/adhesionPred/bin/python"
chunk=$(printf "chunk_%03d" "$SLURM_ARRAY_TASK_ID")
out="$WORK/out/$chunk"
cd "$WORK"
if [ -f "$out/DONE" ]; then echo "skip $chunk (done)"; exit 0; fi
mkdir -p "$out"
"$PY" code/embed_proteome.py --fasta "chunks/$chunk.faa" --cleavage "chunks/$chunk.cleavage.tsv" \
    --model esm2_t12_35M_UR50D --layer 6 --batch-size 16 --out "$out"
touch "$out/DONE"
echo "done $chunk"
