#!/bin/bash
#SBATCH --job-name=benchmark_baseline
#SBATCH --partition=highclock
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=logs/baseline_%j.out
#SBATCH --error=logs/baseline_%j.err
# Baseline on the frozen v3 benchmark: composition, mean embedding, full embedding (leave-one-scored-fold-out).
set -euo pipefail
cd "/bigdata/stajichlab/jstajich/projects/adhesionPred/_workdir/embed_extra2_2026-12-08"
~/.conda/envs/adhesionPred/bin/python code/baseline_eval.py --benchmark bench --copies copies.tsv \
  --embed-dirs /bigdata/stajichlab/jstajich/projects/adhesionPred/_workdir/embed_scale_2026-12-05/out/chunk_* /bigdata/stajichlab/jstajich/projects/adhesionPred/_workdir/embed_extra_2026-12-07/out/chunk_000 /bigdata/stajichlab/jstajich/projects/adhesionPred/_workdir/embed_extra2_2026-12-08/out/chunk_000 --out results
