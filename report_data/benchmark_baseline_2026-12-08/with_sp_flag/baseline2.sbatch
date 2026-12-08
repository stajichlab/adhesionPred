#!/bin/bash
#SBATCH --job-name=benchmark_baseline2
#SBATCH --partition=highclock
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=logs/baseline2_%j.out
#SBATCH --error=logs/baseline2_%j.err
# Baseline with the signal-peptide flag and strata. Non-secreted copies come from embed_nonsec_2026-12-08.
set -euo pipefail
cd "/bigdata/stajichlab/jstajich/projects/adhesionPred/_workdir/embed_extra2_2026-12-08"
~/.conda/envs/adhesionPred/bin/python code/baseline_eval.py --benchmark bench --copies copies2.tsv \
  --embed-dirs /bigdata/stajichlab/jstajich/projects/adhesionPred/_workdir/embed_scale_2026-12-05/out/chunk_* /bigdata/stajichlab/jstajich/projects/adhesionPred/_workdir/embed_extra_2026-12-07/out/chunk_000 /bigdata/stajichlab/jstajich/projects/adhesionPred/_workdir/embed_extra2_2026-12-08/out/chunk_000 /bigdata/stajichlab/jstajich/projects/adhesionPred/_workdir/embed_extra3_2026-12-08/out/chunk_000 /bigdata/stajichlab/jstajich/projects/adhesionPred/_workdir/embed_nonsec_2026-12-08/out --out results2
