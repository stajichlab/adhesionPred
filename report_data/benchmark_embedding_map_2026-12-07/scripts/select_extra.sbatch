#!/bin/bash
#SBATCH --job-name=embed_extra_select
#SBATCH --partition=short
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=logs/select_%j.out
set -euo pipefail
cd "/bigdata/stajichlab/jstajich/projects/adhesionPred/_workdir/embed_extra_2026-12-07"
~/.conda/envs/adhesionPred/bin/python code/select_secreted.py --bfd /bigdata/stajichlab/shared/projects/BFD/Fungi_BFD --out data --proteomes proteomes47.txt
~/.conda/envs/adhesionPred/bin/python code/split_chunks.py --fasta data/secreted.faa --cleavage data/cleavage.tsv --out chunks --max-proteins 250000
echo done
