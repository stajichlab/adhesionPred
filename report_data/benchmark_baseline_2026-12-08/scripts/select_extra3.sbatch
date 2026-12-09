#!/bin/bash
#SBATCH --job-name=embed_extra3_select
#SBATCH --partition=highclock
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=logs/select_%j.out
#SBATCH --error=logs/select_%j.err
set -euo pipefail
cd "/bigdata/stajichlab/jstajich/projects/adhesionPred/_workdir/embed_extra3_2026-12-08"
~/.conda/envs/adhesionPred/bin/python code/select_secreted.py --bfd /bigdata/stajichlab/shared/projects/BFD/Fungi_BFD --out data --proteomes proteomes.txt --signalp-extra /bigdata/stajichlab/jstajich/projects/adhesionPred/_workdir/embed_extra2_2026-12-08/signalp
~/.conda/envs/adhesionPred/bin/python code/split_chunks.py --fasta data/secreted.faa --cleavage data/cleavage.tsv --out chunks --max-proteins 250000
echo done
