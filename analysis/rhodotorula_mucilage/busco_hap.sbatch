#!/usr/bin/env bash
#SBATCH --job-name=busco_hap
#SBATCH --partition=short
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=%x_%j.log
# BUSCO (fungi_odb12, protein mode) for the four Rodeo haplotype proteomes that have no summary.
# Summaries are named like the BFD/Rodeo ones so focal_set.py can read them with --busco-dir.
# Work happens in $SCRATCH (cleared at job end); only the summaries are kept.
set -euo pipefail
# `module load busco/6.1.0` runs `conda activate --stack`, which the cluster conda rejects inside a job,
# so the module's environment is put on PATH directly.
BUSCO_ENV=/opt/linux/rocky/8.x/x86_64/pkgs/busco/6.1.0/env
test -x "$BUSCO_ENV/bin/busco" || { echo "FATAL: no busco in $BUSCO_ENV"; exit 1; }
export PATH="$BUSCO_ENV/bin:$PATH"
PEP=/bigdata/stajichlab/shared/projects/Rhodotorula/Rhodotorula_Rodeo/input/pep
LIN=/srv/projects/db/BUSCO/v12/lineages/fungi_odb12
OUT=${OUT:?set OUT to the result directory}
test -d "$LIN" || { echo "FATAL: no lineage $LIN"; exit 1; }
mkdir -p "$OUT"
for name in Rhodotorula_mucilaginosa_DBVPG_3045_hap1 Rhodotorula_mucilaginosa_DBVPG_3855_hap1 \
            Rhodotorula_mucilaginosa_TFCN_17-0-2E334-4_hap1 Rhodotorula_mucilaginosa_TFCN_17Y-278-1_hap1; do
  fa=$PEP/$name.proteins.fa
  test -s "$fa" || { echo "FATAL: missing $fa"; exit 1; }
  busco -i "$fa" -m proteins -l "$LIN" --offline -c "$SLURM_CPUS_PER_TASK" -o "$name" --out_path "$SCRATCH" -f
  s=$(ls "$SCRATCH/$name"/short_summary.specific.fungi_odb12.*.txt | head -1)
  cp "$s" "$OUT/$name.BUSCO_summary.fungi_odb12.txt"
done
ls -l "$OUT"
