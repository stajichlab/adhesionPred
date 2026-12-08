#!/bin/bash
#SBATCH --job-name=signalp_extra
#SBATCH --partition=highclock
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=03:00:00
#SBATCH --output=logs/signalp_%j.out
#SBATCH --error=logs/signalp_%j.err
# SignalP 6 (fast mode, eukarya) on the two proteomes that have no SignalP file in the shared store.
# Same call as nextflow/modules/BFD/SIGNALP. Output goes to signalp/ in this run folder, not the shared store.
set -euo pipefail
RUN=/bigdata/stajichlab/jstajich/projects/adhesionPred/_workdir/embed_extra2_2026-12-08
BFD=/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD
source /etc/profile.d/modules.sh 2>/dev/null || true
module load signalp/6-gpu
W=${SCRATCH:?SCRATCH is set only inside a job}/signalp_extra
cd "$RUN/signalp"
for pair in "Metarhizium_anisopliae_NE FFD6D399" "Aspergillus_fumigatus_SCHI0323.S.2 F53C8FB1"; do
  stem=${pair% *}; pre=${pair#* }
  mkdir -p "$W/$pre"
  gunzip -c "$BFD/input/pep/$stem.proteins.fa.gz" > "$W/$pre/proteins.faa"
  signalp6 -od "$W/$pre/out" -org euk --mode fast -format none -fasta "$W/$pre/proteins.faa" --write_procs 16 -bs 100
  gzip -c "$W/$pre/out/output.gff3" > "$RUN/signalp/$pre.signalp.gff3.gz"
  gzip -c "$W/$pre/out/prediction_results.txt" > "$RUN/signalp/$pre.signalp.results.txt.gz"
  echo "done $pre: $(zcat "$RUN/signalp/$pre.signalp.gff3.gz" | grep -c signal_peptide) signal peptides"
done
rm -rf "$W"
