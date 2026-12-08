#!/bin/bash
#SBATCH --job-name=bench_v3_lowid
#SBATCH --partition=highclock
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --time=08:00:00
#SBATCH --output=logs/bench_v3_lowid_%j.out
#SBATCH --error=logs/bench_v3_lowid_%j.err
# Lower-threshold DIAMOND search of the three v3 proteins with no hit at >=90/90.
# Keeps every alignment down to 30% identity so the best homolog can be seen.
set -euo pipefail
RUN=${RUN:?set RUN to the run folder}
DIAMOND=/rhome/jstajich/.conda/envs/funannotate2/bin/diamond
W=${SCRATCH:?SCRATCH is set only inside a job}/bench_v3_lowid
mkdir -p "$W"
cd "$RUN/search_lowid"
: > "$W/targets.faa"
while read -r f; do
  stem=$(basename "$f" .proteins.fa.gz)
  gunzip -c "$f" | awk -v s="$stem" '/^>/{ sub(/^>/,""); split($0,a,/[ \t]/); print ">" s "|" a[1]; next } { print }' >> "$W/targets.faa"
done < targets.txt
echo "targets: $(grep -c '^>' "$W/targets.faa") proteins"
"$DIAMOND" makedb --in "$W/targets.faa" -d "$W/targets" --threads "$SLURM_CPUS_PER_TASK"
"$DIAMOND" blastp -q query.faa -d "$W/targets" -o "$W/hits.tsv" --threads "$SLURM_CPUS_PER_TASK" \
  --sensitive --id 30 -k 0 -e 1e-3 \
  --outfmt 6 qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore qcovhsp scovhsp
cp "$W/hits.tsv" hits.tsv
echo "alignments: $(wc -l < hits.tsv)"
rm -f "$W"/targets.faa "$W"/targets.dmnd
