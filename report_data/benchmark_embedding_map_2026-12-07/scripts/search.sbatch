#!/bin/bash
#SBATCH --job-name=bench_v3_search
#SBATCH --partition=batch
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --time=08:00:00
#SBATCH --output=logs/bench_v3_search_%j.out
#SBATCH --error=logs/bench_v3_search_%j.err
# DIAMOND search of the unmatched v3 benchmark proteins against all proteomes of their embedded species.
# Run from the run folder: sbatch --export=ALL,RUN=<run folder> search_unmatched/search.sbatch
set -euo pipefail
RUN=${RUN:?set RUN to the run folder}
DIAMOND=/rhome/jstajich/.conda/envs/funannotate2/bin/diamond
W=${SCRATCH:?SCRATCH is set only inside a job}/bench_v3_search
mkdir -p "$W"
cd "$RUN/search_unmatched"
: > "$W/targets.faa"
while read -r f; do
  stem=$(basename "$f" .proteins.fa.gz)
  gunzip -c "$f" | awk -v s="$stem" '/^>/{ sub(/^>/,""); split($0,a,/[ \t]/); print ">" s "|" a[1]; next } { print }' >> "$W/targets.faa"
done < targets.txt
echo "targets: $(grep -c '^>' "$W/targets.faa") proteins from $(wc -l < targets.txt) proteomes"
"$DIAMOND" makedb --in "$W/targets.faa" -d "$W/targets" --threads "$SLURM_CPUS_PER_TASK"
"$DIAMOND" blastp -q query.faa -d "$W/targets" -o "$W/hits.tsv" --threads "$SLURM_CPUS_PER_TASK" \
  --sensitive --id 90 -k 0 -e 1e-5 \
  --outfmt 6 qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore qcovhsp scovhsp
cp "$W/hits.tsv" hits.tsv
echo "hits: $(wc -l < hits.tsv) alignments at >=90% identity"
rm -f "$W"/targets.faa "$W"/targets.dmnd
