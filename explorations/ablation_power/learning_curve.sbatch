#!/bin/bash -l
# Learning curve for the power calibration: replace the 1/sqrt(N) curation assumption with a measurement.
#
# Re-runs the binary-signal power curve on nested subsamples of the positive clusters
# (k = 12, 18, 24 with several random draws each, and the full 33 once) at both declared training
# pools, then fits MDE ~ k^b. CPU only, no GPU, no network. See run_learning_curve.py.
#
# Cost estimate (not measured): about 35,000 simulated components per pool at 500 permutations,
# against 28,000 at 1000 permutations (about 37 min per pool on 16 cores) for the original run,
# so roughly 25 min per pool. Results are appended per point, so a timeout loses only the point in flight.
#
# NOT `python3 -I` (see power.sbatch).
#
# Inputs:  $PROJ_ROOT (a clone holding this commit), $CODE_COMMIT, $BENCH (the frozen benchmark),
#          $OUT (must NOT exist)
# Outputs: $OUT/{all,scored}/{learning_curve.tsv,power.tsv,fit.json,summary.md,results.jsonl}, provenance.txt
#
# Submit (only after the owner's go-ahead for this job; the log directory must exist):
#   sbatch --export=ALL,PROJ_ROOT=/path/to/clone,CODE_COMMIT=<sha>,BENCH=/path/benchmark,OUT=/path/new_out \
#     -o /path/logs/%x.%j.log -e /path/logs/%x.%j.log explorations/ablation_power/learning_curve.sbatch
#SBATCH -p exfab
#SBATCH -c 16
#SBATCH --mem=8G
#SBATCH --time=2:00:00
#SBATCH -J ablation_lcurve
set -euo pipefail
: "${PROJ_ROOT:?export PROJ_ROOT}"
: "${CODE_COMMIT:?export CODE_COMMIT}"
: "${BENCH:?export BENCH}"
: "${OUT:?export OUT (a new output directory)}"
PINNED="explorations/ablation_power"
PY="${PY:-/usr/bin/python3.12}"
T="${SLURM_CPUS_PER_TASK:-16}"
KS="${KS:-12,18,24,33}"
DRAWS="${DRAWS:-8}"
REPLICATES="${REPLICATES:-200}"
PERMUTATIONS="${PERMUTATIONS:-500}"

fail() { echo "FATAL: $*" >&2; exit 1; }

git -C "$PROJ_ROOT" cat-file -e "${CODE_COMMIT}^{commit}" || fail "commit $CODE_COMMIT is not in $PROJ_ROOT"
git -C "$PROJ_ROOT" diff --quiet "$CODE_COMMIT" HEAD -- "$PINNED" || fail "$PINNED changed since $CODE_COMMIT"
[ -z "$(git -C "$PROJ_ROOT" status --porcelain -- "$PINNED")" ] || fail "uncommitted changes in $PINNED"
[ ! -e "$OUT" ] || fail "$OUT exists; nothing is overwritten"
[ -d "$BENCH" ] || fail "$BENCH is not a directory"
(cd "$BENCH" && sha256sum -c --quiet SHA256SUMS) || fail "$BENCH does not match its SHA256SUMS"
"$PY" -c "import numpy, scipy, sklearn" || fail "$PY cannot import numpy/scipy/sklearn (do NOT add -I)"

cd "$PROJ_ROOT"
mkdir -p "$OUT"
for POOL in all scored; do
  echo "=== training pool: $POOL ==="
  "$PY" explorations/ablation_power/run_learning_curve.py \
    --benchmark "$BENCH" --out "$OUT/$POOL" --train-pool "$POOL" \
    --ks "$KS" --draws "$DRAWS" --replicates "$REPLICATES" --permutations "$PERMUTATIONS" \
    --workers "$T" --seed 0
done
{
  echo "job: ablation_lcurve (learning curve for the power calibration)"
  echo "commit: $(git -C "$PROJ_ROOT" rev-parse HEAD) (pinned: $CODE_COMMIT)"
  echo "node: $(hostname); cores: $T"
  echo "python: $("$PY" --version 2>&1)"
  echo "packages: $("$PY" -c 'import numpy,scipy,sklearn;print("numpy",numpy.__version__,"scipy",scipy.__version__,"sklearn",sklearn.__version__)')"
  echo "benchmark: $BENCH sha256(SHA256SUMS) $(sha256sum < "$BENCH/SHA256SUMS" | cut -d' ' -f1)"
  echo "ks: $KS; draws: $DRAWS; replicates: $REPLICATES; permutations: $PERMUTATIONS; seed 0; alpha 0.05"
} > "$OUT/provenance.txt"
echo "wrote $OUT"
