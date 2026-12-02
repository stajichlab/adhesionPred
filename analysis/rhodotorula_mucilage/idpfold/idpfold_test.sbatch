#!/usr/bin/env bash
#SBATCH --job-name=idpfold_test
#SBATCH --partition=short_gpu
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=01:00:00
#SBATCH --output=%x_%j.log
# GPU test of IDPFold (commit ba40f40) in one of the pixi environments: ESM2 embeddings, then 12 sampled conformations
# per sequence of data/example.fasta. Choose the card with --gres on the command line, for example
#   sbatch --gres=gpu:a100:1 --export=ALL,VARIANT=torch28 idpfold_test.sbatch
# VARIANT is torch20 (authors' pins, A100 only) or torch28 (torch 2.8.0 cu128, any card). Set FASTA to test other input
# (one sequence per line). Weights are read, never copied: the ESM2 checkpoint comes from the shared hub through a symlink.
set -euo pipefail
VARIANT=${VARIANT:?set VARIANT to torch20 or torch28}
W=${W:-/bigdata/stajichlab/jstajich/projects/adhesionPred/_workdir/idpfold}
CKPT=${CKPT:-$W/ckpt/fine_tuned.ckpt}
FASTA=${FASTA:-./data/example.fasta}
ESM_HUB=/srv/projects/db/esm/hub
test -s "$ESM_HUB/checkpoints/esm2_t33_650M_UR50D.pt" || { echo "FATAL: no ESM2 650M in $ESM_HUB" >&2; exit 1; }
test -s "$CKPT" || { echo "FATAL: no checkpoint $CKPT" >&2; exit 1; }
export TORCH_HOME="$W/torch_home_$SLURM_JOB_ID"
mkdir -p "$TORCH_HOME" && ln -sfn "$ESM_HUB" "$TORCH_HOME/hub"
export TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD=1
export PROJECT_ROOT="$W/IDPFold"
export PYTHONPATH="$W/IDPFold${PYTHONPATH:+:$PYTHONPATH}"  # src/*.py import "src.utils..." and pixi run python src/x.py puts src/ first on sys.path
cd "$PROJECT_ROOT"
PX="pixi run --frozen --manifest-path $W/env_$VARIANT/pixi.toml"
nvidia-smi --query-gpu=name,memory.total --format=csv,noheader
$PX python -c "import torch; print('torch', torch.__version__, 'cuda', torch.cuda.is_available(), torch.cuda.get_device_name(0), 'arch list', torch.cuda.get_arch_list())"
$PX python initialize.py
$PX python src/read_seqs.py pred_dir="$FASTA"
$PX python src/eval.py ckpt_path="$CKPT" model.inference.n_replica=4 model.inference.replica_per_batch=4
find logs/eval/runs -name '*.pdb' | head -5
echo "samples: $(find logs/eval/runs -name '*.pdb' | wc -l)"
rm -rf "$TORCH_HOME"
