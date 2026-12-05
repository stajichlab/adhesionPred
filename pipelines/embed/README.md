# pipelines/embed: frozen ESM-2 embeddings with long-protein windows and a model card

Replaces the helper of the removed ESM-2 classifier (tag `legacy-2026-11-26`). It makes embeddings, not predictions: a model that
uses them (the "model v2" of the plan) is trained and calibrated separately and must call `check_card` before it reads them.

| File | What |
|---|---|
| `windows.py` | stdlib only: windows of 1,022 residues with stride 512 (the last one ends at the final residue), the N-terminal domain after the signal peptide |
| `embed_proteome.py` | torch + fair-esm: embeds a FASTA, writes `embeddings.npz` (ids, mean, max, nterm) and `card.json` |

```bash
python pipelines/embed/embed_proteome.py --fasta proteome.faa --out out/ --model esm2_t12_35M_UR50D --layer 6 \
    [--cleavage signalp_cleavage.tsv]      # columns id, cleavage; without it the N-domain starts at residue 1 (card counts how many were trimmed)
```

Choices that are recorded, not hidden: the layer has no default (it is a card field); the pooled vector of a window excludes BOS, EOS and
padding, so one protein's vector does not depend on its batch (tested); a protein longer than one window gets the mean and the max over its
windows, so the repeat region and the GPI signal are both seen (57% of the old positives were longer than 1,022 aa and were truncated).

Run on the HPCC for anything beyond a test (rule 1); tests: `tests/embed` (windows and card are stdlib; `test_embed_torch.py` needs the 8M weights and is skipped without torch).

## Scale-up run (chunked, staged 2026-12-05; not submitted)

One run folder on the HPCC holds `code/` (copied from this branch), `data/`, `chunks/`, `out/` and `logs/`. Nothing is submitted by the code in this branch.

1. `jobs/select_scale.sbatch` (CPU, `short`): `select_secreted.py --scope all-species` (one proteome per species; `all-proteomes` for every strain), then `split_chunks.py` cuts `secreted.faa` and `cleavage.tsv` into `chunk_NNN` pairs of about `MAX_PROTEINS` (default 250,000), breaking only between proteomes.
2. `jobs/embed_array.sbatch` (GPU array, one task per chunk, `short_gpu` on an A100, 2 h): `--array=0-(N-1)`. A task whose `out/chunk_NNN/DONE` exists exits at once, so a resubmission only redoes unfinished chunks. For longer tasks, `exfab` (30-day limit, gpu12 with 2 Ada 6000s) takes the same script with `--partition=exfab --gres=gpu:ada6000:1`.

Sizing: the pilot embedded 35,618 proteins in 6 min 21 s on an A100 (about 90 proteins/s including model load). A 250,000-protein chunk is therefore about 45 min, within the 2 h limit. Expected totals: one proteome per species, about 6,483 proteomes, about 4.6 million proteins, about 19 chunks; all 24,395 proteomes, about 17 million proteins, about 70 chunks. Each chunk's `embeddings.npz` is about 1.4 GB in float32 (`mean`, `max`, `nterm`, 480 dimensions), so a species-level run needs about 26 GB of storage.

Submit (after the owner's go-ahead for each job): `cd $WORK && sbatch --export=ALL,WORK=$WORK <path>/select_scale.sbatch`, then, once `chunks/chunks.tsv` exists, `sbatch --array=0-18 --export=ALL,WORK=$WORK <path>/embed_array.sbatch`.
