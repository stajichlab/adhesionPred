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
