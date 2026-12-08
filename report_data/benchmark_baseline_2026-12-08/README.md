# Baseline on the frozen v3 benchmark (updated 2026-12-08)

Run: `baseline_eval.py` (worktree branch `embed-scale-up`). Final run: job 32823694 (highclock, 1.5 min).
Inputs: frozen `truth/benchmark/adhesion_v3`; `copies.tsv` (one embedded copy per protein); embeddings from the scale-up run (19 chunks), the 47-proteome extra run, the 2-proteome run (497 proteins), and the 2-proteome run of this update (1,897 proteins, Metarhizium anisopliae NE and Aspergillus fumigatus SCHI0323, SignalP via the shared container).

Set: 152 proteins (63 positive, 89 hard negative) in the 5 scored folds. Excluded: 37 with no embedded copy (see the benchmark map), and 0 whose copies are not embedded.

Leave-one-scored-fold-out logistic regression (balanced weights, standardised):

| Features | Pooled ROC-AUC (95% bootstrap) | PR-AUC | Mean per-fold ROC-AUC |
|---|---|---|---|
| composition + length (21) | 0.78 (0.70–0.86) | 0.68 | 0.70 |
| mean embedding (480) | 0.81 (0.73–0.88) | 0.75 | 0.77 |
| mean + max + N-terminal (1440) | 0.79 (0.71–0.86) | 0.73 | 0.75 |

Reading:
- The mean embedding is about 0.03 above composition on the pooled AUC. The intervals overlap, so the gain is not established.
- Every protein here has a signal peptide, so the signal-peptide shortcut is still not tested. A test needs non-secreted proteins.
- Five folds and 63 positives make these estimates noisy.

Earlier run (150 proteins, before the two SignalP-positive proteomes above): comp 0.80, mean 0.82, full 0.79.

Files: results.json, oof_comp.tsv, oof_mean.tsv, oof_full.tsv, copies.tsv, scripts/ (job scripts).
