# Baseline on the frozen v3 benchmark (2026-12-08)

Run: `baseline_eval.py` (worktree branch `embed-scale-up`), job 32804879 on highclock, 1.5 min.
Inputs: frozen `truth/benchmark/adhesion_v3`; copies.tsv (one embedded copy per protein); embeddings from the scale-up run (19 chunks), the 47-proteome extra run, and the 2-proteome run (497 proteins).

Set: 150 proteins (62 positive, 88 hard negative) in the 5 scored folds. Excluded: 37 with no embedded copy (see the earlier map), and 2 whose copies are not yet embedded (Q2LC47 Metarhizium anisopliae NE, Q4WZB4 Aspergillus fumigatus SCHI0323: no SignalP file yet).

Leave-one-scored-fold-out logistic regression (balanced weights, standardised):

| Features | Pooled ROC-AUC (95% bootstrap) | PR-AUC | Mean per-fold ROC-AUC |
|---|---|---|---|
| composition + length (21) | 0.80 (0.72–0.88) | 0.70 | 0.71 |
| mean embedding (480) | 0.82 (0.74–0.89) | 0.76 | 0.77 |
| mean + max + N-terminal (1440) | 0.79 (0.71–0.87) | 0.73 | 0.76 |

Per-fold ROC-AUC (comp / mean / full): Saccharomycetes 0.86 / 0.90 / 0.87; Schizosaccharomycetes 0.93 / 0.92 / 0.90; Sordariomycetes 0.63 / 0.72 / 0.75; Agaricomycotina 0.65 / 0.65 / 0.65; Eurotiomycetes 0.50 / 0.65 / 0.60.

Reading:
- Composition and length alone reach 0.80. The embedding adds about 0.02 to the pooled AUC, which is inside the interval. The gain is not established.
- Every protein here has a signal peptide, so this does not test the signal-peptide shortcut. A test needs the non-secreted proteins (currently excluded).
- The fold sizes are small (5 scored folds, 62 positives), so these estimates are noisy.

Not run: SignalP on the two no-file proteomes (module `signalp/6-gpu` does not load in batch jobs; see the status note). The two no-file proteins are excluded from this run.

Files: results.json (metrics and the two not-embedded accessions), oof_comp.tsv, oof_mean.tsv, oof_full.tsv (out-of-fold predictions), copies.tsv, scripts/ (job scripts).
