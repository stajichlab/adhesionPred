# Baseline with the signal-peptide flag and strata (2026-12-08)

Set: 170 benchmark proteins (72 positive, 98 hard negative) in the 5 scored folds. 152 are signal-peptide positive; 18 are non-secreted (9 positive, 9 hard negative). Their embeddings come from `embed_nonsec_2026-12-08`; no signal peptide exists, so the N-terminal domain starts at residue 1.

Feature sets: comp, mean, full (as before), sp (the flag alone), and X+sp (the flag added as one column). Strata: out-of-fold AUC scored separately within signal-peptide positives and negatives. The stratum is not a feature; the same model is scored within each group.

| Model | Pooled AUC (95%) | PR | SP+ AUC | SP- AUC (n=18) |
|---|---|---|---|---|
| comp | 0.70 (0.60–0.78) | 0.64 | 0.74 | 0.15 |
| mean | 0.79 (0.71–0.86) | 0.68 | 0.80 | 0.75 |
| full | 0.78 (0.71–0.85) | 0.67 | 0.78 | 0.75 |
| sp | 0.45 (0.37–0.54) | 0.39 | 0.42 | 0.33 |
| comp+sp | 0.71 (0.62–0.80) | 0.64 | 0.75 | 0.10 |
| mean+sp | 0.80 (0.72–0.87) | 0.68 | 0.80 | 0.75 |
| full+sp | 0.79 (0.71–0.86) | 0.67 | 0.79 | 0.75 |

Reading:
- The signal-peptide flag alone is at chance (0.45). In this benchmark it does not separate positives from negatives, so the shortcut is not what drives the result.
- Composition fails on the non-secreted stratum (0.15, inverted). It learned a secretion-like composition, and the non-secreted proteins do not look like that.
- The embedding holds up on the non-secreted stratum (0.75), but that stratum has 9 vs 9 proteins, so the interval is very wide.
- Adding the flag changes little (mean 0.79 to 0.80).
