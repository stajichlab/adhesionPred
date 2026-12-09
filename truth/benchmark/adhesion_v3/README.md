# adhesion_v3 — frozen benchmark for fungal adhesion prediction (built 2026-12-05)

Built by `truth/curation/build_benchmark.py` and `truth/curation/cluster_benchmark.py`. Identical to `../adhesion_v2` except for one row:
Mcl1 (Q307M9, Metarhizium anisopliae) restored as a hard negative. v1 and v2 stay frozen.

**Status: FROZEN 2026-12-05 by Jason Stajich.** Membership, tiers and folds are fixed. A change to the rules, the sources or the
clustering is a new version directory (`adhesion_v4`), never an edit to this one.

Folds are computed on clusters: MMseqs2 17-b804f (`--min-seq-id 0.3 -c 0.5 --cov-mode 0`), 189 sequences to 127 clusters
(`clustering.json`, `clusters.tsv`). The 189 are the positive and hard-negative rows; the 12 moonlighting rows are not clustered.

## Owner decisions in v3

- Mcl1 (Q307M9) is kept as a hard negative. Its deletion increases hemocyte attack (opposite direction to the positives), so it is not indirect. Any sensitivity analysis should drop it.
- The Ecm33 (Q4WNS8) hard negative was already in v1 from `truth/curated/adhesins/adhesins.tsv` (PMID 20656913). Its note there does not record the cell-cell adhesion increase in PMID 16804168; that note is not changed here.

## Differences from v2

| | v2 | v3 |
|---|---|---|
| positive | 84 | 84 |
| positive_moonlighting | 12 | 12 |
| hard_negative | 104 | 105 |
| excluded | 143 | 143 |
| clustered sequences | 188 | 189 |
| clusters | 126 | 127 |

Sordariomycetes is now a scored fold (13 positive clusters, 5 hard-negative clusters). In v2 it was pooled into Pezizomycotina.

## Folds (cluster level, `folds.tsv`)

| Fold | Level | Positive clusters | Hard-negative clusters | Scored |
|---|---|---|---|---|
| Saccharomycetes | class | 17 | 38 | yes |
| Sordariomycetes | class | 13 | 5 | yes |
| Schizosaccharomycetes | class | 7 | 8 | yes |
| Eurotiomycetes | class | 6 | 12 | yes |
| Agaricomycotina | group (Agaricomycetes, Tremellomycetes) | 5 | 5 | yes |
| Microsporidia | group | 7 | 3 | no |
| Ustilaginomycotina | group | 2 | 3 | no |
| Mucoromycota | group | 1 | 2 | no |
| Chytridiomycota | group | 0 | 1 | no |
| Pezizomycotina | group (Dothideomycetes, Leotiomycetes) | 0 | 3 | no |
| Taphrinomycotina | group (Pneumocystidomycetes) | 0 | 1 | no |

**Known limits, accepted at freeze:** Sordariomycetes, Eurotiomycetes and Agaricomycotina sit at or near the 5-cluster minimum, so one dropped cluster unscores each. Saccharomycetes dominates the negatives.

## Verification at freeze

- `proteins.tsv` has 344 rows, no duplicate accessions, and all 317 v1 and 26 v2 accessions are present.
- `sequences.faa` has 189 records, matching the 84 positives plus 105 hard negatives.
- `pytest tests/curation`: 61 passed.
