# adhesion_v2 — frozen benchmark for fungal adhesion prediction (built 2026-12-05)

Built by `truth/curation/build_benchmark.py` and `truth/curation/cluster_benchmark.py`, from the v1 sources plus the
2026-12-04 curation pass (Taphrinomycotina, Sordariomycetes and Dothideomycetes, Eurotiomycetes, Basidiomycota recheck).
v1 (`../adhesion_v1`) is unchanged and stays frozen.

**Status: FROZEN 2026-12-05 by Jason Stajich (owner review of the 2026-12-04 rows; decisions below).** Membership, tiers and folds are
fixed. A change to the rules, the sources or the clustering is a new version directory (`adhesion_v3`), never an edit to this one.

Folds are computed on **clusters**: MMseqs2 17-b804f (`mmseqs easy-cluster`, `--min-seq-id 0.3 -c 0.5 --cov-mode 0`), 188 sequences
to 126 clusters (`clustering.json`, `clusters.tsv`). The 188 are the positive and hard-negative rows only; the 12 moonlighting rows
are not clustered and are not scored.

## Owner decisions at freeze (2026-12-04)

- Gas2 (Q9USU5): hard negative with `indirect`, not an adhesin (enzyme activity shown; flocculation probably indirect). Paralogues Gas1 and Gas5 are hard negatives.
- Dropped: Mcl1 (Q307M9, anti-adhesion), FgHyd2 (I1RDQ0, surface-activity function), Cpl1 (J9VQE5, Tlr4 signalling), Yps3 (Q00950, chitin binding only).
- The accession-less CFL1 row in `truth/curated/adhesins/adhesins.tsv` was removed; the Cfl1 row here supplies the accession.
- Held out: Mfsap1, Msp Sub3, *F. oxysporum* HAM-7 (see `sources/*.unresolved.md`).
- Ricin-B-lectin paper (PMID 34808329, Prybylski 2022): no row; the readable Methods do not show a direct adherence read-out. Lectin and carbohydrate-binding domains are to be recognised as a feature module, not a benchmark row.

## Files

| File | Content |
|---|---|
| `proteins.tsv` | every protein considered, one row, with its tier and (if excluded) the reason |
| `counts.tsv` | positives and hard negatives per class |
| `folds.tsv` | what each clade is scored as, and which clades cannot be scored |
| `VERSION` | version name, input checksums and tier counts |
| `SHA256SUMS` | checksums of the files above |
| `clade_groups.tsv` | class to group map for leave-one-clade-out folds (v2 copy: adds Pneumocystidomycetes) |
| `sources/` | literature-curation passes and their unresolved lists (copies of the v1 sources plus the 2026-12-04 passes) |
| `sequences.faa` | one sequence per clustered protein, as fetched from UniProt/NCBI |
| `clusters.tsv` | accession to cluster representative |
| `clustering.json` | clustering parameters, counts and MMseqs2 version |

## Tiers

| Tier | n | Meaning |
|---|---|---|
| `positive` | 84 | direct experimental adhesion evidence AND a secretory architecture |
| `hard_negative` | 104 | a surface or wall protein with a demonstrated non-adhesion function |
| `positive_moonlighting` | 12 | direct evidence, but a cytoplasmic protein found on the surface |
| `excluded` | 143 | failed a rule; `exclude_reason` says which |

Rules are those of adhesion_v1 (see `../adhesion_v1/README.md`). v2 adds 26 rows to the 317 of v1: 8 positives, 4 moonlighting, 14 hard negatives.

## Folds (cluster level, `folds.tsv`)

A class is scored on its own when it has at least 5 positive and 5 hard-negative clusters; otherwise it is pooled into its group.

| Fold | Level | Positive clusters | Hard-negative clusters | Scored |
|---|---|---|---|---|
| Saccharomycetes | class | 17 | 38 | yes |
| Pezizomycotina | group (Dothideomycetes, Leotiomycetes, Sordariomycetes) | 13 | 7 | yes |
| Schizosaccharomycetes | class | 7 | 8 | yes |
| Eurotiomycetes | class | 6 | 12 | yes |
| Agaricomycotina | group (Agaricomycetes, Tremellomycetes) | 5 | 5 | yes |
| Microsporidia | group | 7 | 3 | no |
| Ustilaginomycotina | group | 2 | 3 | no |
| Mucoromycota | group | 1 | 2 | no |
| Chytridiomycota | group | 0 | 1 | no |
| Taphrinomycotina | group (Pneumocystidomycetes) | 0 | 1 | no |

**Known limits, accepted at freeze:** Eurotiomycetes and Agaricomycotina sit exactly at the 5-cluster minimum, so one dropped cluster unscores either. Sordariomycetes has no fold of its own (4 hard negatives at protein level) and is pooled into Pezizomycotina. Saccharomycetes dominates the negatives. These are the reasons a v3 may add rows; they are not reasons to edit v2.

## Verification at freeze

- `proteins.tsv` has no duplicate accessions; the 317 v1 accessions are all present.
- `sequences.faa` has 188 records, matching the 84 positives plus 104 hard negatives.
- `pytest tests/curation`: 61 passed.
- Several rows were verified from abstracts and UniProt records only (closed-access papers). Those are noted per row in `sources/*.tsv`.
