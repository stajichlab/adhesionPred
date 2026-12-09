# Benchmark v3 to embedding map (2026-12-07)

Source: frozen `truth/benchmark/adhesion_v3` (189 sequences). The frozen directory is not edited.

Mapping (exact sequence match first, then DIAMOND blastp, >=90% identity and >=90% query coverage, against all proteomes of the benchmark species on Fungi_BFD):

- 67 exact matches (25 of 84 positives, 42 of 105 hard negatives) were already embedded.
- 6 more are embedded through the search (2 positives, 4 hard negatives): see mapping.tsv, status "embedded".
- 75 unembedded proteins have a SignalP signal peptide in their BFD copy but the copy is in a strain that was not embedded. Their 47 proteomes were embedded on 2026-12-07 (run folder `_workdir/embed_extra_2026-12-07`, 20,842 proteins).
- 22 have no signal peptide in their BFD copy (18 SignalP-checked negatives; 4 with no SignalP file for the proteome).
- 3 have no hit at the thresholds.
- 16 not searched: their species has no embedded proteome.

Decision (owner, 2026-12-07): the 22 non-secreted proteins and the 16 unsearched proteins are excluded from the embedding analysis. They stay in the benchmark (v3 is not changed); the exclusion is recorded here, not in the frozen tables.

Per-protein details: `mapping.tsv` (accession, status, best hit, identity, query and subject coverage, e-value, number of hits, SignalP cleavage or call).

## Run record

- Search: job 32762618 (batch, DIAMOND 2.1.12, --sensitive --id 90 -k 0 -e 1e-5) over 32,785,212 proteins from 4,637 proteomes (all strains of the 24 species). Output 41,363 alignments at >=90% identity; 4.6 MB.
- Analysis: 32768147 (short). Cut: identity >=90 and query coverage >=90 (qcovhsp). Best hit per query is the highest query coverage, then identity, then bitscore.
- Extra embedding: selection 32768196 (short, `select_secreted.py --proteomes`), embedding 32768203 (gpu, one A100 chunk, 3 min 51 s). Run folder `_workdir/embed_extra_2026-12-07` (131 MB; purgeable once the mapping is accepted).
- Scripts: `scripts/`. Not yet covered by tests.

## Open curation (not decided)

- 3 queries with no hit at >=90/90: A0A2H1A5L3, C1G842, Q96WV6.
- 4 copies whose proteome has no SignalP file: their signal-peptide status is unknown.
- Multi-copy best hits: some queries have hundreds of identical copies (e.g. 1,284 for P32329). The choice of "best" copy is arbitrary among identical sequences and does not change the sequence, but it does change which proteome is named.
- The 16 unsearched proteins need their species embedded before they can be searched.

## Lower-threshold check (2026-12-07/08): decision 1, the three no-hit proteins are excluded

- Search: job 32797363 (highclock, DIAMOND, --sensitive --id 30 -e 1e-3, all alignments). Summary: `scripts/lowid_summary.txt`.
- Benchmark lengths match UniProt exactly (A0A2H1A5L3 2,608 aa; C1G842 218 aa; Q96WV6 3,971 aa), so the sequences are complete.
- Every hit is 100% identical over 97–100% of the benchmark sequence, but covers only 16–31% of the BFD copy (or 25% for Q96WV6). The BFD copies are longer multi-domain proteins that share the domain. There is no full-length copy in the embedded species.
- Decision (owner, 2026-12-08): excluded from the embedding analysis, as the other no-match and non-secreted proteins. Recorded here; the frozen v3 is unchanged.
- Mapping rule, to be used from now on: a hit counts only if query coverage AND subject coverage are both >= 90% and identity >= 90%. The earlier 103 mapped proteins all have subject coverage 100% (none below 80%), so they are unaffected.

Excluded in total: 22 non-secreted, 16 unsearched, 3 no full-length copy = 41. Mapped with embedded copies: 148 of 189.

## Correction (2026-12-08): SignalP recheck

Rechecked the 22 non-secreted copies and all 75 signal-peptide copies against the current SignalP store (both the gff3 calls and the results probabilities):
- All 75 signal-peptide calls agree in both sources. They are embedded in the extra run.
- Two rows were wrong in the earlier table: C4R2D7 (Komagataella phaffii F3677CFD_004384-T1, SP probability 0.998, cleavage 22) and J9VVN7 (Cryptococcus neoformans Y576 FE3297E2_001584-T1, SP probability 0.9997, cleavage 23). Both are positives. They are signal-peptide copies that are NOT embedded, so they are the next candidates for embedding (2 proteomes, not yet run).
- Two of the earlier "no SignalP file" copies now have no SignalP file at all (Metarhizium anisopliae NE FFD6D399_010551-T1 and Aspergillus fumigatus SCHI0323 F53C8FB1_002218-T1). They need SignalP run on their proteomes before they can be called.
- The other 18 non-secreted copies are SignalP-negative. The highest non-SP probabilities are 0.37 (Nosema F5B75129_001336), 0.31 (Cryptococcus 125.91) and 0.21 (S. cerevisiae F5BF8999_003612); none is above 0.5.

Counts now: embedded 148 of 189. Not embedded: 2 signal-peptide positives (embedding candidates), 18 SignalP-negative, 2 with no SignalP file, 3 no hit, 16 unsearched (sum 41).
Not run: the embedding of the two proteomes and the SignalP run on the two proteomes (both need a job approval).
