# Class 2a curation in *Coccidioides*: repeat surface proteins from long-read genomes

**Working report — 2026-09-27.** Stajich lab, UC Riverside.
Companion to `docs/design/TOOL-ARCHITECTURE.md` (class 2a = repeat/avidity surface proteins) and
`docs/reports/2026-09-27-coccidioides-antigen-findings.md`.

> **Status: provisional, no experimental validation.** Reproducible from
> `pipelines/cocci_repeats/`. Read §5 before using the candidate list.

---

## 1. Why this was done

The class-2a model (repeat/avidity surface proteins) works within Saccharomycotina but misses
SOWgp. A transfer test (`explorations/model_review/repeat_structure_transfer.py`) showed
composition-agnostic repeat features help only marginally (2/5 → 3/5 recovered), and suggested
the real gap is that **training positives are long and Ser/Thr-rich (FLO11 1367 aa, ALS1 1260 aa)
while SOWgp is short and Pro/Cys-rich (324–422 aa)**. Length and composition are confounded
with clade in the current label set.

This is the curation step: find more repeat surface proteins in *Coccidioides* directly, using
**long-read assemblies**, where tandem arrays survive.

## 2. Data and method

| input | detail |
|---|---|
| long-read strains | 5 UArizona assemblies — *C. immitis* CiB10637, CiB10992, VFC140; *C. posadasii* Cpos1038, Cpos3700 (`shared/projects/Onygenales/Coccidioides/UArizona_strains/For_Marc`) |
| references | *C. immitis* RS and *C. posadasii* Silveira 2022 (FungiDB, from the pangenome) |
| repeat detection | periodicity-based and **composition-agnostic**: for each period *p*, score positions where s[i] == s[i+p], take the best *p*, delimit the region sustaining it. Reports period, copy number, extent and the repeat unit. |
| secretion | **SignalP 6** (GPU build, `short_gpu`) — 436–686 secreted proteins per proteome |
| composition | Ser+Thr, Pro, Cys, Gly+Ala, charged, top-3 residue fraction |

**Why long reads matter:** tandem arrays collapse or fragment in short-read assemblies, and
copy number is precisely the feature being measured. Long-read strains yielded ~9 repeat
proteins each against ~6 per short-read reference.

## 3. Validation — the detector recovers published repeat biology

Run blind on known proteins, it reproduces the literature:

| protein | detected period | detected copies | published |
|---|---|---|---|
| SOWgp58 | **47** | 3.8 | 41–47 aa repeat, 4 copies (Hung et al. 2002) |
| SOWgp82 | **47** | 5.8 | 6 copies |
| BAD1 | **24** | 26.9 | its characterized 24-aa tandem repeat |
| ALS1 | **36** | 9.9 | Als 36-aa tandem repeat |
| Ag2/PRA, CF antigen, RodA | — | 0 | correctly, these are not repeat proteins |

## 4. Findings

### 4.1 41 class-2a candidates

71,044 proteins profiled → 58 with a substantial tandem repeat → **41 that are also secreted**
(`pipelines/cocci_repeats/class2a_candidates.tsv`).

| composition class | n | exemplar |
|---|---|---|
| **Pro/Cys-rich (SOWgp / BAD1 type)** | **20** | SOWgp itself |
| Ser/Thr-rich (FLO / ALS type) | 10 | the period-17 family below |
| other | 11 | — |

**Pro/Cys-rich repeats outnumber Ser/Thr-rich 2:1 in *Coccidioides*.** This is the concrete
reason a FLO/ALS-trained class-2a model fails here, and these 20 are the training examples the
model was missing.

### 4.2 SOWgp copy-number variation, measured directly

| genome | protein | length | repeat copies |
|---|---|---|---|
| *C. immitis* RS | CIMG_04613 | 324 aa | **3.4** |
| *C. immitis* CiB10637 | CIB10637_003943 | 371 aa | **4.4** |
| *C. immitis* CiB10992 | CIB10992_003451 | 371 aa | **4.4** |
| *C. posadasii* Silveira | QVM09276.1 | 328 aa | **3.8** |

This is the repeat-length variation *measured on assemblies that can represent it*, rather
than inferred from allele sizes. It is consistent with the published 58/66/82 kDa size series.

> **Not detected in VFC140, Cpos1038 or Cpos3700.** Do **not** read this as absence. It may be
> a real deletion, a repeat array below the detection threshold (coverage ≥ 0.25, ≥ 2.5
> copies), a collapsed array, or a gene-model failure. Resolving this requires read-depth
> analysis at the locus (§6). Given SOWgp's 92% pangenome prevalence reported in the antigen
> study, some genuine absence is plausible — but it is not established here.

### 4.3 A Ser/Thr-rich period-17 family, with copy-number variation

10 members across 6 strains, 423–462 aa, ~31% Ser+Thr, 7–9 repeat copies — i.e. genuinely
FLO/ALS-like in composition. Distribution is uneven:

| strain group | members |
|---|---|
| *C. posadasii* Cpos1038 | **5** |
| *C. immitis* CiB10637 / CiB10992 | 2 |
| *C. immitis* VFC140 | 2 |
| *C. posadasii* Silveira | 1 |

Five copies in one strain against one in another is an expanded family with apparent
copy-number variation, and it is the closest thing *Coccidioides* has to a classical
Ser/Thr-rich adhesin family. It has not been characterized here and deserves its own look.

### 4.4 Other recurring signals

- A **period-76, 305 aa protein at coverage 1.00** appears in five of seven genomes.
- A **period-34, Pro-rich (~27%) family** recurs across strains at 355–534 aa.

Neither is identified; both are single-family leads worth a targeted look.

### 4.4a Follow-up (2026-09-28) — one closed, one real and already in the dataset

- **Period-76 is polyubiquitin, not an adhesin candidate.** The repeat unit
  (`MQIFVKTLTGKTITLEVESSDTIDNVKTKIQDKEGIPPDQQRLIFAGKQLEDGRTLSDYNIQKESTLHLVLRLRGG`) is the
  canonical 76-aa eukaryotic ubiquitin monomer, exactly. The protein is a 4-copy polyubiquitin
  precursor (`CIMG_12861` and orthologs in 4 other genomes) — a universal, cytoplasmic,
  housekeeping gene. The periodicity detector worked correctly; the biology is mundane. **Closed,
  not a lead.**
- **Period-34 is `CIMG_00195` and its orthologs — already one of the 41 class2a candidates**
  (labeled `ProCys_rich(SOWgp_BAD1_type)`, SignalP-secreted), so it was already included as a
  training positive in the §6a retrain test without ever being singled out as its own family.
  Found in **6 of 7 genomes** (no call in the Silveira reference; one genome, *C. posadasii*
  Cpos3700, carries two paralogs), copy number 3.7–4.8 — itself copy-number-polymorphic, the
  same pattern SOWgp shows. Its repeat unit (`CEPHGDHWHCPPGVPEPTTPPP...`, ~4–5 copies) carries
  **2 Cys + 3 His per 34 aa repeat** — a distinct chemistry from SOWgp/BAD1's plain Pro/Cys
  composition. Initially reported here as "not yet identified against Pfam" (an EBI HMMER
  web-API lookup failed with a 405, not a genuine no-hit) — **corrected 2026-09-28, same day**:
  checking UniProt directly (`J3KGH2`, the user's find) shows this is now Pfam-covered.
  UniProt/InterPro currently call **PF28210 "DUF8375"** (aa 47–131, N-terminal, one copy) followed
  by **PF28209 "Histidine triad hairpin domain"** (7 tandem copies at 137–157, 196–213, 267–281,
  301–315, 335–349, 404–418, 438–452) — both very recent Pfam accessions, added after whatever
  Pfam build the earlier HMMER attempt would have hit, which is the actual reason it looked
  unidentified. AlphaFold's model (mean pLDDT 58.9) is consistent with substantial disorder
  overall, but not uniformly: the DUF8375 region is moderately confident (mean pLDDT 70.7,
  aa 47–131) while the repeat array (aa 121–460, mean pLDDT 61.5) and both termini (~30–33) are
  lower-confidence. So "mostly disordered" is directionally right but not a formless blob — it
  has a real, now-named domain architecture: one DUF8375 domain followed by a tandem array of
  histidine-triad hairpin repeats.

### 4.5 Spherule vs mycelium expression of the Pro/Cys-rich (SOWgp-class) candidates

`pipelines/cocci_repeats/04_procys_rs_expression.py`. The RNA-seq
(`Coccidioides_UCSD_SpheruleMycelium/reports/RS1_kallisto.TPM.csv`) is quantified on
*C. immitis* RS transcripts only. So each of the 20 `ProCys_rich(SOWgp_BAD1_type)` candidates
was mapped to RS by DIAMOND blastp best hit (`--ultra-sensitive`, masking off, E ≤ 1e-5).
All mapped hits cover 89–100% of the query. Per-candidate mapping: `procys_rs_map.tsv`.

The 20 candidates collapse to **5 RS loci**, plus **1 family with no RS gene model**:

| RS locus | what it is | candidates (strains) | Myc r1 / r2 | Sph48h r1 / r2 | Sph8d r1 / r2 | log2FC 48h/Myc | log2FC 8d/Myc |
|---|---|---|---|---|---|---|---|
| `CIMG_04613` | SOWgp, period 47 | 4 (RS, CiB10637, CiB10992, Silveira) | 11.1 / 15.1 | **14,063 / 15,938** | 5,486 / 4,193 | **+10.1** | **+8.4** |
| `CIMG_07912` | period 7–14, 105 aa | 5 (RS, CiB10637, CiB10992, Cpos1038, Cpos3700) | 5.5 / 7.5 | 7.0 / 13.3 | 18.4 / 20.1 | +0.6 | +1.4 |
| `CIMG_04070` | RS ortholog of a Cpos1038 period-9 candidate | 1 (Cpos1038) | 7.1 / 16.7 | 5.8 / 5.4 | 4.5 / 3.6 | −1.0 | −1.4 |
| `CIMG_00195` | DUF8375 + His-triad hairpin repeats, period 34 (§4.4a) | 5 (RS, CiB10637, CiB10992, VFC140, Cpos3700) | 6.5 / 4.4 | 4.6 / 3.1 | 1.5 / 1.2 | −0.4 | −1.5 |
| `CIMG_09489` | RS ortholog of a Silveira period-19 candidate | 1 (Silveira) | 1.0 / 2.8 | 1.0 / 2.3 | 1.4 / 1.4 | −0.1 | −0.3 |
| *(none)* | Pro-rich (34–39% Pro) period 16–20 family | 4 (CiB10637, Cpos1038, Cpos3700, Silveira) | — | — | — | — | — |

TPM values are per replicate. log2FC = log2((mean + 1) / (mycelium mean + 1)).
Full table: `procys_rs_tpm.tsv`.

What the data show:

- **Only SOWgp is spherule-induced.** It reaches ~15,000 TPM at 48 h, about 1,000× mycelium.
  This matches SOWgp's known spherule-specific expression (Hung et al. 2002). It also confirms
  that the RS mapping and TPM join put a known gene in the right place.
- **`CIMG_00195` is expressed at low levels in all conditions** (1–6 TPM). It is lowest in
  8-day spherules. There is no evidence here that it is a spherule-phase protein.
- `CIMG_07912` rises from ~6.5 TPM (mycelium) to ~19 TPM (8-day spherule). The absolute
  level is low.
- `CIMG_04070` and `CIMG_09489` were called repeat proteins only in Cpos1038 and Silveira.
  Their RS orthologs were not called repeat proteins in RS. Their expression is low and flat.

**The Pro-rich period-16/20 family has no RS expression value, and this is not evidence of no
expression.** The four members are one family (56–89% identity to each other by DIAMOND).
None of them has any RS protein hit, even at E ≤ 10. But tblastn against the RS genome
(FungiDB-46, SEG off) finds the locus at **GG704916:578013–578609 (minus strand)**
(CiB10637 member: 86% identity over aa 1–172). The FungiDB RS proteome has no gene model
there; the gene ID `CIMG_03148` is missing from the numbering between `CIMG_03147` and
`CIMG_03149` at this position. The kallisto index has no transcript for it either. So this
family is an **RS annotation gap**. `CIMG_13683` overlaps the locus on the opposite strand,
so its TPM (2–5) does not measure this family. To measure this family, add a gene model at
this locus and re-quantify.

Limits of this table: 2 replicates per condition; no differential-expression test; log2FC is
descriptive only. Expression is measured in *C. immitis* RS only. It does not show expression
in the other strains.

## 5. Limitations

1. **Secretion is SignalP-only.** No GPI-anchor prediction was run, so genuinely cell-wall
   anchored proteins without a classical signal peptide are missed. NetGPI/PredGPI is the
   obvious addition.
2. **Absence is not established** (§4.2) — repeat arrays collapse, gene models fail, and the
   detection threshold is arbitrary.
3. **Thresholds are arbitrary**: coverage ≥ 0.25 and ≥ 2.5 copies were chosen to recover the
   known positives, not derived from anything.
4. **Degenerate repeats are under-detected.** FLO11 itself scores only 0.045 coverage under
   this detector because its repeats are diverged — so this method finds *regular* arrays and
   will miss diverged ones. Real *Coccidioides* adhesins with degenerate repeats are likely
   being missed.
5. **No functional evidence** for any candidate. These are training examples and hypotheses.
6. Gene models differ between the long-read annotations and the FungiDB references, so
   cross-strain comparisons of counts carry annotation noise.

## 6. Next steps

1. **Feed the 20 Pro/Cys-rich candidates back into the class-2a model** as training positives
   and re-run the transfer test. This is the direct test of whether curation closes the
   SOWgp gap identified in `repeat_structure_transfer.py`.
2. **Read-depth at the SOWgp locus** across the strains lacking a call, and across the 402
   SRA WGS runs, to separate real absence from assembly and annotation artifact.
3. **Add NetGPI** to the surface filter (limitation 1).
4. **Identify the period-17 family** (§4.3's expanded Ser/Thr-rich family, 10 members, 5 copies
   in Cpos1038 vs 1 in Silveira) — still open. (Period-76 and period-34 are done: §4.4a —
   period-76 is polyubiquitin, closed; period-34 is `CIMG_00195`/orthologs, named, but its
   Cys/His-rich repeat unit is not yet matched to a Pfam family.)
5. **Extend to Onygenales** — *Histoplasma*, *Blastomyces*, *Paracoccidioides* long-read
   genomes, to test whether the Pro/Cys-rich repeat class is an Onygenales-wide feature
   (BAD1 suggests it is).

## 6a. The retrain test (2026-09-28) — positive result, with a leakage caveat

Item 6.1 above, done: `explorations/model_review/repeat_structure_transfer_2a_retrain.py` adds the
class2a candidates as training positives and re-runs `repeat_structure_transfer.py`'s transfer
test. **Held-out integrity was checked by direct alignment, not by trusting the candidate
table's own labels**: each of the 41 candidates was aligned (Biopython, BLOSUM62 local) against
all 5 TEST proteins, and 5 turned out to literally be SOWgp orthologs from other strains
(63.6–100% identity) — including one, Silveira `QVM10648.1`, that the repeat profiler had
labeled `other`, not `ProCys_rich`. Those 5 are excluded from training; 36 remain.

| training set | repeat-structure recovery | SOWgp58 | SOWgp66 |
|---|---|---|---|
| baseline (Saccharomycotina only) | 3/5 | 0.334 | 0.450 |
| + all 36 non-SOWgp candidates | **5/5** | **0.701** | **0.741** |
| + only the 16 non-SOWgp Pro/Cys-rich candidates | 4/5 | 0.475 (still misses) | 0.516 |

This clears the handoff's stated success bar (both SOWgp58 and SOWgp66 cross 0.5) when all 36
candidates are added. Two things temper that:

- **Composition-only features stay at 2/5 regardless of retraining** — adding these positives
  only helps the repeat-*structure* features, which is consistent with the original hypothesis
  (length/composition confound broken by architecturally-similar, compositionally-different
  positives), not just "more Coccidioides data helps everything."
- **Leakage risk that isn't fully ruled out**: 3 of the 5 TEST targets (SOWgp58/66/82) are
  *Coccidioides* proteins, and so are all 36 added positives (same genomes, different loci).
  The model may be partly learning genome-specific composition/repeat quirks common to
  *Coccidioides* repeat proteins generally, not a truly clade-general adhesin signature — the
  fact that BAD1 (*Histoplasma*) and CspA (*Aspergillus*) were already recovered at baseline
  and barely move means this experiment mainly speaks to within-species transfer, not the
  cross-genus claim the original test was designed around. A cleaner version of this test would
  need Pro/Cys-rich repeat-protein positives from *Histoplasma*/*Blastomyces* genomes, not more
  *Coccidioides* ones.
- **The 16 Pro/Cys-rich-only variant is the more conservative, better-matched-hypothesis test**
  and only gets to 4/5 (SOWgp58 still misses at 0.475) — the full-36 result is partly carried by
  the 20 non-Pro/Cys-rich candidates (10 Ser/Thr-rich, 11 "other"), which weakens the specific
  "Pro/Cys-rich architecture closes the gap" story from the handoff.

**Caveat carried forward unchanged:** all 41 candidates remain unvalidated computational
predictions.

## 7. Files

`pipelines/cocci_repeats/`:

| file | contents |
|---|---|
| `01_signalp.sh` | SignalP 6 (GPU) over long-read + reference proteomes |
| `02_repeat_profile.py` | periodicity-based repeat detection + composition |
| `03_repeat_surface_candidates.py` | join to class-2a candidates |
| `04_procys_rs_expression.py` | §4.5: map Pro/Cys-rich candidates to RS (DIAMOND), join RS1 TPM → `procys_rs_map.tsv`, `procys_rs_tpm.tsv` |

`explorations/model_review/`:

| file | contents |
|---|---|
| `repeat_structure_transfer_2a_retrain.py` | §6a retrain test: adds class2a candidates as training positives, checks held-out integrity by direct alignment against the TEST proteins |
| `class2a_candidates.tsv` | **the 41 candidates** |
| `repeat_profile_{longread,reference}.tsv` | full per-protein profiles (untracked, regenerable) |

## 8. Sources

- Hung CY, Yu JJ, Seshan KR, Reichard U, Cole GT. 2002. *Infect Immun* 70:3443-56. https://doi.org/10.1128/IAI.70.7.3443-3456.2002 — SOWgp tandem repeats and size alleles.
- Teufel F, et al. 2022. SignalP 6.0. *Nat Biotechnol*. https://doi.org/10.1038/s41587-021-01156-3
- Long-read assemblies: `shared/projects/Onygenales/Coccidioides/UArizona_strains/For_Marc`

---

## Addendum 2026-09-30: the retrain test replicates on an independent candidate set

Section 6a used the 41 secreted candidates from `02_repeat_profile.py` + `03`. A second,
differently-derived candidate set now exists: `14_repeat_detect_general.py` + `03`, after the
2026-09-30 SignalP re-run, gives **58** secreted candidates (36 shared with the 41, 22 gained,
5 lost). Re-running the same test on it is a real robustness check, because the two sets come
from different detectors with different failure modes.

Run: `repeat_structure_transfer_2a_retrain.py --candidates
pipelines/cocci_repeats/class2a_candidates_general.tsv` (the `--candidates` flag was added for
this; the default reproduces section 6a exactly).

| arm | features | 41-set (36 kept) | 58-set (51 kept) |
|---|---|---|---|
| baseline | composition | 2/5 | 2/5 |
| baseline | repeat structure | 3/5 (SOWgp58 0.334) | 3/5 (SOWgp58 0.334) |
| +all candidates | composition | 2/5 | 2/5 |
| **+all candidates** | **repeat structure** | **5/5** (0.701 / 0.741) | **5/5** (0.685 / 0.693) |
| +procys only | composition | 2/5 | **5/5** (0.665 / 0.749) |
| +procys only | repeat structure | 4/5 (0.475 / 0.516) | 2/5 (0.362 / 0.395) |

**The main result holds.** Adding class-2a candidates takes repeat-structure recovery from 3/5
to 5/5, with both SOWgp58 and SOWgp66 above 0.5, on 51 candidates as well as on 36. Composition
features stay at 2/5 in both. That is the pattern section 6a predicted, now seen twice on
non-identical inputs.

**The `+procys_only` arm is not a finding, in either direction.** It inverted between the two
runs. Both sets happen to contain 16 Pro/Cys-rich candidates after the TEST-ortholog exclusion,
but they are **not the same 16** — the underlying sets are 20 and 21 proteins sharing 16:

- dropped from the new set: `CPOS1038_008584-T1`, `CPOS3700_002661-T1`, `QVM10969.1`,
  `QVM13252.1` — exactly the four Pro/Gly-rich proteins the new detector cannot call
  (`REPORT_2026-09-29_repeat_detector_divergence.md`, section 4.4);
- added: `CIMG_05576`, `CIMG_10851`, `CIB10637_004729`, `CIB10992_002655`, `VFC140_004201-T1`.

A 4-protein swap on n=16 flipping the result both ways means this arm is under-powered. Neither
the earlier 4/5 nor the new 2/5 should be quoted.

**One result to treat with suspicion.** `+procys_only` reaching **5/5 on composition features**
is the leakage signature section 6a warned about, not a success. All added positives are
*Coccidioides* proteins; if the new Pro/Cys set is compositionally closer to SOWgp while
staying under the 60% identity exclusion, a composition model can score SOWgp by recognising
"Coccidioides Pro/Cys protein" rather than adhesin architecture. The leakage filter did fire
correctly and hard here — it excluded 7 of 58, including `VFC140_004201-T1` at **99.6%**
identity to SOWgp58, a protein only identified as SOWgp on 2026-09-30 (see the correction in
`pipelines/cocci_repeats/REPORT_2026-09-29_sowgp_repeat_structure.md`). That it caught a
previously unrecognised SOWgp ortholog by alignment alone is the strongest evidence so far that
the held-out check works as intended.

**Unchanged caveats.** All added positives are still *Coccidioides*, so the cross-clade leakage
concern in section 6a stands in full. These candidates remain computational predictions with no
functional validation.

Also fixed in this pass: the arm labels in `repeat_structure_transfer_2a_retrain.py` had the
counts **hardcoded** as "36" and "16". Any run on a different candidate set was silently
mislabelled. They are now computed from the data.
