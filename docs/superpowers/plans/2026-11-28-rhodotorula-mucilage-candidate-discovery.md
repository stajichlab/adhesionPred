# Plan: candidate discovery for the *Rhodotorula mucilaginosa* mucilage and biofilm matrix (2026-11-28)

Status: **draft for owner approval.** Nothing here has been run. Decisions D1 to D4 come from the owner's
statements of 2026-11-28; everything else is a proposal.

## Goal

Find novel, lineage-specific proteins that plausibly build the secreted mucilage of *R. mucilaginosa* or
contribute to its biofilms. They are not expected to be homologs of FLO11 or AGA1. They are expected to share
*properties* with them: repeat-rich low-complexity regions, Ser/Thr-rich glycosylated stalks, surface anchoring.
The repeat unit is unknown, so no step may depend on knowing it.

The deliverable is a **ranked shortlist for follow-up** (RNA-seq, knockouts), not a validated set. The benchmark
(`adhesion_v1`) has no Pucciniomycotina truth, so no score here can say the candidates are right (see
`docs/HANDOFF-2026-11-28-ablation-power-and-curation.md`, "the project can discover in clades it cannot
evaluate in").

## Decisions so far

- **D1.** The goal is non-homologous, property-sharing proteins, not Rhodotorula homologs of ascomycete adhesins.
- **D2.** Subtraction is done in **two tiers**, answering two different questions (below). Neither tier
  excludes the other's reference set.
- **D3.** Mucilage/secretion (species-specific, against sister lineages) and biofilm (condition-dependent) are
  kept as separate questions. Genome comparison nominates for both; only expression can speak to biofilm.
- **D4.** A pangenome approach is wanted if it is affordable; its cost is measured in step 0, not assumed.

## The two subtraction tiers

| | Tier A: species-specific | Tier B: genus-specific |
|---|---|---|
| Question | What does *R. mucilaginosa* have that other *Rhodotorula* do not? | What does *Rhodotorula* have that other Pucciniomycotina do not? |
| Focal set | *R. mucilaginosa* genomes | all *Rhodotorula* genomes |
| Exclusion set | other *Rhodotorula* species | other Pucciniomycotina (not *Rhodotorula*) |
| Relates to | the robust mucilage phenotype against less-mucilaginous sisters | genus-wide cell-surface/matrix biology |
| Main risk | few sister genomes, so absences are noisy | wider but noisier orphan set |

A protein can be a Tier B hit and not a Tier A hit (genus-wide), or the reverse (an R. mucilaginosa innovation).
Both labels are kept on every candidate.

## Existing data to build on (read-only survey, 2026-11-28)

Read from `/bigdata/stajichlab/shared/projects/Rhodotorula/` over ssh; nothing was written there and nothing was
run. Per working rule 2, we read these and write only into our own `bench/<test-id>_<what>/`.

| Resource | What is in it | Use here |
|---|---|---|
| `Rhodotorula_Rodeo` | 555-row `genomes.csv` (411 *R. mucilaginosa*, about 140 other *Rhodotorula* in a dozen or more species, plus a few outgroups: *Cystobasidium*, *Pseudomicrostroma*, *Curvibasidium*, *Sporobolomyces*); 280 proteomes in `input/pep`; a DuckDB with IDP, GPI (`predgpi`), Pfam, MEROPS, CAZy per protein; `REPORT_secretome.md` (GPI-anchored secretome, enrichment tests); IDP reports | Step 1 features already computed for about 270 genomes. Tier A genome set. |
| `Rhodotorula_Pangenome` (owner cona002) | OrthoFinder 3.1.0 on 283 proteomes (276 after 7 exclusions) with *Cystobasidium* and *Pseudomicrostroma* as outgroups; a 37-genome subset run with HOGs, gene-tree duplications, core/accessory classification, eggNOG, miniprot assembly copy-number (D-052) | Step 2 orthogroups. Tier A and B queries run on its table rather than a new OrthoFinder run. |
| `Rhodotorula_Metabolites/...` | MS data and MS2/phenotype exploration | Not mucilage or biofilm data as far as a keyword search shows; **not examined further**. Parked unless the owner points to something specific. |

What the survey found, and what it does not settle:

- **The full pangenome run may not be finished.** Its TODO (as of 2026-11-25) says the DIAMOND array was broken by a
  repository move and then resumed (array 32435842 finished 578/578), and a post-DIAMOND job (32459487) followed.
  I did not confirm that a full-run orthogroup table exists. The 37-genome subset run does have results. Step 0
  must check this before anything relies on the full run.
- **Tier B's exclusion set is thin in these data.** The Rodeo and Pangenome sets are almost entirely *Rhodotorula*,
  with two or three non-*Rhodotorula* outgroups. Tier B needs more Pucciniomycotina genomes from PopSeq
  metadata, and they should be annotated the same way, because mixed annotation methods fake absences
  (the Pangenome notes already record a mixed 2023/2024 gene-model set, L-044, and removed NCBI outgroups pending
  re-annotation, D-010/D-011).
- **No mucilage or biofilm phenotype was found** in the project plans or TODOs I searched. The "sister lineages that
  are less mucilaginous" contrast (open question 1) still needs the owner or the literature.
- The Pangenome repo has its own conventions (mycelium living repo, `.living/` logs, no subsetting without
  confirmation). It belongs to its owner; propose changes there rather than editing it.
- Genome-level caveats from that repo bear directly on Step 2: hybrid diploids (about 15-16k proteins) and four
  large genomes (11-14k genes) inflate copy number and can fake presence; classify on presence/absence for those.

## Steps

### Step 0. Inventory (decides how much of the rest is feasible)
- **First, ask the owner of the Pangenome repo (or check its `Results_*` directory) whether the full 276-genome
  orthogroup table is finished and usable.** If so, Tier A and Tier B are queries on it plus a handful of extra
  Pucciniomycotina proteomes placed by a reference-based step (miniprot or per-gene search, as in that repo's own
  `Docs/PANGENOME_WORKFLOW.md`). If not, the subset result (37 genomes, up to 3 per species) is enough for a first
  Tier A pass.
- Get the Pucciniomycotina genome list **from PopSeq metadata** (working rule 5). If a field is missing (taxonomy,
  assembly level, annotation source), open an issue in `stajichlab/PopSeq`; do not write a new NCBI query here.
- Count genomes per tier, and per genome record assembly quality, annotation source (own gene models or
  transferred), BUSCO completeness. Mixed annotation methods fake absences, so this decides what can be
  compared. The result is a table committed as a small output.
- Check for public *Rhodotorula* biofilm or mucilage RNA-seq (also through the PopSeq metadata route). Record the
  answer either way.
- **Pangenome cost estimate** from the genome counts: orthogroup inference scales with proteome count, and the
  decision rule is below.

### Step 1. Property filter (alignment-free)
Features per protein, none of which need the repeat unit:
composition (S/T/P/N/Q), length, disorder fraction, signal peptide, GPI and TM topology, N- and O-glycosylation
site density, and repeat *detectability* (tandem periodicity, internal self-similarity, low-complexity fraction).
Reuse the sorting-hat modules (`gpi`, `disorder`, `tm`, `repeat02`) through the module wrappers; add
detectability features only where a module is missing. The Rodeo database already holds IDP regions, GPI calls
and Pfam hits for about 270 genomes. Use them for a first pass and check them against our modules on a small
sample, since the two tool sets may disagree (different predictors, thresholds). Which one is authoritative is an
owner decision, and it is not made here. The filter is a ranking, with no hard cut, because
composition over-calls surface glycoproteins in general (12% adhesin precision on S288C).

### Step 2. Orthology and subtraction
- Infer orthogroups on the Step 0 genome set (OrthoFinder or equivalent, decided in step 0), run once with
  all genomes so both tiers read the same orthogroups.
- Tier A and Tier B membership are then *queries on the orthogroup table*, not separate runs.
- Distinguish absent from missed: for each candidate orphan, search the other genomes' **assemblies** (tblastn
  or miniprot) and with a profile of the focal family. Repeat-rich proteins evolve fast and often fall below
  BLAST thresholds without being absent, so a hit here demotes "orphan" to "diverged ortholog".
- Include expanded families: copy-number gain in the focal group counts as lineage-specific even when orthologs exist.

### Step 3. Structure as a second opinion
AlphaFold on the shortlist only. Low pLDDT is expected for a repeat stalk and is not evidence against. Use it
to flag the *architecture* (ordered terminal domain plus disordered repeat stalk), and Foldseek on the ordered
part. Round 2 showed structural hits on the 12 known PF21671 proteins did not generalise, so this step ranks
and does not confirm.

### Step 4. Integration and shortlist
Join Steps 1 to 3 into one table per candidate: property score, Tier A/B labels, ortholog-search verdict,
architecture flag, and the evidence each rests on. Rank by a declared rule written **before** looking at the
list (as in the power-calibration lesson). Output: the table, and a short report.

### Step 5. Sanity check against a curated seed (small, answerable now)
Curate about a dozen *Rhodotorula* or Pucciniomycotina cell-surface/matrix proteins from the literature (UniProt/NCBI
accessions, working rule 5; no JGI IDs). Ask only: **do the Step 1 filters rank these high?** This is the
"dozen curated entries" reframing from the handoff, and it is a check on the ranking, not a benchmark.
It also checks the two known-12 PF21671 proteins as expected hits. Do not cite the round 1 candidates
(e.g. M7WU28) as findings: round 2 refuted them.

### Step 6. Expression (when data exist)
If Step 0 finds public data, or the owner's RNA-seq arrives: rank candidates by condition-responsiveness
(biofilm against planktonic, mucilage-producing against not). This is the only step that addresses the
biofilm question rather than nominating for it.

## Pangenome decision rule (step 0 output)
This rule now applies to *extending* an existing Pangenome run, not to starting one. Do not launch a new
OrthoFinder run on genomes that are already in the Pangenome project's table.
- Up to a few dozen proteomes: one all-vs-all orthogroup run is cheap (CPU, hours). Do it, and treat the
  orthogroup table as the pangenome (core, shell, cloud, and per-tier presence/absence).
- Hundreds of proteomes: use a hierarchical or reference-based approach instead (focal group first, then
  place the rest), and say so.
- Either way, report the pangenome as a by-product of Step 2; a separate pangenome project is not needed
  unless Step 0 shows the genome set is large and well annotated.

## Compute and layout (working rules)
- All analysis on the HPCC; the laptop edits code, runs git, submits, and reads results. Every SLURM submission
  needs the owner's go-ahead for that job.
- One-off exploration goes in `~/projects/adhesionPred/bench/<test-id>_<what>/` on the HPCC.
  Large temporary files (genomes, AlphaFold) go to `$SCRATCH`; only small final tables are kept.
- Code goes in the repo with a fixture test per piece. Nothing is written to the shared group folder.

## What this plan does not claim
- No candidate is validated. Pucciniomycotina has no truth set in the benchmark.
- Property similarity to FLO11/AGA1 is a hypothesis about function, not evidence of it.
- Tier A depends on how many close sister genomes exist; Step 0 may show it is underpowered.

## Parallel task: the learning curve
Independent of the above, from the 2026-11-28 handoff, open measurement 1: replace the 1/√N assumption in the
curation table. Add a nested-subsample option to `analysis/ablation_power/run_power.py` (12/18/24/33 positive
clusters, several draws each), with a fixture test first, then fit the exponent. One SLURM job (about 1 h, `exfab`)
at a pinned commit, after the owner's go-ahead. It bears on how much curation is worth, not on this plan's
steps; do not let it block Step 0.

## Open questions for the owner
1. Is the sister-lineage set for Tier A known, i.e. which *Rhodotorula* species should count as "less mucilaginous"?
   If the phenotype is not known per species, Tier A treats all other *Rhodotorula* as the exclusion set and the
   phenotype contrast is left to interpretation.
2. Is there any in-house RNA-seq coming, and what conditions? This sets whether Step 6 is a plan or a hope.
