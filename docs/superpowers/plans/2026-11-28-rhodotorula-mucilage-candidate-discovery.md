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

## Steps

### Step 0. Inventory (decides how much of the rest is feasible)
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
detectability features only where a module is missing. The filter is a ranking, with no hard cut, because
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
