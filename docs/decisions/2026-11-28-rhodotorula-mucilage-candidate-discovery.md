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
`docs/handoffs/HANDOFF-2026-11-28-ablation-power-and-curation.md`, "the project can discover in clades it cannot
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

## Genome set for the two-level subtraction (proposal)

Source: the BFD project table `/bigdata/stajichlab/shared/projects/BFD/Fungi_BFD/samples.csv` (24,606 genomes, with
taxonomy columns; 529 are Pucciniomycotina: 261 Sporidiobolales, 160 Pucciniales, 39 Microbotryales,
about 35 Cystobasidiomycetes, about 25 other). Proteomes are in `input/pep`, and BUSCO is in
`results/genome_stats`. All BFD proteomes come from one annotation pipeline, which is the point: absence calls
across the focal/outgroup boundary are only believable when both sides were annotated the same way.
Per working rule 5 the PopSeq metadata is the source of truth; BFD's table is what I read. The relation between the two
tables is to be confirmed in Step 0, and a missing field goes to a PopSeq issue.

**Focal set (existing, from the Pangenome and Rodeo work):** one representative per *Rhodotorula* species plus the
*R. mucilaginosa* strains of interest. Check each one's annotation provenance first. The Pangenome notes record a
mixed 2023/2024 gene-model set (L-044), and 411 of Rodeo's *R. mucilaginosa* are not in BFD (125 are), so they
may not share BFD's pipeline. If they don't, the Tier B comparison uses BFD copies or re-annotated copies of the focal species.

**Outgroup set for Tier B (about 40 proteomes, one per species, spread across the lineages):**

| lineage | genera available in BFD (species) | take |
|---|---|---|
| Sporidiobolales, not *Rhodotorula* (closest) | *Rhodosporidiobolus* (azoricus, colostri, fluvialis, lusitaniae, microsporus, nylandii, odoratus, poonsookiae, ruineniae), *Sporobolomyces* (roseus, salmonicolor, pararoseus, johnsonii, koalae, others) | 5 + 5 |
| Cystobasidiomycetes | *Cystobasidium* (minutum, slooffiae, ongulense, pallidum, tubakii, onofrii), *Erythrobasidium* (3), *Naohidea*, *Cystastrum*, *Symmetrospora* (2) | about 9 |
| other Microbotryomycetes | *Leucosporidium* (3 spp.), *Glaciozyma* (3), *Phenoliferia* (3), *Meredithblackwellia*, *Heterogastridium*, *Curvibasidium*, *Pseudohyphozyma*, *Reniforma*, *Trigonosporomyces*, *Microbotryum* (2 of about 10 spp.) | about 14 |
| Agaricostilbomycetes | *Kondoa* (2), *Cystobasidiopsis*, *Sterigmatomyces*, *Kurtzmanomyces* | 4 |
| deeper Pucciniomycotina | *Mixia*, *Atractiella*, *Classicula*, *Phyllozyma*, *Tritirachium* | 5 |
| Pucciniales (far outgroup) | *Puccinia* (79 genomes), *Phakopsora* (51), *Melampsora*, *Hemileia*, others | 2 to 3 |

Selection rules, declared before looking at results: **one genome per species**, with the highest BUSCO among
those that pass a completeness gate (the gate value is chosen from the BUSCO distribution in Step 0, not guessed here);
**no metagenome-assembled genomes** (names containing `bin`, `MAG`, `CONCOCT`); **no genus-level duplicates beyond
the table's counts**, so *Microbotryum* (39 genomes) and *Puccinia* do not dominate. The closest relatives
(*Rhodosporidiobolus* and *Sporobolomyces*) are the informative ones for Tier B, because a *Rhodotorula*-only gene
absent from them is the strongest case. The deep outgroups are there to root, not to subtract.

Pucciniales proteomes are large and annotated differently from yeasts; keep at most three, and treat absence from
them as weak evidence.

**Clustering approach, my recommendation:**
- **OrthoFinder** on one set of about 55 proteomes: 12 to 15 focal *Rhodotorula* representatives (one per species) plus the
  outgroups above. That is the same size as the existing 43-genome subset run, so it is cheap, and it gives
  gene trees, duplications and HOGs, which Tier B needs for "expanded in *Rhodotorula*".
- **MMseqs2** (cluster or easy-search against the OrthoFinder representatives) to place every other *Rhodotorula*
  proteome, including the 411 *R. mucilaginosa*, onto those orthogroups. This answers Tier A at full strain count
  without a 500-genome OrthoFinder run, and the Pangenome's own table answers it independently for the subset.
- If the Pangenome's full run is usable, Tier A reads from it directly and the 55-genome run is used for Tier B only.
- The two methods are cross-checked on the shortlist: a candidate that the two disagree on is flagged, not dropped.

## Step 0 findings (2026-11-28)

Code and results are on branch `rhodotorula-step0-outgroups` (`analysis/rhodotorula_mucilage/outgroup_set.py`, tests, and
`docs/reports/data/rhodotorula_step0_2026-11-28/`).

1. **Outgroup set.** From BFD (529 Pucciniomycotina rows, 478 with BUSCO), the declared rules give **54 genomes at BUSCO gate 85**
   (57 at gate 80). That is more than the "about 40" first guessed. **Owner signed gate 80 on 2026-11-28** (57 genomes, `outgroups_gate80.tsv`; it adds the deep lineages *Atractiella*, *Classicula*, *Reniforma*). The genus caps (4 per genus, 3 rusts) were not objected to. 43 genomes have no BUSCO
   summary and were left out, not examined.
2. **Focal and outgroup proteomes come from different pipelines, and that is confirmed.** Rodeo's 280 proteomes are symlinks to
   funannotate `predict_results`; BFD has its own pipeline. The two share exactly one strain by name (*R. sphaerocarpa* NRRL Y-7192:
   6,110 proteins in Rodeo, 6,281 in BFD, a 3% difference). So a proteome-only comparison across the focal/outgroup boundary mixes
   annotation methods. The assembly-level search in Step 2 (miniprot or tblastn of each candidate against every outgroup assembly)
   is needed for Tier B as well as Tier A, and the OrthoFinder run should be read with that in mind.
3. **NRRL genomes.** `ExtremeRhodotorula_DraftGenomes/asm_stats.tsv` lists 7 NRRL assemblies (Y-12923, Y-17376, Y-2474, Y-2504,
   Y-2510, Y-7192, Y-7196). NRRL Y-2510 is the *R. mucilaginosa* reference of the population-genomics project
   (`Population_Genomics/Rhodotorula_mucilaginosa_NRRLY2510`, with GFF3). Which of the seven are *R. mucilaginosa* is not confirmed.
4. **A population-genomics and SNP-GWAS resource already exists** in that project: about 219 strains with a joint VCF, SNP tree,
   structure, population assignments (`Rmuc_PopAssigned.csv`) and a GWAS directory (`keep_strains_pheno_geno.tsv`, GEMMA/LMM).
   Population assignments are the natural way to choose the 40 strains across the species and to model population structure in
   the association. The SNP GWAS tests variants against a single reference; our gene-content association is a different question
   and does not duplicate it.
5. **Pilot labels.** The S1 to S21 labels of the biofilm pilot have names for S1 to S11 only
   (`Biofilm_Results_Table.csv`). S12 to S21 carry only an environment label in the files I read. The key for those ten is
   needed from the person who ran the assay.

### Step 0 (original statement, kept for reference). Inventory (decides how much of the rest is feasible)
- **Observed 2026-11-28 (read-only):** the full-run directory `Rhodotorula_Pangenome/Data/Results/orthofinder/Results_Nov18`
  contains `Log.txt` and `WorkingDirectory` but **no `Orthogroups/` directory**, so the full 276-genome orthogroup table does
  not exist there as of today. The 37-genome subset is the only confirmed table.
  All 80,089 DIAMOND result files are on disk, and the post-DIAMOND job (32459487) ran for 43,037 s and finished, but its log
  says it wrote the results to `/scratch/cona002/32459487/wd/OrthoFinder/Results_Nov25/`. Per-job scratch is cleared when the
  job ends, so unless the script copied them back (I found no `Results_Nov25` under the project), **the full-run orthogroups
  may have been lost**. Ask Cona before assuming either way. Regenerating needs only the post step, not the DIAMOND searches.
- **Annotation caveat (Pangenome learning L-044):** 90 of the 282 draft genomes were re-predicted without RNA-seq training
  and have different gene models, concentrated in the *non-mucilaginosa* species. Those are exactly Tier A's exclusion
  set, so absence there can be a gene-model artefact. The miniprot assembly-level search in Step 2 is therefore required for
  Tier A, not optional.
- **Owner decision (2026-11-28): if the Pangenome project's full-run orthogroups cannot be recovered, we run our own clustering**
  (the roughly 55-proteome OrthoFinder plus MMseqs2 placement below). Cona is not blocking.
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
curation table. Add a nested-subsample option to `explorations/ablation_power/run_power.py` (12/18/24/33 positive
clusters, several draws each), with a fixture test first, then fit the exponent. One SLURM job (about 1 h, `exfab`)
at a pinned commit, after the owner's go-ahead. It bears on how much curation is worth, not on this plan's
steps; do not let it block Step 0.

## Strain-level phenotype arm (owner decision, 2026-11-28)

The species-level mucilage contrast cannot be taken from the literature. Nunes et al. 2013 (doi 10.1128/AAC.01647-12)
measured crystal-violet biofilm on polystyrene for 61 isolates: *R. minuta* (n=2) and *R. mucilaginosa* (n=51) were
"medium" (A570 0.543, 0.449), *R. glutinis*, *R. dairenensis*, *R. pallida* and *C. slooffiae* "low" (< 0.160), with only
one or two isolates for each low species. *R. minuta* is as high as *R. mucilaginosa*, so the biofilm phenotype is not
species-private, and within *R. mucilaginosa* it varies widely (clinical 0.497 +/- 0.353, environmental 0.210 +/- 0.109,
P = 0.04, one isolate at 1.739). That measures attachment to plastic, not mucilage. No empirical mucilage data exist yet.

Therefore the phenotype arm is **within *R. mucilaginosa*, at strain level**, and the owner will phenotype a subset:

- **ISS strains.** Daudu 2020 (Cal Poly Pomona thesis; Paperpile `Daudu2020-wn`) gives crystal-violet biofilm
  (A590, days 0/1/3) for 32 ISS *R. mucilaginosa*; day 3 spans 0.17 to 1.08. Wilson et al. 2025
  (doi 10.1016/j.lssr.2025.01.002) reports increased capsule in ISS *Rhodotorula* against ATCC controls (abstract only
  read). About 30 genomes with ISS-style names (`IF#S[WG]-...`) are in Rodeo's `genomes.csv`, all *R. mucilaginosa*;
  they have **not** yet been matched one-to-one to the thesis strains.
- **DBVPG strains** (Italian culture collection). Rodeo has 119 DBVPG genomes: 84 *R. mucilaginosa*,
  3 *aff. mucilaginosa*, and non-*mucilaginosa* species (7 *dairenensis*, 3 *glutinis*, 3 *kratochvilovae*, 3
  *paludigena*, 2 *diobovata*, 2 *graminis*, 2 *toruloides*, others). The same assay on the non-*mucilaginosa* DBVPG
  strains would give a **species contrast in one lab and one protocol**, which the literature cannot supply.
- **Chinese strains** (owner, 2026-11-28; Rodeo `Strain_Summary.csv` Origin = China, 177 genomes: 127 *R. mucilaginosa*, 12
  *paludigena*, 8 *toruloides*, and others; collection prefixes TFCN 173, CHIFNET 30, XJ 3).
- **NRRL (US collection)** (owner): Rodeo has only **7** NRRL genomes (Origin America), one per species and only one
  *R. mucilaginosa*. Unless the NRRL strains to be assayed are already sequenced elsewhere, most of them have no genome
  and either need sequencing or cannot enter the association. To be confirmed with the owner.
- Four sources in all (ISS, DBVPG, China, NRRL), aim of about 40 *R. mucilaginosa* strains plus some from other species.
  Source of isolation is confounded with lineage and with assay batch, so the collection is a model term, not just
  a label.
- ISS, DBVPG and the Chinese strains have genomes in the Rodeo/Pangenome work, so phenotype joins to orthogroups directly.

**An in-house biofilm pilot already exists** (read-only survey, 2026-11-28): `/bigdata/stajichlab/shared/projects/Rhodotorula/Biofilm`
(owner jdhar007), with `00_input`, `Strain_Metadata`, `Flask_Growth_Assays`, `YPD_growth_curve` (23 strains, 72 h) and
`Genomics_PCA`. `Book_Assay_3.csv` lists 21 strains (S1 to S21) with an ethanol-solubilised crystal-violet OD and an
environment label (marsh/tidal flat, plant, insect, soil, snow/ice, food, clinical); OD runs from 0.80 to 2.58, a threefold spread
(ranking is unreplicated in the table I read, SDs are in the other files). `Biofilm_Results_Table.csv` gives 11 of them with strain names
(for example 130D-4, 17-334Y-2, 102C-2, 3M-1-1, JES-25-001) and a growth-normalised "SBF" value, and an acetic-acid elution variant
exists. The named strains look like the Chinese (TFCN) set. **I have not matched the 21 to Rodeo genomes**, and I
have not read the folder's methods. It should be reused, not redone: first, check the assay protocol is the one we will use for
the 40-strain set, so the pilot strains can be pooled with the new ones.

**Owner decision (2026-11-28): reuse the pilot.** The strain-to-genome mapping already exists in the same project:
`Biofilm/Strain_Metadata/02_output/final_rmuc_with_genome_names.csv` (216 *R. mucilaginosa* strains, collection ID, original
strain ID, genome name such as `TFCN_134A-3`; one strain, 25-332D-2, is marked "GENOME NOT FOUND") and
`master_strain_metadata.csv` (country, environment). The S1 to S21 labels in `Book_Assay_3.csv` still have to be tied to these names
for the 10 strains not named in `Biofilm_Results_Table.csv`; the assay script `01_codes/biofilm_assay.py` holds the S-to-well mapping and
the protocol to compare against the new assay.

**Genomes for the NRRL strains** (owner: already sequenced): Rodeo has only 7 NRRL genomes and BFD has 3 NRRL *Rhodotorula*
(*babjevae* Y-17696, *paludigena* Y-12924, *sphaerocarpa* Y-7192), so the NRRL *R. mucilaginosa* genomes are somewhere else.
`Rmuc_popgen_NRRLY2510` (a population-genomics project around NRRL Y-2510) is a candidate. Location to be confirmed with the owner.

Design cautions, to be settled before the assay is run:
- The ISS strains probably share ancestry, and the thesis suggests the isolation medium (PDA, R2A, blood agar) affects
  the result, so isolation medium is recorded per strain and the phylogeny enters the model (the Pangenome notes
  already use Pagel/Blomberg-style phylogenetic signal and a Scoary-style plan).
- Assay in replicate with a no-cell control; the thesis table shows no replicate structure.
- Pair the crystal-violet biofilm with at least one matrix readout (capsule stain, mucoidy, or secreted
  polysaccharide), since attachment and mucilage are different traits.

Step 6 becomes: association of orthogroup presence/absence and repeat-rich protein features with strain phenotype,
phylogeny-aware. The Step 5 curated seed and the Step 4 shortlist stay unchanged; the phenotype arm is the validation they lack.

## Open questions for the owner
1. Which assay readouts, how many replicates, and how many strains in the subset? (The association's power depends on
   the strain count and on how much phenotype spread there is.)
2. Is any in-house RNA-seq coming, and under what conditions?
3. Confirm the ISS strain names in `genomes.csv` against the thesis table.


**Pilot assay status (owner, 2026-11-28).** The pilot used ethanol-solubilised crystal violet (confirmed by the owner). The S-label to strain key for S11 to S21 is unknown to the owner and will be asked of Juhita; S1 to S10 are also unconfirmed. Until then the pilot is not usable for strain-level work. Still to ask: replicates per strain, and whether readings were growth-normalised.

**S11 identified (owner, 2026-11-28).** Pilot S11 (`Clinical`, OD 2.08) is DH4148, a bloodstream isolate from Dartmouth-Hitchcock. The Biofilm strain table lists it as Collection ID 334 (JES-025-001), with a genome at `/rhome/jdhar007/shared/projects/Rhodotorula/Rmuc_DH4148/JD/ncbi_final_run` (a separate project, not in Rodeo). Still unnamed: S12 to S21.
