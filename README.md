# adhesionPred: tools for fungal cell-surface and cell-wall proteins

This repository holds a set of tools and analyses for finding and sorting fungal cell-surface proteins: signal-peptide proteins,
GPI-anchored cell-wall proteins, tandem-repeat adhesins (flocculin/ALS/EPA-like), wall-family domain proteins and a few others.

There is **no single "adhesin predictor"**. "Adhesin", "antigen" and "biofilm factor" are outcomes, not sequence features, and the
evidence in this repository showed that one model for all of them is the wrong target (`docs/design/TOOL-ARCHITECTURE.md`). The
original ESM-2 classifier turned out to be a surface-glycoprotein detector rather than an adhesin predictor (it matched a
model of amino-acid composition plus length) and was removed on 2026-11-26; it is recoverable at tag `legacy-2026-11-26`. What you can use today are the components below. Each states what it measures and what it
does not.

## What is usable now

| Component | What it does | Status |
|---|---|---|
| [`cellsurface_sorting_hat`](#1-cellsurface_sorting_hat-sort-a-proteome-into-surface-categories) | Reads tool results for a proteome (SignalP, Pfam, repeat detectors, TMHMM, allergen BLAST) and writes per-protein calls with explicit evidence and a three-valued logic (called / not called / not assessable) | Engine, module wrappers, calibration commands and HPCC job scripts exist. Each call has a measured status per species where truth data allowed it (`docs/design/CLASSES.md`) |
| [AGA1-class tools](#2-aga1-class-tools-flocculin-like-sertthr-rich-gpi-wall-proteins) (`pipelines/aga1_class/`) | Rule-based flags and a features-only classifier for Ser/Thr-rich, repeat-bearing, GPI-anchored wall proteins; scripts to run SignalP, PredGPI and AIUPred on whole proteomes and summarise them | Research tools with measured performance on labelled sets (see `docs/reports/`); not a validated predictor |
| Repeat detectors (`pipelines/cocci_repeats/02_repeat_profile.py`, `14_repeat_detect_general.py`) | Tandem-repeat arrays per protein (period, copies, coverage); script 14 is the project's general detector | Used by the sorting hat and the AGA1 tools |
| Pfam family table (`resources/sorting_hat/family_table.tsv`) | Which Pfam families count as wall, hydrophobin, allergen or HsbA evidence, with the specificity tier and owner sign-off for each | Curated; every row says what was measured |

Reports with the measurements behind these are in `docs/reports/` and the model review is in `docs/design/model-review/`.

## Install

```bash
git clone https://github.com/stajichlab/adhesionPred.git
cd adhesionPred
pip install -e ".[dev]"      # Python 3.11 or newer; installs torch, scikit-learn, biopython, pandas ...
```

The external tools are **not** installed by the package, and some have academic licences. Install them yourself where you need them:
SignalP 6, PredGPI, AIUPred (a GPU is much faster), HMMER 3 with Pfam-A, TMHMM, BLAST+, and NCBI `nodes.dmp` (from the taxonomy
`taxdump`) for the sorting hat. The SLURM scripts use cluster-specific module names and partitions that you will need to change
(`docs/design/TECHNICAL-NOTES.md`).

## 1. `cellsurface_sorting_hat`: sort a proteome into surface categories

Three commands:

| Command | Purpose |
|---|---|
| `cellsurface_sorting_hat_module <tool> ...` | Convert one tool's output into a module table in a work directory. Tools: `signalp`, `pfam`, `repeat02`, `repeat14`, `allergen`, `antigen`, `cys`, `expression`, `hydrophobin_relaxed`, `cys8`, `tm` |
| `cellsurface_sorting_hat --fasta ... --workdir ... --out ...` | The engine. It does **not** run the tools; it reads `<workdir>/modules/<module>.tsv.gz` (plus optional run records and status files), evaluates the rules in `src/cellsurface_sorting_hat/categories.yaml` and writes the calls |
| `cellsurface_sorting_hat_calibrate <task> ...` | Measure a call against a truth table (`truth`), check a Pfam family's specificity (`pfam-specificity`), leave-species-out for the allergen set (`allergen-lso`), validate control sets (`controls`), check against a panel (`panel`), and convert the Phase C metrics (`phasec`) |

Typical run for one proteome:

```bash
# 1. run the tools (on a cluster, pipelines/sorting_hat/submit_modules.sh submits SignalP, Pfam, repeats, allergen BLAST, TMHMM)
PROJ_ROOT=$PWD FASTA=proteome.faa WORKDIR=work FAMILY_TABLE=resources/sorting_hat/family_table.tsv \
  PFAM_RELEASE=38.2 ALLERGEN_FASTA=iuis_allergens.faa bash pipelines/sorting_hat/submit_modules.sh

# 2. convert each tool output to a module table (one command per tool; the arguments differ, see --help)
cellsurface_sorting_hat_module signalp --fasta proteome.faa --workdir work --results signalp_out \
  --signalp-version 6.0h-gpu
cellsurface_sorting_hat_module repeat14 --fasta proteome.faa --workdir work --table repeat14.tsv \
  --script pipelines/cocci_repeats/14_repeat_detect_general.py
# ... pfam, tm, allergen, as needed

# 3. sort (TAXON_ID is the NCBI taxon of the proteome)
cellsurface_sorting_hat --fasta proteome.faa --taxon TAXON_ID --taxdump nodes.dmp --workdir work --out out
```

Outputs in `out/`: `calls.long.tsv.gz`, `calls.wide.tsv.gz`, `evidence.tsv.gz`, `proteins.tsv.gz`, `report.md`, `run.json`.

How to read the calls (full list with definitions: `docs/design/CLASSES.md`, generated from the rules):

* **Evidence calls** say what a tool found (`signal_peptide_protein`, `tandem_repeat_protein`, `wall_family_domain`,
  `hydrophobin_domain`, `iuis_allergen_similarity` ...). **Composites** (`cell_wall_adhesion_candidate`, `surface_attachment_candidate`)
  say what a rule combined. `other_*` calls are the residual categories.
* A call can be **called**, **not called** or **not assessable** (an input is missing or does not apply). Nothing is silently counted as 0.
* Each call carries a **status for one species and taxon**: `unvalidated` (no measurement), `smoke` (too little truth for a number) or
  `estimated` (enough truth). A status only counts where its status file is installed and current. The status of a Pfam family
  (`resources/sorting_hat/family_table.tsv`) is separate from the status of a call.
* `narrow_ok` in the family table is signed by the owner per family. A wall family reaches the narrow call only with a specificity tier of
  `smoke` or better and that sign-off.

Design notes: `docs/decisions/2026-10-04-orchestrator-design.md`; the plans that built it are in `docs/decisions/`.

## 2. AGA1-class tools: flocculin-like, Ser/Thr-rich, GPI wall proteins

Target class: cell-wall proteins that are Ser/Thr-rich, carry repeats and are held by a GPI anchor (AGA1, FLO1/5/9/11, ALS, HWP1,
EPA ...). The class and its labels are in `docs/reports/2026-10-24-aga1-class-scoping.md`; `pipelines/aga1_class/README.md` has the
format notes for every script.

**The two flags** (rules, no training; `broad_flag.py`, and `rule_flags` in `feature_classifier.py`):

* **Broad**: SignalP signal peptide, **and** PredGPI GPI call, **and** an AIUPred disordered run of at least 200 residues
  (the length cut is a parameter). This finds Ser/Thr-rich GPI wall mannoproteins in general
  (SED1/DAN4-like proteins and the ALS/FLO/EPA adhesins).
* **Narrow**: the broad flag **and** the project repeat call (detector 14: coverage at least 0.25 and at least 2.5 copies). Stricter;
  it misses adhesins whose repeats are not periodic.
* An optional Ser/Thr "stalk" rule is available (`stalk_features.py`).

**The classifier** (`feature_classifier.py`): logistic regression, random forest and gradient boosting on per-protein features
(composition, disorder, repeat score, signal peptide and GPI calls, tail hydrophobicity, length). It is evaluated with whole sequence
clusters held out, and `apply` scores a new feature table with a model fit on the labelled set. Thresholds do not carry across
clades, so recalibrate one for each new clade (performance: `docs/design/TECHNICAL-NOTES.md`).

**Run it on a proteome** (all proteins are keyed by UniProt accession):

```bash
# 1. stage chunks of at most 1,000 proteins (writes outside the repo; refuses an existing --out)
python3 -I pipelines/aga1_class/stage_proteomes.py --out /path/NEW_DIR Scer=Scer.faa Calb=Calb.faa

# 2. run the tools, one SLURM array task per chunk (TOOL = signalp | predgpi | aiupred; the header of the script has the
#    sbatch options, including those for AIUPred on a GPU)
sbatch --array=1-<N>%4 --export=ALL,PROJ_ROOT=...,CODE_COMMIT=...,IN=...,OUT=...,TOOL=signalp \
  pipelines/aga1_class/proteome_array.sbatch
python pipelines/cocci_repeats/14_repeat_detect_general.py NEW_DIR/chunks/*.faa --out rep14.tsv   # local, minutes

# 3. merge the chunks and convert to one table per protein
python3 -I pipelines/aga1_class/merge_proteome_chunks.py --chunks NEW_DIR/chunks.tsv --results RESULTS --out MERGED
python3 -I pipelines/aga1_class/convert_predictions.py --manifest NEW_DIR/manifest.txt \
  --signalp MERGED/signalp/prediction_results.txt --predgpi MERGED/predgpi/predgpi_raw.gff3 \
  --lengths lengths.tsv --disorder MERGED/aiupred/disorder_raw.txt --disorder-tool aiupred --out predictions.tsv

# 4. features, frozen classifier scores, per-species summary and candidate list
python pipelines/aga1_class/feature_classifier.py features --proteins proteins.tsv --predictions predictions.tsv \
  --stalk stalk.tsv --rep14 rep14.tsv --raw MERGED/aiupred/disorder_raw.txt --out features.tsv
python pipelines/aga1_class/feature_classifier.py apply --train-features \
  docs/reports/data/aga1_feature_classifier_2026-10-25/features.tsv --new-features features.tsv --model rf --out scores_rf.tsv
python3 -I pipelines/aga1_class/proteome_summary.py --features features.tsv --scores rf=scores_rf.tsv ... \
  --oof docs/reports/data/aga1_feature_classifier_2026-10-25/oof_scores.tsv ... --out-dir SUMMARY
```

(`stalk.tsv` comes from `stalk_features.py --raw ... --manifest ... --out stalk.tsv`; `lengths.tsv` and `proteins.tsv` come from the
staging step. The `...` marks arguments you will find in each script's `--help`.)

The scripts refuse to overwrite existing outputs and stop with a clear error instead of writing silent zeros. FASTA files and per-residue tool
output are kept out of the repository (conventions: `docs/design/TECHNICAL-NOTES.md`).

The flags target flocculin-like proteins; other GPI wall families, such as the CFEM proteins, are not seen by them and are covered by
Pfam families in the family table. Measured performance and its limits: `docs/design/TECHNICAL-NOTES.md` and the reports in `docs/reports/`.

### Aggregating across proteomes

`cellsurface_sorting_hat_aggregate` reads the output folders of several engine runs and writes tables, a Markdown report and static
figures. Proteomes are grouped by an NCBI lineage rank (default `class`) or by a group table you supply. Calls are counted per 1,000
assessable proteins, the status of each call is always shown, and an empty denominator is reported as NA, never as 0.

```bash
cellsurface_sorting_hat_aggregate --manifest manifest.tsv --taxdump nodes.dmp --names names.dmp --rank class --out report_dir
```

`manifest.tsv` has the columns `run_dir` and `label`. Use `--measured-only` to summarise only proteomes in which a call has a measured
status, and `--help` for the other options.

## Removed components

On 2026-11-26 the following were removed from `main` because their measured evidence showed they add nothing (plan:
`docs/decisions/2026-11-26-adhesion-round2-benchmark-cruft-and-layout-study.md`). All are recoverable at tag
`legacy-2026-11-26`.

- The `surface_glyco` package (ESM-2 embeddings plus logistic regression, `surface_glyco_train` / `_predict` / `_evaluate`). It
  scored "secreted cell-surface glycoprotein" and a composition-plus-length model matched it. The ESM-2 embedding helper that the
  step 1 Phase B jobs use moved to `truth/step1_compare/jobs/esm_embed.py`. The installable distribution is now named `adhesionpred`.
- Analyses built on it: `analysis/adhesion_properties`, `analysis/kingdom_survey`, `analysis/embedding_clustering`,
  `explorations/model_review/01–03` (their results stay in `docs/`).
- The `cys8_pattern` sorting-hat module (no call read it; it found one extra hydrophobin). The code and spacing sets moved to
  `truth/hydrophobin_truth/` so the hydrophobin validation still reproduces.

## Repository layout

| Path | Content |
|---|---|
| `src/cellsurface_sorting_hat/` | The Python package |
| `pipelines/aga1_class/` | AGA1-class scripts (staging, tool arrays, converters, flags, classifier, summaries) |
| `pipelines/cocci_repeats/` | Repeat detectors and the *Coccidioides* work they came from |
| `analysis/` (other folders) | Truth sets, calibration, scans and scoping studies, each with a README or report |
| `resources/sorting_hat/` | Family table, hydrophobin model, AGA1 thresholds, Phase C species |
| `truth/controls/`, `truth/curated/`, `data/positive`, `data/negative` | Control and truth sets, curated adhesin tables, the old classifier's training sequences (kept for the model review) |
| `pipelines/sorting_hat/` | SLURM job scripts for the module tools |
| `docs/` | `TOOL-ARCHITECTURE.md`, `CLASSES.md`, `reports/` (dated results with data folders and hashes), `model-review/`, `superpowers/` (specs and plans) |
| `tests/` | One folder per component |

## Development and technical notes

Setup, CI, conventions, cluster notes and measured performance are in [`docs/design/TECHNICAL-NOTES.md`](docs/design/TECHNICAL-NOTES.md).
`CHANGELOG.md` lists breaking changes and `AGENTS.md` records AI-assisted contributions.

## Author

Jason Stajich, jason.stajich at ucr.edu. Code was developed with support from opencode.ai, Copilot and Claude models.
