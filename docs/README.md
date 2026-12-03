# Documentation index

Layout (flattened 2026-12-03; see the layout proposal in the PR that introduced it).

| Folder | What is in it |
|---|---|
| `design/` | What the tool is and how it works: `TOOL-ARCHITECTURE.md`, `CLASSES.md` (generated), `class_descriptions.yaml`, `TECHNICAL-NOTES.md`, `step1-plain-language-summary.md`, `paper/` (the validation ledger), `model-review/` |
| `decisions/` | Dated plans, specs, reviews and the `PLAN-2026-09-30` decision list, one flat list. A review sits next to the plan it reviews (`-review-N`) |
| `reports/` | Dated findings. the tables the reports cite are in `../report_data/` (top level) |
| `handoffs/` | Session handoffs, newest last by date in the name; `HANDOFF-HPCC.md` is the cluster notes |
| `agent-tasks/` | Self-contained task files for agents building control sets |
| `curation-leads/` | Literature leads for curation |
| `archive/` | Superseded: the draft roadmap, the old TODO, and the pre-2026 `stage/` homolog-harvesting scripts |

Generated file: `design/CLASSES.md` comes from `pipelines/class_table/make_classes_md.py` (reads `design/class_descriptions.yaml`).

## Top-level folders (2026-12-03)
`src/` the tool; `resources/` what it reads; `truth/` truth sets and builders; `pipelines/` module-input code and HPCC jobs; `explorations/` investigations; `report_data/` (generated tables that reports and tests cite, kept in git: tests read them), `tests/` (kept flat, one folder per component); `docs/` this folder. The Rhodotorula work (mucilage candidates and the R. dairenensis comparison) moved to its own repository, `rhodotorula-mucilage` (local at `~/projects/rhodotorula-mucilage`; the owner pushes it to GitHub). Its history stays in this repository before the removal commit, and the unmerged part is on the branch `recovered-focal-set`.

Not yet changed: files whose checksums are pinned keep old path strings (the freeze JSON files, `categories.yaml`, `config/site.yaml`, `cys8_spacing.yaml`, `hydrophobin_relaxed.provenance.json`, `eurotiomycetes_seeds.tsv`, six READMEs under `truth/`); fix them with the next golden-file regeneration.
