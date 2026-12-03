# Documentation index

Layout (flattened 2026-12-03; see the layout proposal in the PR that introduced it).

| Folder | What is in it |
|---|---|
| `design/` | What the tool is and how it works: `TOOL-ARCHITECTURE.md`, `CLASSES.md` (generated), `class_descriptions.yaml`, `TECHNICAL-NOTES.md`, `step1-plain-language-summary.md`, `paper/` (the validation ledger), `model-review/` |
| `decisions/` | Dated plans, specs, reviews and the `PLAN-2026-09-30` decision list, one flat list. A review sits next to the plan it reviews (`-review-N`) |
| `reports/` | Dated findings. `reports/data/` holds the tables the reports cite (to be moved out of git: see the layout proposal) |
| `handoffs/` | Session handoffs, newest last by date in the name; `HANDOFF-HPCC.md` is the cluster notes |
| `agent-tasks/` | Self-contained task files for agents building control sets |
| `curation-leads/` | Literature leads for curation |
| `archive/` | Superseded: the draft roadmap, the old TODO, and the pre-2026 `stage/` homolog-harvesting scripts |

Generated file: `design/CLASSES.md` comes from `analysis/class_table/make_classes_md.py` (reads `design/class_descriptions.yaml`).

Not yet changed: three files still name old paths in comments because their checksums are pinned (`src/cellsurface_sorting_hat/categories.yaml`, `config/site.yaml`, `analysis/hydrophobin_truth/cys8_spacing.yaml`); fix them with the next golden-file regeneration.
