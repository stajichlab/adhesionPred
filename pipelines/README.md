# pipelines/

Code that makes the tool's module inputs and the job scripts that run it on the HPCC.

| Folder | What |
|---|---|
| `sorting_hat/` | sbatch and shell scripts: SignalP, TMHMM, Pfam, repeats, allergen BLAST, proteome fetch |
| `sorting_hat_run/` | converters from finished scans to module tables |
| `cocci_repeats/`, `aga1_class/`, `cys_candidates/`, `cocci_antigens/`, `cocci_spherule/` | detectors and lookup tables that the modules read |
| `class_table/` | generates `docs/design/CLASSES.md` |
| `_common/` | site paths shared by the scripts |
