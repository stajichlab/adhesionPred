# truth/

Curated truth and control sets, and the scripts that build them. The tool's calibration and status files come from these.

| Folder | What |
|---|---|
| `curated/`, `controls/`, `benchmark/` | The data: curated adhesins, antigens, biofilm and surface sets; positive and negative control sets; the frozen adhesion benchmark |
| `hydrophobin_truth/`, `wall_fusion_truth/`, `calibration_truth/`, `step1_compare/`, `lectin_class_spec/`, `curation/` | Builders, freezes and checks for each truth set |

Some freeze files and metadata name old paths (`analysis/...`, `data/...`) because their checksums are pinned by tests; leave them until a golden regeneration.
