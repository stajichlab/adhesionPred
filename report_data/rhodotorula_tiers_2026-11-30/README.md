First-pass Tier A / Tier B subtraction on the OrthoFinder orthogroups (job 32573505, 69 proteomes: 20 focal, 49 outgroup).

Made by `analysis/rhodotorula_mucilage/subtract_tiers.py` with `--min-muc 3 --min-focal 3`.

- Orthogroups: 13,640. The completeness check passed: for each of the 69 proteomes, assigned plus unassigned genes equal the protein count (524,210 + 19,484 = 543,694).
- Tier A (R. mucilaginosa members, no other Rhodotorula member, present in at least 3 of the 5 R. mucilaginosa proteomes): 154 orthogroups (230 at 1 proteome, 94 at 4).
- Tier B (members from at least 3 focal species, no outgroup member): 131 orthogroups.
- A and B do not overlap at these settings, by construction (Tier A needs a single focal species).
- Unassigned single genes: 153 in R. mucilaginosa, 1,498 in the other Rhodotorula (listed in `unassigned_focal.tsv`; single genes missing everywhere are the most likely to be annotation differences).

These are candidates from proteomes alone. Rodeo (funannotate) and BFD proteomes come from different annotation pipelines, so the assembly-level search must agree before any is called an orphan. The OrthoFinder run ended with a traceback at its last statistics step; orthogroups, HOGs, orthologues, duplications and the species tree were written and the completeness check above passed.
