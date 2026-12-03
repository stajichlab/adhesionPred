# Step 0: outgroup set for the Tier B comparison (2026-11-28)

Produced by `analysis/rhodotorula_mucilage/outgroup_set.py` at commit `f5b5ddc` (run on the HPCC, login node, reads only;
BFD table `.../BFD/Fungi_BFD/samples.csv`, BUSCO fungi_odb12 protein summaries).

- BFD has 529 Pucciniomycotina rows; 478 have a BUSCO summary. Over the 258 that are not MAGs and not *Rhodotorula*, BUSCO complete has
  p5 61.9, p10 75.0, p25 82.0, median 91.4, p75 95.5.
- Declared gate 85 (above the first quartile): **54 genomes**. Sensitivity gate 80: **57 genomes** (adds *Atractiella*, *Classicula*, *Reniforma*, deep lineages).
- Excluded before the species pick: 224 *Rhodotorula*, 4 MAGs, 43 with no BUSCO summary (not examined; they may be recoverable), 91 (gate 85) or 35 (gate 80) below the gate.
- Rules: one genome per species (highest BUSCO complete, ties to fewer duplicates), at most 4 per genus, at most 3 Pucciniales.
- The gate and caps are mine, set from the distribution; the owner has not signed them.

Files: `outgroups_gate85.tsv`, `outgroups_gate80.tsv`, and the two logs.
