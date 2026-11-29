Focal Rhodotorula proteomes for the OrthoFinder run: **20 proteomes, signed by the owner 2026-11-29** (`focal_signed.tsv`).

Made by `analysis/rhodotorula_mucilage/focal_set.py --drop-flagged` on the HPCC from Rodeo (genomes.csv current labels, fungi_odb12 BUSCO, input/pep), the BUSCO summaries of four haplotype proteomes (`busco_hap/`, job 32561614 via `busco_hap.sbatch`) and `Rmuc_PopAssigned.csv`.

Contents: 15 species or lineage representatives, the R. mucilaginosa reference NRRL Y-2510, and one proteome for each of population clusters 1, 2, 4 and 6.

Left out by `--drop-flagged`: R. sp.4 (DBVPG_7947, 21.7% BUSCO duplicated) and population cluster 5, whose R. mucilaginosa proteomes are all inflated diploids or hybrids (14k+ proteins, 86-94% duplicated; the one haplotype proteome, DBVPG_3855_hap1, is 81.6% complete, below the gate). Cluster 5 also contains the aff. mucilaginosa and frigidialcoholis representatives, which are in the set.
