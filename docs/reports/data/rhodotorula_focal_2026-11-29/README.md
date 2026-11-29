Proposed focal Rhodotorula proteomes for the OrthoFinder run (not signed).

Made by `analysis/rhodotorula_mucilage/focal_set.py` on the HPCC from Rodeo (genomes.csv current labels, fungi_odb12 BUSCO, input/pep), the BUSCO summaries of four haplotype proteomes (`busco_hap/`, job 32561614 via `busco_hap.sbatch`) and `Rmuc_PopAssigned.csv`. 22 rows: 16 species or lineage representatives, the R. mucilaginosa reference NRRL Y-2510, and one per population cluster not covered by it.

Two rows are flagged or doubtful: DBVPG_7947 (sp.4: 11,968 proteins, BUSCO duplicated 21.7%) and DBVPG_3855 (cluster 5: 14,709 proteins, 93.9% duplicated). Its haplotype proteome has BUSCO complete 81.6%, below the 90% gate. Cluster 6 now uses the clean haplotype proteome TFCN_17-0-2E334-4_hap1 (96.0% complete, 0.3% duplicated). Cluster 5 also contains the aff. mucilaginosa and frigidialcoholis representatives.
