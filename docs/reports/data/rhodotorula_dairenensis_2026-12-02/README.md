# R. dairenensis strain comparison (2026-12-02)

Question: do any genes or regions separate the wrinkle-morphology *R. dairenensis* strains from the smooth ones? Strains (owner, 2026-12-02): wrinkle = DBVPG 3769, 3771 (owner's list) and, from the plate image, 3773 and 3853 (grouping **B**: all four; grouping **A**: 3769 and 3771 only). Smooth: DBVPG 3768, 3770, 3772 (assumed); NRRL Y-2504 and TFCN 7W-292-3 have no record. *R. mucilaginosa* DBVPG 3381 is also wrinkled in the image. The owner will supply the full phenotype set later; the scripts take strain lists as arguments.

Code: `analysis/rhodotorula_mucilage/dairenensis/` (tests in `tests/rhodotorula_mucilage/test_dairenensis_*.py`). HPCC outputs: `/bigdata/stajichlab/jstajich/projects/adhesionPred/_workdir/dairenensis/` (jobs 32632927 OrthoFinder, 32632928 and 32632931 variants, 32632929 tree, 32633075 block presence).

## Results
1. **The DBVPG strains are near-clonal** (Mash, `mash_upgma.nwk`): distances 0.0001-0.0018 among the seven DBVPG assemblies; NRRL Y-2504 and TFCN 7W-292-3 are 0.5-0.8% away and *R. mucilaginosa* 3381 is 17% away. The wrinkle strains do not form one clade: 3769 and 3853 pair with 3772 (smooth); 3771 and 3773 pair; 3768 and 3770 pair (smooth).
2. **Point variants are rare.** Against DBVPG 3768, each DBVPG strain has 155-300 SNPs and 310-360 indels, 13-21 genes with a non-synonymous or frameshift change (141 calls in all, `dbvpg_nonsynonymous_variants_vs_3768.tsv`). No gene carries a high-impact variant in all four wrinkle strains and none of the smooth ones; six genes are hit in two wrinkle strains and not in 3770 or 3772 (`variants_groupB_gene_summary.tsv` lists the strict criterion, which finds none). Assembly-to-assembly calls have no read support.
3. **Two large accessory blocks are present or absent as units** (`og_*` tables, `block_presence_*`). DBVPG 3773 genes that do not align to 3768 sit on two scaffolds. Genome-level protein searches (miniprot; control genes found in 58-60 of 60 in every genome) agree with the gene models:
   - scaffold_53 (115 kb, 46 genes): present in 3769, 3771, 3773, 3853 (all four wrinkle strains) and in Y-2504, TFCN and the other species; absent from 3768, 3770, 3772. This separates group B exactly, but Y-2504 and TFCN also carry it and their phenotype is unrecorded.
   - scaffold_27 (277 kb, 93 genes): present in 3771 and 3773 only among the DBVPG strains (and in Y-2504, TFCN, other species); absent from 3769, 3853 and the three smooth strains.
   These are ancestral blocks missing in some strains, not novel sequence. Whether they are real losses or assembly gaps is **not yet known**: no reads are available on the HPCC for these strains (`Rhodotorula_Rodeo/data/raw` is empty).
4. Genes in the blocks that matter for the wall (`candidate_genes_3773.tsv`): scaffold_53 has a myosin-motor chitin synthase (DBVPG3773_006005, OG0000196; wrinkle strains and Y-2504 carry 2 copies, the smooth DBVPG strains 1), dolichol kinase DOLK (N-glycan precursor), a glutathione-S-transferase, calreticulin, a p450; scaffold_27 has three of four PF21671 (CPL1-like, secreted) copies of OG0000151, a class III/IV chitin synthase (CHS4 type), a GH5 mannosidase and an O-fucosyltransferase.

## Candidate genes for manipulation (first pass; not tested)
Ranked by how directly the evidence points at wrinkle, and by how easy the edit is. Single-copy genes are easiest to knock out; the Ku70 (NHEJ) strain work in `Rhodotorula/Ku` and the CRISPR folder are the lab's manipulation platform.

| rank | gene (3773) | what | why | ease |
|---|---|---|---|---|
| 1 | DBVPG3773_006005 (OG0000196, scaffold_53) | myosin-motor chitin synthase, second copy | duplicate present in all four wrinkle strains, one copy in smooth DBVPG strains; cell-wall chitin | paralog pair: delete the extra copy only; test in a wrinkle strain |
| 2 | scaffold_53 as a block (46 genes) | accessory block | perfectly matches group B | large deletion; first confirm it is real |
| 3 | OG0000151 (PF21671 CPL1-like; 3 of its 4 copies on scaffold_27) | the known Rhodotorula adhesin-domain family | present in 3771, 3773 only | four copies: needs a multi-copy deletion |
| 4 | DBVPG3773_004334 (OG0000611, CHS4-type) | chitin synthase, other copy on scaffold_43 | scaffold_27 copy absent in smooth strains | paralog pair |
| 5 | FKS1 (DBVPG3773_005474, single copy) | beta-1,3-glucan synthase | wall core | essential; use a conditional or promoter-swap allele, not a knockout |
| 6 | OG0000016 class I chitin synthases (5 copies) | chitin | redundant, all strains | poor first target |

Not found in this comparison: hydrophobins and carotenoid enzymes by Pfam name (regex returned none; the Pfam names may differ); a FLO11-like GPI/Ser-Thr protein with strain-specific presence (six GPI/Ser-Thr/long proteins in 3773, all present in every strain).

## Gene trees of the duplicated chitin synthases (gene_trees/)
MAFFT alignments and IQ-TREE trees (-m MFP, 1000 ultrafast bootstraps) of OG0000196 (myosin-motor CHS), OG0000611 (CHS4-type), OG0000016 (class I CHS) and OG0004192 (FKS1), built from the 13 proteomes (HPCC job 32635065, trees.sbatch).
- FKS1 is single copy in all 13 genomes: no duplication.
- OG0000196: the scaffold_53 copies (DBVPG3773_006005, 3769_005660, 3853_005260, 3771_005674) are identical proteins, group with the Y-2504/TFCN copies, and their nearest outside relatives are the *R. mucilaginosa* copies DBVPG3381_002166 and DBVPG5225_000684 (support 100, ~0.045 substitutions/site). *R. mucilaginosa* also has three copies, so the duplication predates the species split. OG0000611 shows the same pattern.
- Reading: an old paralog lost in the smooth DBVPG strains, not a gain by hybridization. No *dairenensis* copy nests inside another species' copies. Not excluded: a hybrid origin, which needs the 69-proteome set and an outgroup.
- Caveats: near-clonal strains give zero-length branches, arbitrary rooting, several nodes with support below 90; the pairid.tsv identity averages are skewed by diobovata sequences and gaps. A codon-level dS for the paralog pairs would be cleaner.

## Caveats
- With four wrinkle strains and three to five comparators in a near-clonal set, any association is a lead, not a result; scaffold_53's match to group B could be chance with only seven informative strains.
- Y-2504 and TFCN carry both blocks and are unphenotyped: if they are smooth, presence of the blocks cannot be sufficient for wrinkle.
- Block absence needs a read-depth check before any strain is engineered.
