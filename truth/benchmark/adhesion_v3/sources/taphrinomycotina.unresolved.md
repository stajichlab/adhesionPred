# Taphrinomycotina - unresolved and rejected candidates

Date: 2026-12-03 (curation pass `taphrinomycotina`). PMIDs were confirmed through the Europe PMC REST search
(EXT_ID, SRC:MED); accessions through rest.uniprot.org (entry, taxon, length, signal peptide and GPI features). Full text was
read only where Europe PMC holds it open (Kwon 2012, Koever 2026, de Medina-Redondo 2010 abstract only, others abstract only);
abstract-only rows are marked in the TSV notes.

## Result in brief

13 rows: 1 adhesin (Gas2), 12 hard negatives (11 S. pombe, 1 Pneumocystis murina) in 8 families (GH72, GH81 x2, GH71, GH13,
histidine acid phosphatase, metallophosphoesterase 5'-nucleotidase, GH32 invertase, S10 serine carboxypeptidase).
**No row has an adhesion or flocculation assay on the hard-negative protein itself**: for every one, the evidence is that the enzyme
does something else (function_shown). The task asked for "adhesion assayed and unchanged" where possible; I found none. The
closest is the Eng1/Agn1 and Aah1/Aah3 clumping phenotype, which is failed cell separation or a wall defect, not an adhesion assay,
and is stated that way in the notes. Counting by independent unit (Gas1+Gas5, Aah1+Aah3, Efn1+Efn2 are one paper each) there are
8 negative experimental units.

## A. Already present (not re-added)

- S. pombe positives already in `adhesins.tsv`: Gsf2/Pfl1 (Q9P6S0), Map4 (O74346), Pfl2-Pfl9 (Q8TFG9, Q874R4, Q7Z9I1, Q9URU4, P0CU05, Q9P5N1, Q92344, Q9P7Q2),
  PJ4664.02 (Q96WV6).
- Pneumocystis jirovecii Msg (O74670) is in `adhesins.tsv` as E2 (literature, no direct assay); not touched.
- Gas2, Gas1, Gas4, Gas5, Eng1, Agn1, Aah1, Aah3, Pho1, Efn1, Efn2, Inv1, Sxa2, Psu1 and Mam3 appear only in `curated/surface/surface.tsv` (class N3);
  they are not in any adhesion source file or in `adhesins.tsv`, so entering them is not a duplicate.

## B. Judgement calls the owner should settle

### B1. Overexpression-only flocculation of wall-remodelling enzymes (not entered)
Kwon et al. 2012 (PMID 23236291, PLoS Genet, full text read): single nmt1 overexpression of **agn2, psu1, SPAC4H3.03c and gas2**
triggered flocculation, and for agn2, psu1, SPAC4H3.03c and gas2 raised cell-to-surface adhesion in wild type. The authors' own
interpretation is that remodelling the wall exposes the Gsf2 flocculin (flocculation of adn2/adn3 overexpression was abolished in
gsf2 deletion; Gsf2 dependence was not tested for the four enzymes themselves). This is the "overexpression in a non-adherent host"
rule, but the mechanism is plausibly indirect, so:
- **Gas2 (Q9USU5)** is entered as an adhesin because a second paper (Kang 2024, PMID 38180730) adds deletion and secreted-form
  expression with galactose-inhibited flocculation and cell-surface localisation as the determinant. Weakest of the entered positives; the
  alternative reading is hard_negative with indirect (see TSV note).
- **Psu1 (Q9UR09)**: signal peptide, probable secreted beta-glucosidase/SUN family, no enzymatic function shown in any paper I found
  (Omi 1999, PMID 10462482: essential gene, deletion gives wall-glucan resistance, abstract-level). Not a hard negative (no function_shown) and
  not a clean positive (overexpression only). Not entered.
- **Agn2 (O94510)**: function shown (ascus-wall alpha-1,3-glucanase, PMID 15194814: agn2 deletion blocks ascus wall endolysis), but UniProt has no
  signal peptide and annotates it ascus epiplasm; overexpression flocculation (Kwon). Both labels are contestable. Not entered.
- **SPAC4H3.03c (Q10211)**: uncharacterised, no signal peptide annotated in UniProt, putative alpha-glucanase. Not entered.

### B2. Hard-negative candidates without a demonstrated function (rejected for lacking function_shown)
- **Gas4 (Q9Y7Y7)**: GPI-anchored GH72, but PMID 21124977 characterises only Gas1, Gas2 and Gas5; no activity shown for Gas4.
- **Adg1 (Q9P7E7), Adg2 (O13854), Adg3 (O74851)**, Cfh4: PMID 15689498 shows Ace2-dependent expression, septum-ring localisation (Cfh4, Eng1, Agn1) and a cell separation
  delay on deletion, but no biochemical function of Adg1-3 is shown (Adg3 is only annotated "probable secreted beta-glucosidase"). Cfh4 (O59732, gene chr1) is annotated cytoplasmic and a chitin-synthase regulator.
- **Eng2 (Q09850)**: endo-beta-1,3-glucanase with catalytic point mutant and purified-enzyme rescue (PMID 19542306), real function_shown, but UniProt annotates ascus epiplasm/cytoplasm and
  no signal peptide, so the surface/secreted filter is not met. Add if the owner accepts a paper-based secretion argument (the paper says it is secreted into the ascus).
- **Shu1 (Q92340)**: GPI-anchored heme-acquisition protein (PMID 25733668, function shown) and reported to cause flocculation when overexpressed (cited in Koever 2026, PMID 41790804; I did not locate or verify the primary overexpression paper). A function-shown protein with an adhesion-type overexpression phenotype is the same contested pattern as Gas2; left out until the primary source is verified.
- **Pho4 acid phosphatase** (PMID 2249257): different gene from pho1; not entered.

### B3. Mam3 (Q9HDY9) positive not entered
UniProt annotates M-cell agglutination protein ("involved in agglutination during conjugation", evidence PMID 17032641, an expression-profiling paper)
and a phylogenetics reference (PMID 17870620). I found no paper with a direct agglutination assay (deletion or heterologous expression) on Mam3. The task brief
counted Mam3 among existing positives, but it is not in `adhesins.tsv` or any source file here. Not entered; if an agglutination assay exists
(possibly in the Valdivieso lab Map4 work), it would be a positive.

## C. Searched and found nothing

- **Pneumocystis Msg (direct assay)**: no direct, quantitative adhesion assay on a defined recombinant Msg (deletion is impossible; no heterologous
  expression system) was found in Europe PMC; the literature is host-ligand binding to whole organisms or purified native gpA, reviewed in
  PMID 34975910 and 29470553, with no sequence-pinned protein. The curated E2 row stays unscored.
- **Taphrina**: searched (adhesion, attachment, cell wall, hydrophobin); only taxonomy, genome-mining and infection papers. No protein-level adhesion or wall-enzyme work.
- **Schizosaccharomyces japonicus**: only Gms1 galactosylation (PMID 36058798, intracellular Golgi UDP-Gal transporter; not a surface protein) and S. japonicus isolate/wine studies. No secreted or GPI protein with a shown function was found. The S. pombe flocculin Gsf2 has no S. japonicus ortholog (PMID 41790804, text).
- **Koever 2026 deletion screen (PMID 41790804)**: 3,721 deletions screened for surface adhesion in minimal medium; the 31 hits are
  regulators, ribosomal and growth genes, none a secreted or GPI protein. Per-gene values for non-hits (for example eng1, agn1, inv1, pho1 deletions) are in supplementary data I did
  not open. Because the screen detects gain of adhesion in a medium where wild type is non-adherent, "not a hit" is a weak negative and I did not use it in any assay_summary. If the supplement is pulled, it could convert several
  negatives above into "adhesion measured and unchanged".
- **Gms1/Gsf1 (PMID 9973368)**: Gms1 is the Golgi UDP-galactose transporter and Gsf1 a regulator; neither is a surface protein.

## D. Uncertain rows in the TSV (most uncertain first)

1. **M7P6G5 Pneumocystis murina Eng**: accession matched by organism, length and annotation, not by a paper-quoted accession; UniProt lacks a signal peptide; the surface/secreted status rests on the abstract.
2. **Q9USU5 Gas2 (adhesin)**: abstract-only for the key paper; enzyme with an adhesion phenotype that may be indirect.
3. **O74922 / Q9Y7S9 Aah1 and Aah3**: function inferred from a redundant double mutant (NMR of cell walls), not from enzyme kinetics, and the double mutant clumps.

## clade_map additions

| taxon_id | proposed clade_class | organism | note |
|---|---|---|---|
| 1069680 | Pneumocystidomycetes | Pneumocystis murina B123 | also needs a row in `clade_groups.tsv`: Pneumocystidomycetes -> Taphrinomycotina |
| 42068 | Pneumocystidomycetes | Pneumocystis jirovecii | not used by a row here; O74670 (Msg) already uses it |
| 1408657 | Pneumocystidomycetes | Pneumocystis jirovecii RU7 | proposed for completeness; no row here uses it |

S. pombe (284812, Schizosaccharomycetes) is already mapped. Without the Pneumocystis addition, M7P6G5 is excluded by the builder, leaving 11 negatives for Taphrinomycotina (all S. pombe, which is still enough for the "at least 5 hard-negative clusters" rule only if the paralogue pairs (Gas1/Gas5, Aah1/Aah3, Efn1/Efn2) cluster apart; at 30% identity expect about 8 clusters).
