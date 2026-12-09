# Basidiomycota re-check (basidio_recheck) - rejected, unverified and corrected items

Date: 2026-12-03. Companion to `basidio_recheck.tsv` (6 rows). Every PMID below was checked in Europe PMC
(title, authors, abstract; full text read where open access). Accessions were checked at rest.uniprot.org or NCBI
eutils. Nothing is from memory. This file is the main deliverable: the basidiomycete literature is still thin, and
the main result is that the first pass wrongly treated three real positives as already present.

## A. Corrections to the first pass (basidiomycota.unresolved.md)

1. **Cfl1, Cda3 and Lep1 were called "already present" but are not in anything the builder reads.** The first
   pass pointed at `existing.tsv` and `counts.md`. `build_benchmark.py` reads only `truth/curated/adhesins/adhesins.tsv`
   and `sources/*.tsv`. Checked by grep:
   - Cfl1 (J9VHS9): adhesins.tsv row 2 is `CFL1` with an empty accession (the file says "UniProt accession unresolved"), so it
     cannot be scored; adhesion_v1/proteins.tsv has no CFL1 row. Added here.
   - Cda3/MP84 (P82476): only in `truth/controls/repeat-adhesins-other-species/curation_table.other_species.tsv`, which the
     builder does not read. The CDA1 row in basidiomycota.tsv says Cda3 "is already in the positive set"; that is not true of
     v1 or of v2 until this file is merged. Added here.
   - Lep1 (A0A0D1C5X6): same, only in the controls table. Added here.
   Only Rep1 (Q99109, via adhesins.tsv) plus SC3 and SC15 were scored positives for Basidiomycota before this file.
   If this file is merged, the empty-accession CFL1 row in adhesins.tsv should be dropped or given J9VHS9 so that the
   merge does not carry the same protein twice.
2. **Gyawali 2017 (PMID 28039134) does contain an adhesion assay.** The first pass wrote "No adhesion assay for any of
   them". The full text (PMC5311391) shows adherence of washed cells to glass slides under copper-regulated expression
   (Fig. S1C): Cfl1 and Cfl105 strong, Dha1 and Cpl1 slightly increased, Dha2 not mentioned. That is why Cfl105 is a row
   now. The same paper gives the locus of each homologue (CFL105 = CNAG_03454, CPL1 = CNAG_02797, DHA1 = CNAG_07422,
   DHA2 = CNAG_06082), which removes the "one notch less certain" status of the DHA2 and CFL105 accessions.
3. **Cda2 (J9VND2) hard negative: one new data point.** PMID 36670130 (Lee 2023, full text read) measured attachment of
   purified MP98/Cda2 and MP84/Cda3 to A549 and J774 cells by ELISA: MP84 "considerably" more than MP98 on A549. MP98 was
   not shown to bind none, so the Cda2 label stays (enzyme function shown) but it is not a measured-and-unchanged negative.

## B. Rows in basidio_recheck.tsv that need the owner's eye (most uncertain first)

- **Q02316 (Lentinula edodes MFBA, positive_moonlighting).** The adhesion assays are real (RGD-dependent adhesion of
  mammalian cells, aggregation of S. commune hyphae and of S. cerevisiae by a 425-aa fragment, RGE control), but they use a
  recombinant fragment of a 2140-aa protein that has no signal peptide and an N-terminal PHD/SET (chromatin) architecture.
  Surface display of the native protein is not demonstrated. It sits in the tier that both contrasts ignore. Delete the row
  if the owner prefers to require evidence on the native protein. UniProt 2140 aa versus 2157 aa in the 1995 abstract is
  unexplained (likely a revised cDNA reading).
- **J9VQE5 (Cpl1, hard_negative).** Function (Tlr4-dependent M2 polarization) is a signalling function, not enzymatic or
  structural, so it stretches the `function_shown` rule; full text of PMID 35896747 was not open and the label rests on the
  abstract plus the Swiss-Prot curation. Adhesion phenotypes exist in two directions (slight increase on overexpression;
  increase on deletion in JEC21). Marked "indirect" so sensitivity analyses can drop it.
- **J9VVN7 (Cfl105, adhesin).** One qualitative assay (micrographs of washed glass), same-species overexpression, no deletion
  phenotype.
- Lep1 (A0A0D1C5X6): full text paywalled; assay detail from the abstract; accession match is Swiss-Prot's own citation of
  PMID 33843063. Cfl1: evidence is gain-of-function plus a signal-peptide-deletion control and is qualitative in the 2012
  paper.

## C. Candidates rejected or not verified in this pass

### C1. Mfsap1, the Malassezia furfur secreted aspartyl protease (hard negative, accession not verifiable)
- PMID 36442106 (Goh et al. 2022, PNAS; full text read, PMC9894114). A knockout of MFSAP1 in M. furfur CBS14141 lost
  extracellular protease activity (19 fluorogenic substrates, baseline in the mutant), and gave stronger adherence of sessile
  cells to polystyrene and a loss of planktonic cells; purified recombinant Mfsap1 rescued the planktonic state. Secreted
  enzyme with function shown and an adhesion phenotype of the indirect kind: fits the hard-negative rule.
- Why not a row: the paper names the gene by its own annotation, FUN_000223, which does not exist in UniProt. A sequence
  search of the M. furfur proteome UP000818624 (Pfam PF00026 entries) against M. globosa SAP1 (A8PZM4, 395 aa) gives
  A0ABY8EIH7 (GLX27_000216, 394 aa, signal peptide 1-20, UniProt "Cathepsin D") as the best hit, and the adjacent
  A0ABY8EL26 (GLX27_000215, 529 aa) as the second. The adjacent FUN_000222/FUN_000223 pair (MFSAP2/MFSAP1) fits the
  adjacent GLX27_000215/000216 pair, but this is an inference by length, similarity and synteny, which is the same kind of
  accession inference that led the owner to remove Mpr1. **Proposed accession if the owner accepts inference: A0ABY8EIH7**,
  taxon 55194 (M. furfur; not in clade_map; proposed class Malasseziomycetes), 394 aa, PMID 36442106.

### C2. Fungal proteins with adhesion changes but no identified protein
- **Rhodotorula glutinis attachment to Botrytis** (PMID 27199931, Li 2016): surface protein components at the cell poles
  mediate attachment (tunicamycin abolishes it) and an EMS mutant CE4 does not attach, but no protein or gene is identified.
  No accession.
- **Malassezia furfur PKS deletion** (PMID 43130988, 2026): pksDelta cells have lower surface hydrophobicity and adhesion, but
  the protein is a cytosolic polyketide synthase with no signal peptide or GPI anchor, and the effect runs through fatty-acid
  and envelope changes. Not a surface protein; no row.
- **Cryptococcus Dha1 (J9VSS0)**: dha1 deletion does not change macrophage adherence (PMID 28039134, Fig. 7A), but Dha1 has no
  demonstrated function, so it cannot be a function_shown hard negative. Dha2 (J9VY16): no adhesion data. Neither is a row.
- **Cryptococcus Cfl1 homologue expression in a non-Cryptococcus host** (PMID 36547626): used as supporting evidence for
  Cfl1 only. Its CFL1 source (NCBI Gene ID 2353120) does not resolve to CNAG_00795 (gene 23884572), so it is not by itself
  proof that the H99 protein was expressed.

### C3. Papers that look relevant and are not
- PMID 40208055 (2025): CD146 is the host receptor; no fungal protein identified.
- PMID 36409123 (2022), 40716549 (2025): O-mannosylation and O-glycan studies of Cda1 and MP88, immunogenicity and secretion
  endpoints, not adhesion.
- PMID 41313167 (2026), 40777840 (2025): Cig1 immunogenicity and heme binding (Cig1 is already a hard negative).
- PMID 39997458 (2025): U. maydis Llp1 lectin-like protein, deletion not essential for virulence, sugar target unknown, no
  adhesion assay.
- PMID 42646121 (2026): Ganoderma boninense hyd-2 knockout cut infection by 72-91 percent, a virulence not an attachment
  measure, edited alleles incomplete, no accession in the paper.
- PMID 42937604 (2026, Sun and Wosten): already behind the SC3 and SC15 rows.
- PMID 27936063 (2016), 22293303 (2012), 11525407 (2001), 33853243 (2001): hydrophobin expression profiles in Tricholoma,
  Laccaria and Pisolithus; localisation or expression only.
- PMID 38716194 (2024): fungal lectins change bacterial (Campylobacter) adhesion; the fungus does not adhere, so not a
  fungal adhesin.
- PMID 43081658 (2026), 42667112 (2026), 39946532 (2025): no adhesion assay on a defined protein.

### C4. Unchanged rejections from the first pass (re-checked, no newer paper changes the verdict)
Rsp3 (PMID 29703884), Rsp1/Hum3 pathogenicity (17917743), Blp1/Gat204 (21402362), 14-3-3 (30060601 review), SRAP32
(10517026), Trichosporon asahii CSM and flocculin papers (37258132, 41627572), Puccinia graminis RGD spore effectors
(21873196). Searches for 2024-2026 papers on each returned nothing that adds an adhesion assay on a defined protein with an
accession. Two items from the first pass that were already hard negatives or positives in v2 (Plb1, Cps1) were not touched;
Mpr1 stays out per owner_excluded.md.

## D. Pucciniomycotina: what exists (stated explicitly)

- **Functional adhesion work**: Uromyces viciae-fabae spore-surface cutinase and two non-specific esterases, reconstitution
  of adhesion on autoclaved spores (PMID 12297669, 1992). Puccinia graminis RGD-binding spore proteins (PMID 21873196, 2011)
  were tested as avirulence effectors, not in adhesion assays. Nothing newer found for Puccinia, Uromyces, Melampsora,
  Phakopsora or Austropuccinia: Europe PMC queries combining rust genera with adhesion, adhesion pad, cutinase and appressorium
  returned only these two papers and unrelated reports.
- **Sequences now available**: UniProt holds many rust cutinases (Puccinia striiformis, P. triticina, P. graminis, P.
  coronata, Melampsora larici-populina, Cronartium quercuum, Austropuccinia psidii) and an NCBI genome assembly exists for
  Uromyces viciae-fabae (GCA_000785685.1, Hohenheim, scaffold level, 2014). **Not available**: no deposited protein for the
  1992 U. viciae-fabae cutinase or either esterase (UniProt has 0 entries for the species name; NCBI protein has 153 Uromyces
  entries and none matching cutinase or esterase), and no study has tested any rust cutinase for adhesion. Picking an
  orthologue from the genome would be a prediction, not curation. No row.
- **Rhodotorula, Sporobolomyces, Sporidiobolus, Cystobasidium**: no adhesion gene work. The only defined phenotype is R.
  glutinis attachment to Botrytis with no identified protein (C2). Pucciniomycotina contributes zero rows.

## E. Other clades searched (Europe PMC, several phrasings each)
- Ustilaginomycotina: nothing new beyond Rep1, Lep1 (now a row), Hum2, Hum3, Rsp1. Malassezia: only Mfsap1 and the PKS paper
  above. Sporisorium, Tilletia, Moesziomyces, Ustilaginoidea: biosurfactant and effector papers, no adhesion assay on a
  protein.
- Agaricomycotina: Schizophyllum (SC3, SC15 in v2), Lentinula MFBA (row), Coprinopsis, Pleurotus, Agaricus, Flammulina and
  Ganoderma gave no further attachment assay on a defined protein. Rhizoctonia, Heterobasidion, Armillaria, Moniliophthora:
  nothing. Ectomycorrhizal fungi (Laccaria, Pisolithus, Tricholoma, Suillus): expression and localisation only.
- Tremellomycetes: Cryptococcus rows above; Trichosporon and Kwoniella: no protein-level assay or accession.
- Bottom line: Basidiomycota now has 5 scored-tier positives that this file adds or keeps (Cfl1, Cfl105, Cda3, Lep1 here; plus
  Rep1, SC3, SC15 already present), Tremellomycetes goes from 0 positives to 3, and the clade is still short of the 5
  positives per fold that MIN_FOLD_POSITIVES asks for by itself unless it is scored inside a group.

## clade_map additions
The following taxa are used by rows in this file and are not in `truth/benchmark/clade_map.tsv`; as written, the builder
would exclude the rows. Proposed mapping (class name used in the TSV):

| taxon_id | proposed clade_class | organism |
|---|---|---|
| 235443 | Tremellomycetes | Cryptococcus neoformans var. grubii H99 |
| 5353 | Agaricomycetes | Lentinula edodes |
| 55194 | Malasseziomycetes | Malassezia furfur (only if the Mfsap1 proposal in C1 is accepted) |

Also missing, used by rows already in basidiomycota.tsv: 5334 (Schizophyllum commune), 578458 (S. commune H4-8) as
Agaricomycetes, and 5207 (Cryptococcus neoformans, Cps1 row) as Tremellomycetes. 5270 (Mycosarcoma maydis, used by Lep1) is
already mapped to Ustilaginomycetes.
