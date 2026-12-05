# Eurotiomycetes — unresolved and rejected candidates

Date: 2026-12-03. PMIDs were checked against Europe PMC / PubMed (title, authors, abstract; full text where open).
Accessions were checked against `rest.uniprot.org`. Kiss 2019 JGI files in `to_import/kiss2019_jgi/` were looked at only as a
lead list (Hisca1 is the only Eurotiomycete portal); no accession was taken from them.

**Net result: 6 rows (1 hard negative, 5 positives of which 2 are secretory and 3 moonlighting). The Eurotiomycetes positive clusters
stay at the minimum, so the fold gains little margin.** Verified fold-relevant positives are rare: the direct-assay literature for
this class is dominated by cytoplasmic moonlighting enzymes, by antibody-blocking experiments and by polysaccharide (not protein)
adhesion. The two secretory positives (paracoccin, Yps3) are weak (binding only).

## A. Already in the benchmark or curated table — not re-added

- A. fumigatus CalA Q4WXJ1, CspA Q4WXC4 (PMID 20656913), RodA P41746, RodB E9QT94; A. nidulans RodA P28346 and DewA P52750;
  Blastomyces BAD1 A4D962; Coccidioides SOWgp Q8NK60/Q8NK61/Q96V71; Paracoccidioides gp43 Q9HDL9, GAPDH Q8X1X3, TPI Q96VN5,
  14-3-3 Q6S9D7, enolase A5JQI1/C1G9X3; Histoplasma Hsp60 P50142; Talaromyces Mp1p B6QUR1.
- **A. fumigatus RodA (P41746), noted for the owner.** Thau 1994 (PMID 7927699) is a direct ko assay with a split result: rodA-null
  conidia adhered less to collagen and BSA but not differently to pneumocytes, fibrinogen or laminin. It is in the curated table
  as E2 and excluded in v1; not duplicated here. This is a mixed result and would be a poor positive.

## B. Candidates rejected or not assessable

### B1. Rejected: no direct adhesion assay on the protein

- **Sph3, A. fumigatus (Q4WX17, AFUA_3G07900), PMID 26342082.** Secreted GH135 hydrolase; the sph3-null mutant lacks GAG and the
  recombinant enzyme is active (function shown), which would make it a hard negative like Agd3. The abstract reports GAG production,
  not an adhesion assay, and the full text is not open in PMC; no adherence result could be verified. Ready to add as an
  indirect hard negative if the owner confirms an adhesion measurement in the paper.
- **Ega3, A. fumigatus (Q4WX16 is annotated alpha-galactosidase in UniProt, AFUA_3G07890), PMID 31416836.** Recombinant enzyme
  disperses biofilms; no deletion adhesion assay; UniProt name does not match the paper (GH114 galactosaminidase). Not entered.
- **Arthroderma benhamiae HypA, PMID 22408226.** hypA deletion removes surface hydrophobicity and raises immune activation; no
  adhesion or attachment assay. Not entered.
- **Trichophyton rubrum adhesin-like tandem-repeat genes, PMIDs 26993619, 32301521.** Expression induction on keratin only.
  No protein tested, no accession pinned. Not entered.
- **T. rubrum StuA, PMID 34169004.** Transcription factor. Not entered.
- **Histoplasma YPS3 RNAi, PMID 17403872.** Organ-colonisation defect, macrophage infection normal; not an adhesion assay (the
  protein is entered on the separate binding evidence of PMID 15821128).
- **A. fumigatus Gpi7, PMID 34956933.** ER EtN-P transferase (not surface) and the deletion increases adhesion. Not entered.
- **A. fumigatus MedA, SomA, MAPKs, GcnE, Elp3 (PMIDs 19889083, 26529322, 32743127, 31100153, 36374932).** Regulators, not
  secretory proteins.
- **A. nidulans GDP-mannose transporters and alpha-1,3-glucan synthase (PMIDs 29420778, 29087495).** Membrane or Golgi proteins;
  adhesion changes are secondary to wall composition.
- **A. oryzae RolA, PMID 16135240 (and 35108098, 25273133).** Purified RolA adsorbs to polyester film and recruits the cutinase
  CutL1 (QCM binding). The ligand is a synthetic polymer, not a host or fungal cell, and no ko adhesion/aggregation assay was
  found; borderline for the binding rule. Not entered; the owner could add the hydrophobin as a binding positive if
  surface-polymer attachment counts.
- **Fonsecaea pedrosoi 'adhesin', PMID 12054054.** Biochemically isolated, never sequenced.
- **Penicillium (Talaromyces) marneffei conidia, PMIDs 16455229, 10496896, 9826390.** Heparin/chondroitin sulfate and sialic acid
  mediate attachment; host or fungal glycans, no protein identified.

### B2. Antibody-blocking only, so not scored: Microsporum canis subtilisin Sub3

PMIDs 18719187 and 22633172 (Baldo 2008, 2012). Two mAbs against Sub3 reduced arthroconidial adherence to reconstructed feline
epidermis by 23%, and the serine-protease inhibitor chymostatin by 53%. The 2012 paper shows the propeptide inhibits Sub3
enzyme activity but did not block adherence (it was inactivated by arthroconidia), so it does not settle whether the activity is
needed. No deletion mutant. Neither a positive (no ko/het_expr/binding) nor a clean hard negative (adhesion is reduced when the
protein is blocked). Not entered. No UniProt accession was fetched, because the row was not added.

### B3. Accession could not be pinned

- **P. brasiliensis EF-Tu, PMID 27634774.** Recombinant protein binds fibronectin and plasminogen by ELISA, and blocking antibody
  lowers pneumocyte interaction 2- to 3-fold. The paper's full text is not open and the strain is not stated in the abstract.
  Candidates: C1G4T3 (Pb18, PADG_01949, 441 aa) and C1GWM6 (Pb01, PAAG_02921, 441 aa). Not entered until the strain is read.
- **P. marneffei HSP60 (I2D1C3), PMID 24128375.** Tested in the same paper as GAPDH and did NOT inhibit conidial adherence.
  It is cytoplasmic/mitochondrial and has no function_shown, so it is not a valid hard negative. Not entered.

### B4. Not assessed

- Exophiala and other Chaetothyriales, Penicillium (Eurotiales outside T. marneffei), Aspergillus niger/flavus/oryzae: PubMed and
  Europe PMC searches (adhesion, adherence, hydrophobin, attachment, aggregation) returned no protein with a ko, het_expr or
  binding assay and a UniProt entry.
- Coccidioides: apart from SOWgp (PMID 12065484, already present) the searches found only reviews and vaccine antigens.
- Blastomyces: BAD1 papers (PMIDs 10209038, 8530512, 26396244, 7529285) concern the entry already present; Eng2 was not found
  with an adhesion assay.
- Histoplasma lectin (PMID 41805922) was not read.
- Hard negatives with adhesion measured and unchanged: none newly verified for Eurotiomycetes. A. fumigatus Gel2, Crh and Dfg5
  were searched for and no single-mutant adhesion result could be verified (the Levdansky double mutants, PMID 20656913,
  combine ECM33, GEL2 and cspA and cannot give a clean single-protein negative).

## C. Judgement calls the owner should settle

1. **Paracoccin (C1G842)** is both a lectin/chitinase (enzyme shown) and a laminin binder. Scored here as a positive on the 2006 and
   2014 laminin binding. If a binding assay to laminin without an attachment assay is judged too weak, drop it.
2. **Yps3 (Q00950)** binds chitin and fungal cell surfaces, not a host ligand. Kept on the letter of the binding rule; first
   candidate for removal.
3. **Agd3 (Q4WX15)** as an indirect hard negative: the secretory status rests on a SignalP prediction and the extracellular
   complementation, not a UniProt signal annotation.
4. The three moonlighting rows (A8C5S7, Q5YLB8, Q96UH7) do not enter the fold counts; they are on record only.

## clade_map additions

Taxa used in `eurotiomycetes.tsv` that are not in `truth/benchmark/clade_map.tsv` (checked 2026-12-03), all Eurotiomycetes
(order Onygenales or Eurotiales):

| taxon_id | proposed class | organism |
|---|---|---|
| 121759 | Eurotiomycetes | Paracoccidioides brasiliensis |
| 502779 | Eurotiomycetes | Paracoccidioides lutzii Pb01 (ATCC MYA-826) |
| 502780 | Eurotiomycetes | Paracoccidioides brasiliensis Pb18 |
| 37727 | Eurotiomycetes | Talaromyces marneffei (species-level taxon) |

(5037, Histoplasma capsulatum, and 330879, A. fumigatus Af293, are already mapped.)
