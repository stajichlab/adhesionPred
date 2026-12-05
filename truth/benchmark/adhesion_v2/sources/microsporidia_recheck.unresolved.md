# Microsporidia re-check (2026-12-04)

## Prybylski 2022, PMID 34808329 (the ricin-B-lectin paper v1 could not read)

Now in the owner's Paperpile library (citekey Prybylski2022-ej). The PDF text could not be extracted with the Paperpile tool (it rejects the
file's mime type), so this verdict rests on the PubMed abstract (read through Europe PMC), not the full text.

- Proteins: AaRBLL-1 and AaRBLL-2 (*Anncaliia algerae*), EcRBLL-1 (*Encephalitozoon cuniculi*); localised to the spore wall and/or the polar tube.
- Assay: pre-treatment of spores or host cells with recombinant protein or antibody, then **proliferation** of the parasite. The abstract reports a
  significant decrease of proliferation and concludes the proteins are "involved in the infection process"; adherence itself is not stated to be
  measured.
- Verdict from the abstract: does **not** meet the inclusion rule (no deletion, no heterologous expression, no direct binding measurement; a
  proliferation read-out after blocking). Not added. If the full text shows a direct adherence read-out (spores bound per cell) the proteins could be
  added with `binding` or an owner-defined blocking-assay code; the owner or a person with the readable PDF should check the Methods ("adherence
  inhibition assay") before any row is written. Accessions for the three proteins were not resolved here.

## Owner decision 2026-12-04
Not added (no direct adherence read-out seen). The owner wants lectin/carbohydrate-binding domains recognised in fungal proteins anyway, as they may help predict adherence and carbohydrate binding. That is a feature-module item (ricin-B, Jacalin, etc. Pfam/InterPro domains in the sorting hat), not a benchmark row.

Rows dropped from adhesion_v2 on owner review: Mcl1 Q307M9, FgHyd2 I1RDQ0, Cpl1 J9VQE5, Yps3 Q00950 (weak evidence). Gas2 Q9USU5 relabelled hard_negative (indirect). Held back: Mfsap1, Msp Sub3, F. oxysporum HAM-7.
