# Brief: rebuild the lineage marker panels from the papers of our datasets (decision L1)

## Goal
Every gene in `config/marker_genes.yaml` must be named as a marker of that lineage in at least one source
paper of a dataset the atlas uses. The user decided (2026-12-09) that no criterion may come from Fan 2023 or
from papers whose data we do not use.

## Allowed sources (papers of our datasets)
Cards are in `docs/literature/cards/` (repo root `/Users/sev_rz/Desktop/zhao lab/cervical-cancer-atlas`):
- 01 Li & Hua 2022 Front Immunol, metastasis (E-MTAB-12305)
- 16 Li & Hua 2022 Front Immunol, premalignant (E-MTAB-12305)
- 09 Li & Hua 2022 Commun Biol (E-MTAB-11948 = same Fudan tumors)
- 20 Li 2021 Mol Ther Nucleic Acids (GSE168652)
- 05 Li 2023 J Med Virol (S-BSST1035)
- 08 Qu 2023 Cancer Commun (GSE197461)
- 04 Guo 2023 (GSE208653)
- 03 Liu 2023 Sci Adv (PRJCA008573)
- 15 Sandoval 2026 Cancer Res (GSE297041)
Not allowed as sources: Fan 2023, Cao 2023, Liu X 2023 (SCP1950), and re-analyses (Chen 2025, Xia 2025,
Li Y 2023 bioRxiv). You may list them as extra support in the trace table, marked "not a source".
Read the cards first. Where a card does not name the markers of a lineage, look in the full texts the repo
holds (search the repo for `papers_atlas` and `docs/literature/notes/*.pdftxt`). Quote the exact location.

## Constraints
- Keep the 8 lineage keys exactly (code uses them): epithelial, T_NK, B_plasma, myeloid, mast, fibroblast,
  endothelial, smooth_muscle_pericyte. Aim for 4-8 genes per panel; prefer genes named by 2+ papers.
- Genes of the same lineage only (no proliferation genes, no genes the papers name for a sub-state only).
- A neutrophil lineage is not part of this change. Report the neutrophil markers the papers name, but do not add a panel.
- Edit only `config/marker_genes.yaml`: header comment naming the source papers, and a short source comment per
  panel. Write the per-gene trace to
  `agent_notes/tasks/2026-11-23_01-05_cervical_atlas/marker_sources.tsv`
  (columns: lineage, gene, papers, location/quote, kept yes/no).
- Check the new genes exist in the gene list of a local count table (header of
  `/private/tmp/claude-501/-Users-sev-rz-Desktop-zhao-lab-cervical-cancer-atlas/e709aab6-6f2c-4110-b5dc-73ad369c5fe7/scratchpad/omix001005/OMIX001005-20-09.count.tar.gz`,
  cells in rows, gene symbols as columns) and report any that are missing.

## Return (at most 40 lines)
The old and new panels, every gene dropped with the reason, every gene added with its sources, the neutrophil
markers found, and any lineage with weak support (only one paper).
