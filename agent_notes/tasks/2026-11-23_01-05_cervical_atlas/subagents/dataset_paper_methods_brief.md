# Brief: what the dataset papers do for malignant-cell calls, malignant sub-clusters, DE and node vs primary

Repo: /Users/sev_rz/Desktop/zhao lab/cervical-cancer-atlas (branch task/cervical_atlas). Read-only task: write ONE file, the output below. Edit nothing else, commit nothing.

## Why
The atlas is being rebuilt under a user rule: every analysis criterion must come from the papers of the datasets the atlas uses (Fan 2023 and SCP1950/Liu X 2023 are excluded; do not use them). The user decided: (a) malignant cells are sub-clustered with Leiden "as the dataset papers do", replacing NMF meta-programs; node vs primary compares sub-clusters; (b) tumor calls keep our own CNV caller (threshold = 95th percentile of normal-epithelium burden) plus Qu 2023's criterion that a cell's CNV profile must correlate with its tumor's mean profile (r > 0.5); (c) DE = Wilcoxon on cells with BH correction, no pseudobulk; scCODA for composition. You must find out exactly what the papers did so the code can follow them.

## Datasets in the atlas and their papers
- E-MTAB-12305 (master copy; also E-MTAB-11948, S-BSST1035 duplicates): Li & Hua 2022 metastasis (card 01, full text docs/literature/notes/lihua2022_fimmu_metastasis.pdftxt), Li & Hua 2022 premalignant (card 16, lihua2022_fimmu_966291.pdftxt), Li 2022 Commun Biol (card 09, commbiol2022_s42003-022-04142-w.pdftxt), letter card 19.
- S-BSST1035 AD1-3: Li 2023 JMV (card 05), Chen 2025 EOCC (card 07).
- GSE168652: Li 2021 Mol Ther NA (card 20), Li 2023 HPV bioRxiv (card 06, li2023_biorxiv_hpv_GSE168652.pdftxt).
- GSE197461: Qu 2023 Cancer Commun (card 08).
- GSE208653: Guo 2023 (card 04, PMC10040725.txt); Xia 2025 reanalysis (card 12).
- PRJCA008573: Liu 2023 Sci Adv (card 03).
- GSE297041: Sandoval 2026 Cancer Res (card 15).
- GSE236738: no card; GEO title "Chemoradiotherapy-induced ACKR2+ tumor cells drive CD8+ T cell senescence".
- Wang 2025 Sci Rep combined reanalysis (card 10, wang2025_scirep.pdftxt) uses several of these sets.
Cards: docs/literature/cards/. Full texts: docs/literature/notes/*.txt and *.pdftxt (PMC*.txt files: open the head of each to see which paper it is). PDFs: docs/literature/pdfs*/ (use them only if a text file is missing). Cards are summaries written by earlier agents: verify every method detail against the full text and quote it.

## Questions (answer per paper, with a short verbatim quote and file:line for each answer; write "not stated" when the text does not say it)
1. Malignant-cell call: method (inferCNV, CopyKAT, own), reference cells, window, threshold, any correlation criterion. For Qu 2023 give the exact definition of the correlation rule: correlation of what with what (the mean CNV profile of which cells: all epithelial cells of the tumor, the top 5% by CNV score, the cells above threshold?), Pearson or Spearman, the cut-off, and whether it is combined with a CNV-score threshold (AND/OR).
2. Malignant or epithelial sub-clustering: which cells are clustered (all epithelial, malignant only, per condition), pooled across patients or per patient, batch correction for this step (none, Harmony on sample or patient, CCA, other), number of HVGs and PCs, clustering algorithm and resolution, how sub-clusters are characterized (marker genes, test, thresholds), and whether clusters were patient-specific.
3. DE: test (Wilcoxon / FindMarkers / FindAllMarkers), logFC cut-off, min.pct, adjusted p cut-off, multiple-testing method.
4. Node (lymph-node metastasis) vs primary tumor (mainly Li & Hua 2022 metastasis, E-MTAB-12305 T4 vs L1, and any other paper with nodes): what they compared (sub-cluster fractions, DE, CNV, trajectories) and how.
5. Author cell labels: which deposits ship cell-level labels we could check our lineages against (column names if stated).

## Output
Write agent_notes/tasks/2026-11-23_01-05_cervical_atlas/subagents/dataset_paper_methods.md:
- one table per question (paper x answer, with quote + file:line);
- a closing section "Consensus for the atlas": the steps the code should follow for (1) the Qu correlation rule, (2) malignant sub-clustering (cells, pooling, correction, HVG, PCs, resolution, marker test), (3) DE thresholds, (4) node vs primary comparison; for each say which papers support it and where the papers disagree. Do not invent a step no paper uses; when papers disagree, list the options and the number of papers behind each.
Keep it under about 250 lines. Return a 10-line summary as your final message.
