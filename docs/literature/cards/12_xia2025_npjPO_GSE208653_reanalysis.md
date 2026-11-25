# Xia P et al. 2025 npj Precis Oncol (single-cell + spatial, SPP1-CD44 axis; PMC12120119) - RE-ANALYSIS of GSE208653 / GSE208654 (the Guo 2023 data)
Read status: Methods, data collection and the start of Results read in full; later results (SPP1/CD44 biology, spatial niches) skimmed.
Design: used the 9 public scRNA samples of GSE208653 (2 uninfected normal, 2 HPV+ normal, 2 HPV+ HSIL, 3 HPV+ cancer; GSM6360680-88) and 2 cancer spatial samples of GSE208654 (GSM6360691-92). It is NOT a new dataset.
Methods: QC UMI <200, genes outside 200-5000, mito >15% removed; Harmony 1.2.1; Seurat 4.4; tumor cells: inferCNV (epithelial cells of tumor samples) then K-means clustering to identify tumor cells; Monocle 2, CytoTRACE; pySCENIC; scMetabolism; CellChat; cell2location with the scRNA data as reference (30,000 epochs); MISTy, COMMOT; stats: Fisher, ANOVA, Wilcoxon, log-rank.
Authors' limits: only 9 specimens.
Relevance: (1) resolves the OpenEvidence list item: Xia = same data as Guo/GSE208653, already in our atlas; (2) code is public (github BioinfoXP/spp1_cc_code), useful to compare QC and tumor calling on the very samples we use; (3) tumor identification by inferCNV + K-means is cluster-level, like Guo.

## Update 2026-11-24: epithelial results read
inferCNV with normal epithelium of the HPV-negative normal samples (NO_HPV) as the reference (a normal-epithelium reference, as in Fan 2023), gains on chromosome 1 in tumour epithelium; tumour cells in cancer samples then identified by K-means on the CNV profile; tumour epithelium has higher CytoTRACE stemness, up-regulated glycolysis and nucleotide metabolism, lower immune pathways than normal epithelium. Matches our finding that the signature has 1q gain and that hypoxia/glycolysis recurs as a program.
