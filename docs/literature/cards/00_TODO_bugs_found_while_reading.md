# Issues found while reading (to fix or flag in the report)
1. PRJCA008573 (NC1-3, CIN1-2) are FACS-sorted by compartment: exclude from lineage-composition figures/tests or flag them.
2. NC1-3 are ectocervix from endometrial-cancer patients, not healthy donors: rename or caveat "normal_healthy".
3. Author labels of SCP1950 for proliferating cells (clusters named gamma-delta T / vascular stem cells with RRM2, TOP2A genes) are probably wrong: consider mapping them to 'unknown' for scANVI training.
4. Nodal "epithelial" cells in E-MTAB-12305 (L1) carry immunoglobulin / immune genes: check contamination before calling them tumor cells.
5. Pseudobulk pairs: Commun Biol 2022 says each of the 3 Fudan patients has tumor + matched adjacent. We lost pair P3 and G168652_N because min_cells=100 epithelial cells; check epithelial counts of FUD_N3 and G168652_N and rerun with a lower minimum (e.g., 50) to recover up to 4 pairs.
6. Validate tumor calls with the known cervical CNA signature (3q and 18 gain; 3p, 5, 13 loss; Li and Hua 2022): compute arm-level scores per cell and report AUC malignant-like vs others.
7. Add a CNV-correlation criterion (cell profile vs tumor mean > 0.5) as in Cancer Commun 2023 (GSE197461 paper).

## Bug 6 (2026-11-24, found while scoring literature markers): shared gene space loses epithelial markers
qc.py `sc.pp.filter_genes(out, min_cells=1)` drops genes with zero counts in each sample; the atlas gene space is the intersection over samples (12,292; about 15,006 if zero-count genes were kept). Lost: KRT5, KRT6B, KRT13, SERPINB3/4, SPRR1B/3, CALML3/5, LCN2, MUC4, MUC5B, MUC16, AGR2, POSTN, CEACAM5, PSCA; Fan MP6, MP7, MP8 lose 12, 11, 15 of 30 genes. Fix prepared (not applied): remove the filter_genes call and rerun steps 01-16.
