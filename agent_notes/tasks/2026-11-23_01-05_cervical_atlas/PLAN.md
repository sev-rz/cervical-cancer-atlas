# PLAN v2: cervical cancer atlas rerun (2026-12-09)

Status: APPROVED by the user on 2026-12-09 (decisions below, confirmed 16:05 Dubai). Replaces the plan of 2026-11-23 (in git history).

## Objective
Rebuild the atlas with criteria taken only from the papers of the datasets the atlas uses, in the PI's order: (1) metastasis atlas, (2) whole atlas, (3) precancer, (4) the lab patient. Deliverables: renumbered pipeline in `scripts/` + `src/cervatlas/`, atlas objects on Lustre, figures and tables, rewritten atlas report and patient report (PDFs in `docs/report/pdf/`), task REPORT.md, pushed branch `task/cervical_atlas` (no PR, no merge).

## Data
`metadata/samples.tsv`: 73 rows (69 included; GSE171894 excluded). Datasets: E-MTAB-12305, S-BSST1035 (AD1-3), GSE168652, GSE197461, GSE208653, PRJCA008573 (NC1-3 set B, CIN1-2, CESC1-8), GSE236738, GSE297041, plus the lab patient WNX_004_CTL_2 (new row). SCP1950 and Fan 2023 removed entirely.

## Decisions (user, 2026-12-09)
- QC: genes >= 200, UMI >= 200, mito <= 20%, no upper bound, Scrublet. (`Series.between(200, None)` is all False under pandas 3: handle a missing max explicitly.)
- Integration: Harmony only (batch = dataset), 2,000 HVG, 30 PCs, Louvain resolution 0.8 for the atlas. No scVI/scANVI/scIB, no scArches mapping.
- Lab patient: a row of samples.tsv, its own batch, through every step (needs a sources.tsv row, lab-internal).
- Lineages: marker panels `config/marker_genes.yaml` (48 genes, 8 panels), majority label per cluster; check against author labels where a deposit has them (GSE297041 Seurat object).
- Tumor call: own caller (window 250, mean-absolute burden, kNN-smoothed, threshold T = 95th pct of normal epithelium) AND Qu 2023 rule r > 0.5: Pearson r per cell against the leave-one-out mean CNV signal of the sample's cells with burden > T. No infercnvpy, no CopyKAT.
- Epithelial sub-clusters (replace NMF): all epithelial cells of all conditions pooled; new 2,000 HVGs, regress total_counts and pct_counts_mt, 30 PCs, Harmony batch = dataset; Louvain at 0.2, 0.6, 0.8; malignancy read per cluster. User picks the main resolution after seeing cluster counts and patient shares (pause point).
- DE: Wilcoxon on cells, BH; significant = |log2FC| > 0.5 and FDR < 0.01; full tables kept.
- Composition: scCODA stays; all 13 PRJCA008573 samples (FACS-sorted) and treated samples left out.
- Treated samples (condition tumor_treated): integrated, kept out of every test.
- Tumor comparison: malignant vs non-malignant epithelium within tumors (Qu 2023 section 2.6), all untreated tumors.
- Node vs primary (Li & Hua 2022): sub-cluster shares per sample (descriptive), Wilcoxon node vs same-patient primary.
- Arm-level CNA check: arms from Li 2022 Commun Biol only; 1q dropped; `config/reference_programs/wang2025_NCCG_46.txt` to trash.
- Repo: dropped scripts to trash/, kept steps renumbered (old->new table in scripts/README.md). Commits without Claude attribution.

## Pipeline (detail: refactor_plan.md section 1, method detail section 3)
00 sample table -> 01 load + QC (per dataset, parallel) -> 02 QC figures -> 03 integrate (Harmony, Louvain, UMAP) -> 04 lineages + tumor calls (CNV per dataset, parallel) -> 05 tumor-call checks -> 06 epithelial sub-clusters (3 resolutions; PAUSE for user pick) -> 07 metastasis / precancer / tumor comparison / scCODA -> 08 scCODA LOPO -> 09 stats checks -> 10 figures -> 11, 11b lab patient -> reports.

## Compute
All CPU (harmonypy 2.1.0 is C++ CPU; no step needs a GPU). ws-ia: 2 running jobs, 24 CPU, 107 GB per user. gpu partition: 16 CPU, 90 GB, 1 GPU per user; used for CPU work only when it accepts CPU-only jobs and ws-ia is full. GPU (torch 2.11, CUDA 12.8) only if the CNV step profiles as slow. Twin (small subset) run before the full run.

## Metrics / outputs reported
Cells per sample after QC; lineage composition; agreement with author labels (GSE297041); malignant-like counts by condition and per sample; arm-level CNA check per dataset; sub-cluster counts and patient shares at each resolution; node vs primary shares and DE; precancer progression; within-tumor malignant vs non-malignant DE; scCODA credible effects; lab patient placement.

## Assumptions (made off-hours)
- 2026-12-09 05:55: infercnvpy conflict (05:50 "run as check" in the other session vs 05:55 "not used" here): the later answer holds.
- 2026-12-10, user: sub-cluster main resolution 0.2. Malignant_like rule unchanged (A); the report gives burden / threshold by condition, and calls below 2x in HSIL, CIN and normal tissue are described as low-amplitude CNV, not tumor-like.
