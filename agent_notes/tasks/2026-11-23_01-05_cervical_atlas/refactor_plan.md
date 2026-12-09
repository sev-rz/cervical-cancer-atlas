# Refactor plan for the next atlas rerun (written 2026-12-09)

**Outcome.** The rerun pipeline shrinks from 30 numbered scripts to 13, and every step runs on CPU. It removes SCP1950, Fan 2023, scVI/scANVI, scIB, scArches mapping, pseudobulk and NMF. It adds Qu 2023's CNV-correlation criterion to the own tumor caller and replaces NMF programs with Leiden sub-clusters of malignant cells, done as the dataset papers do. The plan is concrete enough to implement file by file. Nothing in the repo was changed by the planner.

Decisions applied: the brief of 2026-12-09 (`subagents/refactor_plan_brief.md`, items 1-6, 8, 9) and the user's updates of 05:55, which override the brief:
- U1. Harmony only. No scIB benchmark, no scVI/scANVI. Old 03, 03b and `src/cervatlas/benchmark.py` go to trash. Neighbors, UMAP and Leiden on `X_harmony` move into the integration step.
- U2. infercnvpy is not used. Brief item 7 is dropped. No infercnvpy step.
- U3. Treated samples (`condition == "tumor_treated"`) are integrated but kept out of every statistical test.
- U4. Dropped scripts go to `trash/` (with the `trash` helper). Kept steps are renumbered by stage. `scripts/README.md` gets the old->new table.
- U5. Malignant sub-clusters follow the dataset papers (section 3.4).

Code state: I read every file under `scripts/`, `src/cervatlas/`, `tests/`, `config/`. Commit 20bf824 (rerun prep) changed only `scripts/00_build_sample_table.py`, `config/params.yaml`, `config/marker_genes.yaml` and metadata among these; I read those files in their current form. Line numbers below refer to the files as of 20bf824.

Decision labels used below: D1 SCP1950 removed, D2 Fan removed, D3 QC, D4 Harmony, D5 Wilcoxon+BH, D6 tumor call C2 + Qu criterion, D8 sub-clusters, D9 composition exclusions, U1-U5 as above.

## 1. New pipeline, stage by stage

All steps read `config/params.yaml` and write to the Lustre project folder as now. All steps are CPU. Run them in this order.

| New step | Script | What it does | Reads | Writes | Serves |
|---|---|---|---|---|---|
| 00 | `00_build_sample_table.py` | One row per sample; FACS flag in `input` (O5); lab patient row (O1) | (code) | `metadata/samples.tsv` | D1, D9, U3, O1 |
| 01 | `01_load_qc.py` | Load each `include == yes` sample, QC (genes >= 200, UMI >= 200, mito <= 20%, no upper bound, Scrublet), write per-sample h5ad | samples.tsv, raw data | `data/interim/qc/<sample>.h5ad`, `qc_metrics.parquet`, `results/tables/qc_summary.tsv` | D1, D3 |
| 02 | `02_qc_figures.py` (old 01b) | QC overview figure, merged QC table | QC tables | `qc_overview.png`, `qc_summary_all.tsv` | D3 |
| 03 | `03_integrate.py` (old 02 + embedding part of old 03) | Merge samples listed in samples.tsv, marker coarse labels, HVGs, PCA, Harmony (batch = dataset), neighbors, UMAP, Leiden, overview UMAP | QC h5ad files | `data/processed/atlas_integrated.h5ad` (`X_pca`, `X_harmony`, `X_umap`, `leiden`, `coarse_label`), `umap_atlas_overview.png` | D1, D4, U1, U3 |
| 04 | `04_annotate_malignant.py` | Lineage = majority marker label per Leiden cluster; dot plot; own CNV caller per dataset; threshold T = 95th pct of normal epithelium; Qu criterion r > 0.5; `epi_class` | atlas_integrated | `atlas_annotated.h5ad`, `annotation_validation.tsv`, `epithelial_class_by_condition.tsv`, `cnv_burden_validation.png`, `umap_lineage_malignant.png`, `data/interim/cnv/<dataset>.npy` | D1, D6 |
| 05 | `05_tumor_call_checks.py` (old 11_tumor_call_checks merged with old 11_validate_cna_signature) | Arm-level CNA signature check per dataset and per sample; purity and reference counts per sample | atlas_annotated | `cna_signature_validation_by_dataset.tsv`, `cna_signature_by_sample.tsv`, `sample_purity_and_reference.tsv` | D2, D6, U3 |
| 06 | `06_malignant_subclusters.py` (new; replaces old 05_programs) | Pooled sub-clustering of malignant-like cells of untreated tumors and the node (section 3.4); markers by Wilcoxon | atlas_annotated | `atlas_final.h5ad` (+ `mal_subcluster`), `malignant_subcluster_*.tsv`, `umap_malignant_subclusters.png`, `malignant_subcluster_markers_dotplot.png` | D8, D5, U3, U5 |
| 07 | `07_metastasis_precancer.py` (old 06) | Composition per sample (FACS-sorted samples out), node vs primary (sub-cluster shares, kNN in `X_harmony`, Wilcoxon), precancer progression, tumor vs adjacent Wilcoxon, scCODA | atlas_final | tables and figures listed in 2.1 | D5, D8, D9, U3 |
| 08 | `08_robust_stats.py` (old 10) | scCODA leave-one-patient-out only | atlas_final | `sccoda_lopo_inclusion_probability.tsv` | D5, D9, U3 |
| 09 | `09_stats_checks.py` (old 16) | Top node-vs-primary genes with BH p-values; epithelial cells per tumor/adjacent sample | step 07 table, atlas_final | `L1_vs_T4_wilcoxon_top_genes_with_pvalues.tsv`, `epithelial_cells_per_sample_tumor_adjacent.tsv` | D5 |
| 10 | `10_extra_figures.py` (old 09; takes over the before/after UMAP of old 03/08) | Overview schematic (counts from data), before/after UMAP (PCA vs Harmony, 60,000-cell subsample), composition bars, patient UMAP, CNV heatmaps | atlas_final, tables | figures listed in 2.1 | D1, D2, D9, U1 |
| 11 | `11_lab_patient.py` (old 23) | Lab patient aggregates from the atlas object (O1 option A): composition vs whole-cell atlas samples, nearest atlas cells in `X_harmony`, CNV burden, nearest malignant sub-cluster, SPP1 | atlas_final | `patient_WNX004_*` tables and figures | U1, D9, O1 |
| 11b | `11b_lab_patient_checks.py` (old 23b) | Follow-up checks of the patient (base rates, markers, CNV calibration, arm calls, SPP1) | atlas_final | `patient_WNX004_*` tables and figures | O1 |

Helper scripts keep their names: `scripts/validate_metadata.py`, `scripts/build_reports.sh`.

Before the rerun, on the cluster: move the 2026-11-27 outputs aside as before (precedent `data/processed/pretreated_20261124/`, `results_pretreated_20261124/`): `data/interim/qc/`, `data/interim/qc_metrics*.parquet`, `results/tables/`, `results/figures/`, `data/processed/atlas_*.h5ad`, `data/processed/models/`. Reason: old SCP1950 h5ad files and old `*_rerun` QC tables would otherwise leak into the new run (section 5, items P1-P3).

### 1.1 Old -> new table (goes into `scripts/README.md`)

| Old script | New | Fate |
|---|---|---|
| 00_build_sample_table.py | 00_build_sample_table.py | edit |
| 01_load_qc.py | 01_load_qc.py | edit |
| 01b_qc_figures.py | 02_qc_figures.py | rename + edit |
| 02_integrate.py | 03_integrate.py | rename + rewrite |
| 03_embed_benchmark.py | (neighbors/UMAP/Leiden -> 03; before/after UMAP -> 10) | trash (U1) |
| 03b_benchmark_only.py | - | trash (U1) |
| 04_annotate_malignant.py | 04_annotate_malignant.py | edit |
| 05_programs.py | 06_malignant_subclusters.py (new code) | trash (D8) |
| 06_metastasis_precancer.py | 07_metastasis_precancer.py | rename + edit |
| 07_mapping_test.py | - | trash (D4) |
| 08_replot_umaps.py | - (its figures come from 03 and 10) | trash (U1) |
| 09_extra_figures.py | 10_extra_figures.py | rename + edit |
| 10_robust_stats.py | 08_robust_stats.py | rename + edit |
| 11_tumor_call_checks.py | 05_tumor_call_checks.py | rename + edit |
| 11_validate_cna_signature.py | merged into 05 | trash (duplicate) |
| 12_program_baselines.py | - | trash (D2, D8) |
| 13_program_variants.py | - | trash (D1, D8) |
| 14_cnmf_check.py | - | trash (D2, D8) |
| 15_mapping_uncertainty.py | - | trash (D4) |
| 16_stats_checks.py | 09_stats_checks.py | rename + edit |
| 17_fan_file_checks.py | - | trash (D2) |
| 18_fan_caller_check.py | - | trash (D2) |
| 19_clean_programs.py | - | trash (D8; contamination flag replaced, section 3.4) |
| 19b_clean_programs_v3.py | - | trash (D8) |
| 20_fan_label_transfer.py | - | trash (D1, D2) |
| 21_mapping_ood.py | - | trash (D4) |
| 21b_mapping_unseen_lineage_removed.py | - | trash (D4) |
| 22_cnmf_more_tumours.py | - | trash (D2, D8) |
| 23_lab_patient.py | 11_lab_patient.py | rename + rewrite |
| 23b_lab_patient_checks.py | 11b_lab_patient_checks.py | rename + edit |

Rename with `git mv` so history follows the file. Trash with `trash <path>` (goes to `<repo>/trash/`).

Check at 2026-12-09 (second session): `git diff --stat 20bf824 -- scripts src tests config workflow` is empty and `git status` shows no change there, so every file below is still in its 20bf824 state.

## 2. Per-file table

Counts over the 53 existing files: keep 6, edit 23 (9 of them also renamed), trash 23, open 1 (`wang2025_NCCG_46.txt`, section 3.7). New: 3 files. Lines are rough estimates of changed lines.

### 2.1 scripts/

| File (old name) | Fate | What exactly | Lines |
|---|---|---|---|
| 00_build_sample_table.py | edit | (a) O5: `input="FACS_sorted"` for all 13 PRJCA008573 rows (lines 68-77). (b) O1 option A: one row `LAB_WNX_004_CTL_2`, dataset `LAB_BD_Rhapsody`, patient `LAB_WNX_004`, condition `unknown`, chemistry `BD_Rhapsody_WTA`, loader `mex_zip`, path `lab_patient/WNX_004_CTL_2/WNX_004_CTL_2_RSEC_MolsPerCell_MEX.zip`, site/treatment/naive `unknown`. Regenerate samples.tsv (74 rows). | +8 |
| 01_load_qc.py | edit | Drop `restrict_to_author_nuclei` import (l.12) and the SCP1950 branch (l.37-38). | -3 |
| 01b_qc_figures.py -> 02_qc_figures.py | rename + edit | Read `qc_summary_rerun.tsv` and `qc_metrics_rerun.parquet` only if they exist (l.16-24); today the script crashes without them and lets stale ones override fresh rows. | ~8 |
| 02_integrate.py -> 03_integrate.py | rename + rewrite | File list = `metadata/samples.tsv` rows with `include == yes`, mapped to `interim/qc/<sample_id>.h5ad`; fail on a missing file (replaces the glob of l.17). Keep `score_lineages` (l.21). Delete l.22-35 (SCP1950 author labels; `coarse_label` stays marker-based, no `label_source`, no `author_cell_type`). Replace l.36-49 by `select_hvg` + `pca_harmony` (2.2) + `sc.pp.neighbors(use_rep="X_harmony", n_neighbors=15)`, `sc.tl.umap(random_state=0)`, `sc.tl.leiden(resolution, flavor="igraph", n_iterations=2, directed=False, random_state=0)` (moved from old 03 l.46-49) + `umap_panel(a, [bk, "condition", "coarse_label"], "umap_atlas_overview.png")`. Keep `del a.layers["counts"]`, `safe_write_h5ad`. Docstring: "Step 3 (CPU)". | ~45 |
| 03_embed_benchmark.py | trash | U1. | - |
| 03b_benchmark_only.py | trash | U1. | - |
| 04_annotate_malignant.py | edit | Delete l.27-34 (SCP1950 lineage check) and l.65-71 (SCP1950 malignant AUC); drop `map_author_label`, `roc_auc_score` imports. CNV loop (l.46-54): call `cnv_burden(..., return_signal=True)`, save the signal per dataset to `interim/cnv/<dataset>.npy` with cell names (`.tsv`); drop the ignored `n_jobs=12`. After T (l.60): second pass computes `cnv_corr` with `cnv_correlation` (2.2, 3.3) per dataset, groups = `sample_id`. `epi_class`: `malignant_like` (burden_smooth > T and r > 0.5), `cnv_high_uncorrelated` (burden_smooth > T, r <= 0.5 or undefined), `cnv_low`, `non_epithelial`. `annotation_validation.tsv`: threshold, normal cells used, cells per class. Figure right panel (l.82-84): histogram of `cnv_corr` for burden > T cells, split normal vs tumor conditions, line at 0.5. Add `"unknown"` to the order list l.77. Docstring. | ~50 |
| 05_programs.py | trash | D8; replaced by new 06. | - |
| (new) 06_malignant_subclusters.py | new | Section 3.4. | ~90 |
| 06_metastasis_precancer.py -> 07_metastasis_precancer.py | rename + edit | A (l.26-33): composition only for `input == "whole_cell"` samples; FACS-sorted samples listed in a footnote line. B: `knn_context(..., rep="X_harmony", cols=("sample_id","dataset","mal_subcluster"))`; panels and bootstrap (l.49-66) on `mal_subcluster` instead of `fan_program`; output `subcluster_usage_<L1_node|T4_primary>.tsv`, `metastasis_subcluster_usage.png`; Wilcoxon l.70 with explicit `corr_method="benjamini-hochberg"`. C: delete Fan heatmap l.99-110. D (l.112-128): replace pseudobulk by Wilcoxon on cells (O7), output `epithelium_tumor_vs_adjacent_wilcoxon.tsv`, `volcano_epithelium_tumor_vs_adjacent.png`; scCODA block unchanged (pairs are FUD_P1-3, G168652_P1 only, so no FACS-sorted and no treated sample enters). Imports: drop `score_programs`, `paired_deseq`, `pseudobulk`. | ~60 |
| 07_mapping_test.py | trash | D4. | - |
| 08_replot_umaps.py | trash | U1; figures come from 03 and 10. | - |
| 09_extra_figures.py -> 10_extra_figures.py | rename + edit | Schematic (l.24-37): text from data (datasets, samples, cells), steps "QC / Harmony / marker lineages / CNV burden + Qu correlation / malignant sub-clusters / node vs primary, precancer, Wilcoxon, scCODA". Delete scIB table l.39-59. Add before/after UMAP: 60,000-cell random subsample, neighbors+UMAP on `X_pca` and on `X_harmony`, panels dataset and condition -> `umap_before_pca.png`, `umap_after_harmony.png`. Composition bars: `input == "whole_cell"` only. CNV heatmaps: replace `SCP1950_CCI_2` (l.87) by `G208653_SCC_4` (Qu 2023 Fig 1D example). | ~35 |
| 10_robust_stats.py -> 08_robust_stats.py | rename + edit | Keep only A2 (scCODA LOPO, l.65-76) and the `pair` selection; delete A1, B, C (l.30-63, 78-146) and their imports. | -115 |
| 11_tumor_call_checks.py -> 05_tumor_call_checks.py | rename + edit | Delete (a) normal-epithelium reference (l.41-62; D2), SCP1950 lines 94-99, consensus (l.110-115). Keep (b) signature over all datasets, add the per-sample medians of old 11_validate (its l.72); AUC tables use `condition == "tumor"` only for the tumor side (U3). Keep (c) purity and reference counts; drop the own-cutoff `imbalance_flag` (l.108). Signature arms: see O8. Reads `atlas_annotated.h5ad`. | ~-50 |
| 11_validate_cna_signature.py | trash | Duplicate of 05 (b); its per-sample table moves into 05. | - |
| 12_, 13_, 14_ | trash | D2, D8 (13 also D1). | - |
| 15_mapping_uncertainty.py | trash | D4. | - |
| 16_stats_checks.py -> 09_stats_checks.py | rename + edit | Drop unused imports `paired_deseq, pseudobulk` (l.16); rename column `p_adj_bonferroni_or_bh` -> `p_adj_bh` (l.20-25); docstring. | ~6 |
| 17_, 18_, 20_ | trash | D2 (20 also D1). | - |
| 19_, 19b_ | trash | D8. | - |
| 21_, 21b_ | trash | D4. | - |
| 22_cnmf_more_tumours.py | trash | D2, D8. | - |
| 23_lab_patient.py -> 11_lab_patient.py | rename + rewrite | O1 option A: the patient is in the atlas, so delete load/QC (l.35-47), scArches mapping and latent check (l.55-70), OOD distance (l.72-77), own Leiden and lineage (l.84-89), CNV recomputation (l.91-101), NMF/Fan program scores (l.103-121). Patient cells = `a[a.obs["dataset"] == "LAB_BD_Rhapsody"]`. Nearest 30 atlas cells (non-patient) in `X_harmony` for neighbours tables; UMAP figure uses the atlas `X_umap` directly; patient malignant-like cells get the majority `mal_subcluster` of their 30 nearest atlas malignant cells (descriptive). Composition comparison only against `input == "whole_cell"` samples. Keep SPP1, QC and CNV-burden figures (burden and T now from step 04). | ~-120 |
| 23b_lab_patient_checks.py -> 11b_lab_patient_checks.py | rename + edit | `p` = patient cells from `atlas_final.h5ad` (l.26); `X_scANVI` -> `X_harmony` (l.37); docstring. | ~8 |
| validate_metadata.py | keep | Broken before the refactor (5, P4); not part of this work. | 0 |
| build_reports.sh | keep | No pipeline dependency. | 0 |
| README.md | edit | Replace the template line by the step list of section 1 and the old->new table 1.1. | ~45 |

### 2.2 src/cervatlas/

| File | Fate | What exactly | Lines |
|---|---|---|---|
| __init__.py, utils.py | keep | - | 0 |
| qc.py | edit | `filter_cells`: UMI test becomes `total_counts >= min_umi` plus `<= max_umi` only when `qc.get("max_umi")` is not None. Today `between(min_umi, None)` returns False for every cell (checked in the repo pixi env: `pd.Series([100.,300.]).between(200, None)` gives False, False), so a removed cap would drop all cells. | 3 |
| io.py | edit | Delete `scp` branch (l.105-106), `_scp` (l.121-129), `restrict_to_author_nuclei` (l.132-140). O1 A: add loader `mex_zip` (extract the zip once to `interim/extracted/<dataset>/<sample_id>/`, then `_mtx`). | -25/+6 |
| annotate.py | edit | Delete `AUTHOR_LABELS`, `map_author_label`, `author_lineage_labels` (l.46-95). | -50 |
| integrate.py | edit | Delete `train_scvi`, `train_scanvi`. Add `pca_harmony(a, n_pcs, batch_key, seed)`: log-normalise a copy of the HVG columns, `sc.pp.scale(max_value=10)`, PCA (`n_pcs`, O4), `harmonypy.run_harmony` on `X_pca` with `[batch_key]`, transpose guard `Z if Z.shape[0]==n_obs else Z.T` (from benchmark.py l.24-25); writes `obsm["X_pca"]`, `obsm["X_harmony"]`; X keeps raw counts. Docstring. | -16/+20 |
| benchmark.py | trash | U1. | - |
| malignant.py | edit | `cnv_burden(..., return_signal=False)`: when True also return `S[:n_epi]` (float32). New `cnv_correlation(S, groups, in_profile)` (section 3.3). Docstring l.1-2: drop the infercnvpy sentence (U2). | +25 |
| mapping.py | trash | No user left after 11_lab_patient rewrite. | - |
| metastasis.py | edit | `knn_context` defaults: `rep="X_harmony"`, `cols=("sample_id","dataset","mal_subcluster")`. | 1 |
| plots.py | edit | `LABEL_KEYS`: drop `scanvi_pred`. | 1 |
| programs.py | trash | D8; `score_programs`/`assign_program` lose all callers. | - |
| stats.py | edit | Delete `pseudobulk`, `paired_deseq`; keep `sccoda_test`; docstring. | -22 |

### 2.3 tests/ and config/

| File | Fate | What exactly |
|---|---|---|
| tests/test_author_labels.py | trash | Tests SCP1950 author labels only (D1). |
| tests/test_qc.py | new | `filter_cells` keeps a 60,000-UMI cell when `max_umi` is absent and when it is None (pins the bug in 2.2 qc.py). ~15 lines. |
| tests/test_malignant.py | new | `cnv_correlation` on synthetic signal: a clone of 30 cells with a shared gain gives r > 0.5; a group of one cell gives NaN (leave-one-out). ~20 lines. pytest is not in either pixi env (checked); run with `python -m pytest` after adding it, or as plain asserts. |
| config/params.yaml | edit | `qc`: comment cites dataset papers (3.1); `min_umi: 200`, delete `max_umi`, `max_pct_mito: 20`. `integration`: delete `scvi`, `scanvi`, `benchmark_cells`; add `n_pcs` (O4). `annotation.leiden_resolution` per O4. Replace `programs` block by `subclusters: {n_hvg: 2000, n_pcs: 30, n_neighbors: 15, resolution: 0.8, regress_out: [total_counts, pct_counts_mt]}` (3.4). |
| config/marker_genes.yaml | keep | Rebuilt 2026-12-09; do not change. |
| config/README.md | keep | Generic. |
| config/reference_programs/fan2023_nmf_mp.csv | trash | D2. |
| config/reference_programs/README.md | edit | Remove the Fan entry; describe or remove the Wang entry after 3.7 is decided (trash the folder if both files go). |
| config/reference_programs/wang2025_NCCG_46.txt | open | Section 3.7. |

Outside the table but affected: `workflow/Snakefile` (rules `integrate` marked GPU, `programs` = 05_programs, `mapping_test`, target `pseudobulk_*.tsv`) must follow the new step list; `pixi.toml` keeps `scvi-tools`, `pydeseq2`, `cnmf`, `decoupler`, `scib-metrics`, `scanorama`, `celltypist`, `bbknn`, `infercnvpy`, which no step uses after the refactor (removing them is the user's call).

## 3. Method details

Paper locations: PDFs in `/Users/sev_rz/Desktop/zhao lab/papers_atlas/` (page = PDF page), PMC texts in `docs/literature/notes/` (one-line files, so the location is a character offset).

### 3.1 QC (D3): every threshold has a dataset-paper source
- genes >= 200: Qu 2023 PDF p3, "Cells containing over 200 expressed genes and a mitochondrial unique molecular identifier (UMI) rate below 20%"; Li 2023 J Med Virol PDF p3, "cells with (1) <200 genes; (2) <800 UMI counts; and (3) cells with >20% mitochondrial gene count"; Li 2022 Commun Biol PDF p9, "cells with UMI number <200, gene number <200".
- UMI >= 200: Li & Hua 2022 Front Immunol metastasis PDF p3, "Cells with <200 unique molecular identifiers (UMIs) ... were considered low-quality cells and removed"; Commun Biol p9 (above).
- mito <= 20%: Qu p3 and Li 2023 p3 (above); Liu 2023 Sci Adv PDF p14 (">20% of UMIs derived from the mitochondrial genome").
- No upper bound for genes or UMI (user decision; keeps the high-UMI CESC cells).
- Scrublet: Commun Biol PDF p9, "the Scrublet software (version 0.2.2) was employed to identify and remove potential doublets". No paper states an expected doublet rate; `doublet_expected_rate: 0.06` stays (settled, see 6.2).

### 3.2 Harmony space (D4, U1)
Step 03: merge -> `score_lineages` (marker `coarse_label`, independent of any embedding) -> `select_hvg` (2,000, `seurat_v3`, batch = dataset, on counts) -> `pca_harmony` -> neighbors (k = 15) -> UMAP -> Leiden or Louvain (O4) -> lineage in step 04 as now (`cluster_lineage`). Batch key stays `dataset` (params comment: a sample is one patient, so a sample-level batch would erase patient biology). The lab patient (O1 A) and the treated samples are in this space as ordinary batches/samples (U3). harmonypy is locked at 2.1.0 in `pixi.lock`; its run time on about 500,000 cells is not measured.

### 3.3 Tumor call: own caller plus Qu's second criterion (D6) - one open question
Kept unchanged: `infer_cnv`/`cnv_burden` per dataset, reference = non-epithelial lineages of the same dataset, window 250, burden = mean |signal|, kNN-smoothed (15 neighbours in a 30-PC space of the signal), threshold T = 95th percentile of the smoothed burden in normal epithelium (normal_healthy, normal_adjacent, HPV_infected_normal).

Qu's full definition (Qu 2023 Cancer Commun, `docs/literature/notes/PMC10631485.txt` section 2.5, offset about 8,720; PDF p4): "endothelial cells, fibroblasts and smooth muscle cells were used as references to identify somatic CNVs using the R package inferCNV (version 0.8.2). Each cell was scored according to the extent of the CNV signal, defined as the mean of the squared CNV values across the genome. Putative malignant cells were defined as those with a CNV signal > 0.04 and CNV correlation > 0.5." Qu applied it to 17 samples of GSE197461 and GSE208653 (section 2.3, offset about 6,000). My reading agrees with `subagents/dataset_paper_methods.md` finding (1): the text never says what the correlation is computed against, which coefficient, or per what unit. I searched every full text in `docs/literature/notes/` for "correlat" near "CNV"; only this sentence matched.

**Q1 (open, user decides). What is a cell's CNV profile correlated with?** Common to all options: per sample (a "tumor" in Qu is a clinical sample; per sample also keeps node FUD_L1 and primary FUD_T4 apart), Pearson r over all genes of chr1-22 of the signal S that gives the burden, malignant_like = burden_smooth > T AND r > 0.5.
- (a) Mean S of the sample's cells with burden_smooth > T, leaving the cell itself out of the mean. Tradeoff: the profile is the clone, not diluted by normal cells; needs T first, so step 04 makes two passes and stores S per dataset (`interim/cnv/<dataset>.npy`, estimated 5-7 GB, not measured); a sample with one cell above T gives no profile and the cell fails.
- (b) Mean S of all epithelial cells of the sample. Tradeoff: one pass, no stored S; in samples with many normal epithelial cells (HSIL, normals, low-purity tumors) the profile is flat and r is mostly noise.
- (c) Mean S of the top 5% of the sample's epithelial cells by burden (the convention named in `dataset_paper_methods.md` from Puram et al. 2017, which is not a dataset paper and was not read here). Tradeoff: one pass, independent of T; in normal samples the top 5% is noise.
- Recommendation: (a), because it measures agreement with the sample's own copy-number clone and uses no new parameter. None of (a)-(c) has a dataset-paper source.
Implementation for any option: `cnv_correlation(S, groups, in_profile)` returns r per cell (NaN when the profile is undefined or the cell's row is constant); step 04 stores `cnv_corr` in obs. Qu's reference (endothelial, fibroblast, smooth muscle only) differs from ours (all non-epithelial); the user kept the own caller, so the reference stays.

### 3.4 Malignant sub-clusters (D8, U5) - four open questions
Evidence I read in full texts (agrees with `dataset_paper_methods.md` findings (2)-(4) where they overlap):
| Paper (dataset) | Cells clustered | Correction, PCs | Algorithm, resolution | Location |
|---|---|---|---|---|
| Li & Hua 2022 Front Immunol, metastasis (E-MTAB-12305) | all 27,641 epithelial cells, pooled (tumors + nodes) | none named; 30 PCs, 2,000 HVGs, UMI and mito regressed | Louvain; not stated | PDF p3; p5 "We identified seven clusters (Epi 0-6) following the reclustering of 27,641 epithelial cells" |
| Li 2022 Commun Biol (E-MTAB-11948) | all epithelial cells, tumor + NAT, pooled | none named; PCA | FindClusters, "find the optimal cluster resolution"; value not stated | PDF p2 "All epithelial cells were further classified into seven different subclusters"; p9 |
| Liu 2023 Sci Adv (PRJCA008573) | squamous epithelial cells of all 13 samples, pooled | Harmony; 30 PCs; UMI and mito regressed | not named; not stated | PDF p3 "we identified eight epithelial cell subclusters"; p14 |
| Qu 2023 Cancer Commun (GSE197461 + GSE208653) | epithelial cells, pooled | fastMNN "among samples"; 10 PCs | "graph-based"; not stated | PDF p3; p6 "24 epithelial subclusters generated from unsupervised reclustering" |
| Guo 2023 Clin Transl Med (GSE208653) | epithelial cells of 9 samples, pooled | not stated in main text | not stated | PDF p5 "we performed unsupervised clustering and acquired 15 clusters" |
| Li 2023 J Med Virol (S-BSST1035) | 40,894 epithelial cells, SCC + AD, pooled | Harmony re-integration at the epithelial step; 20 PCs | FindClusters, resolution 0.8 | PDF p3 "reintegration, reclustering, and reannotation were performed on epithelial cells ... using the same analysis", "resolution of 0.8"; p6 "Tumor cells exhibited a patient-specific expression pattern" |
| Li 2021 Mol Ther NA (GSE168652) | one patient; tumor cluster 8 sub-clustered | 30 PCs | Louvain | `PMC8099483.txt` offsets about 12,300 and 40,470 |
| Sandoval 2026 (GSE297041) | tumour cells | - | - | card 15 only ("sub-clustering reflects PATIENT identity"); full text not in the repo, so not citable here |
I did not read Chen 2025, Wang 2025 Sci Rep, Xia 2025 or Li 2023 bioRxiv for this point, so the 0.6 and 0.2 resolutions and the "2 of 11 malignant-only" count rest on `dataset_paper_methods.md`, not on my check. I found no disagreement with that file. It also notes two errors I confirm: card 09 cites PMC9780385, which is the metastasis paper (Commun Biol is PMC9649750), and `lihua2022_fimmu_metastasis.pdftxt` holds the premalignant paper.

Fixed by decisions or by all papers (not open): cells pooled across patients (every paper pools); 2,000 HVGs (every paper that states a number); markers by Wilcoxon on cells with BH (D5); untreated tumors and the node only (`condition in {tumor, LN_metastasis}`, U3); batch for any correction = dataset, never sample, because FUD_L1 and FUD_T4 are one patient in one dataset and a sample-level correction would remove the node-vs-primary difference the step exists to measure.

**Q2. Which cells are clustered?**
- (a) Malignant-like cells only (user's 4b wording; 2 papers per `dataset_paper_methods.md`). Tradeoff: clusters describe tumor states directly; depends fully on the C2 call.
- (b) All epithelial cells of all conditions, malignancy read per cluster (9 papers; e.g. Li & Hua 2022 p5, Liu 2023 p3, Qu p6). Tradeoff: matches most papers and shows normal/HSIL states next to tumor states; node-vs-primary then compares clusters that also contain non-malignant cells, and the pool is about twice as large.
- Recommendation: (a), because the user asked for sub-clusters of malignant cells and node vs primary compares malignant states; report the (b) choice of the papers in the methods text.

**Q3. Clustering algorithm.** No dataset paper uses Leiden; Louvain is named in Li & Hua 2022 (p3) and Li 2021, others use Seurat FindClusters (Louvain by default) or "graph-based".
- (a) Louvain (`sc.tl.louvain`, needs the `louvain` package, which is not in `pixi.toml`; check before choosing). Tradeoff: literally what the papers ran; one new dependency.
- (b) Leiden (`sc.tl.leiden`, already used for the atlas). Tradeoff: no new dependency; Leiden refines Louvain and avoids badly connected clusters, but the same resolution gives somewhat different cluster numbers than Louvain, so paper resolutions do not transfer one to one.
- Recommendation: (b) Leiden, with the methods text saying the papers used Louvain; take (a) if the user wants the papers' algorithm literally. The same choice applies to the atlas clustering in step 03.

**Q4. Resolution.** Stated values: 0.8 (Li 2023 J Med Virol p3), 0.6 and 0.2 per `dataset_paper_methods.md` (not checked here); others give none.
- (a) 0.8, the only value I verified in a dataset paper. Tradeoff: one number with one source; more clusters, more patient-specific ones.
- (b) Report 0.2, 0.6, 0.8 and pick the main one after seeing cluster counts and patient shares. Tradeoff: shows stability; the choice of main result becomes post hoc.
- (c) 0.2 (GSE297041 deposit file name). Tradeoff: few broad states; source is a file name, not a methods text.
- Recommendation: (a) as the main result, plus a table of cluster counts at 0.2 and 0.6 as a stability check.

**Q5. Correction and PCs for the malignant subset.**
- (a) Recompute HVGs on the subset, regress total_counts and pct_counts_mt (Li & Hua 2022 p3, Liu 2023 p14, Li 2021), scale, 30 PCs (4 papers), Harmony again with batch = dataset (Li 2023 "reintegration"). Tradeoff: follows the most common paper recipe; regression targets the quality-driven signal that dominated the old NMF run (MP10, 63% of malignant-like cells, atlas report section 5).
- (b) Use the atlas `X_harmony` of these cells without recomputing. Tradeoff: no extra step; the atlas space is dominated by lineage differences, not by tumor states.
- (c) As (a) without regression. Tradeoff: simpler; quality may again drive clusters.
- Recommendation: (a).

Step 06 outputs (for any answer): obs `mal_subcluster` (`not_malignant` for other cells) in `atlas_final.h5ad`; `malignant_cells_per_sample.tsv`; `malignant_subcluster_markers.tsv` (Wilcoxon one-vs-rest, BH); `malignant_subcluster_by_sample.tsv` (cells per sub-cluster and sample, number of patients, largest single-patient share, descriptive); `malignant_subcluster_lineage_scores.tsv` (mean `score_<lineage>` per sub-cluster from step 03, which exposes immune- or stroma-contaminated sub-clusters as Commun Biol C2 shows, p2; this replaces the own-threshold contamination flag of old 19); figures `umap_malignant_subclusters.png` (sub-cluster, dataset, patient, condition), `malignant_subcluster_markers_dotplot.png`. FACS-sorted CESC1-8 are included here (within-malignant states, not lineage composition); the methods text notes that EpCAM sorting may under-sample EpCAM-low states.

### 3.5 Differential expression (D5)
Wilcoxon on cells with BH everywhere (`sc.tl.rank_genes_groups(method="wilcoxon", corr_method="benjamini-hochberg")`; BH is already the default in scanpy 1.12.5 of the pixi env, checked). No pseudobulk, no DESeq2, no mixed model, no pseudo-replicates. Tests: (1) node FUD_L1 vs primary FUD_T4 malignant-like cells (step 07); (2) tumor vs adjacent epithelium (step 07, O7); (3) sub-cluster markers (step 06). scCODA stays (steps 07, 08).

### 3.6 Composition (D9) and treated samples (U3)
Check of the current code: scCODA (old 06 D, old 10 A2) uses only FUD_P1-3 and G168652_P1 with conditions tumor and normal_adjacent, so no PRJCA008573 sample and no treated sample enters; this already honours D9 and U3. Not honoured: composition figures (old 06 A, old 09) and the patient comparison (old 23 l.153-157) use every sample. Liu 2023 FACS-sorted all 13 samples, not only CESC1-8: "we subjected the samples to fluorescence-activated cell sorting (FACS) ... to enrich immune (CD45+), endothelial (CD45-CD31+), epithelial (CD45-EpCAM+), or fibroblastic (CD45-EpCAM-CD31-) cells before scRNA-seq" (`PMC9882988.txt` offset about 4,460; PDF p14 Methods). samples.tsv marks only CESC1-8 in `note` and has `input = whole_cell` for all 13 (O5).
U3 rule for the implementer: every test input is built from `condition` in an explicit list that never contains `tumor_treated`: step 05 AUCs (tumor side `condition == "tumor"`), step 06 cells, step 07 Wilcoxon and scCODA, step 08, step 09. Descriptive tables and figures may show `tumor_treated` as its own category.

### 3.7 `config/reference_programs/wang2025_NCCG_46.txt` (D2) - open item, not decided
It holds 46 gene symbols, the nuclear-cytoplasmic consistent genes of Wang J et al., Sci Rep 2025;15:42703 (card 10; full text `docs/literature/notes/wang2025_scirep.pdftxt`). It was added in commit ebf237e, and no script or module reads it (grep over scripts/ and src/). Wang 2025 produced no new data and has no row in `metadata/sources.tsv`. It re-analysed GSE208653, GSE197461, GSE168652 (all in the atlas) and SCP1950 (removed 2026-12-09); the NCCG list is the overlap of scRNA and SCP1950 snRNA results, so it depends on the removed dataset. Related open item O8: the arm-level signature of step 05 takes 3q and 18 gains and 3p, 5, 13 losses from Li 2022 Commun Biol (PDF p2, "subcluster C1, C2, C3, and C4 exhibited copy number gains in chromosome 3q and 18, whereas they showed copy number loss in chromosome 3p, 5, and 13"), but the 1q gain comes only from Wang 2025 (old 11 docstrings; `wang2025_scirep.pdftxt` line 317 "1q, 3q, and 18q").

## 4. Effects on the reports (`docs/report/`)

Every number in `atlas_report.tex` changes with the rerun. Section by section (figure fate in brackets):
- Summary: rewrite all bullets (integration, mapping, Fan recall, NMF programs, SCP1950 limitation go).
- 1 Data and QC: thresholds (200 genes, 200 UMI, 20% mito, no cap); SCP1950 paragraph, SCP1950 row of the dataset table and the SCP1950 barcode error go; add GSE236738, GSE297041, CESC1-8, lab patient (O1). [qc_overview.png regenerated]
- 2 Integration: rewrite for Harmony only; scIB table, scANVI rationale and limitations go. [scib_table.png removed; umap_before_pca.png regenerated, caption without SCP1950; umap_after_scanvi.png -> umap_after_harmony.png]
- 3 Cell types: SCP1950 agreement (73.6%) and Fan label transfer (92.3%) go. [marker_dotplot_lineage.png, umap_atlas_overview.png (no scANVI panel), lineage_composition_by_sample.png (whole-cell samples only), umap_by_patient.png (Harmony) regenerated]
- 4 Tumor-cell calling: method adds Qu's criterion; "infercnvpy failed on pandas 3" sentence replaced by "own implementation" without the reason, or keep the reason (writing choice). Cross-checks: normal-epithelium reference, consensus and Fan data go; arm signature stays (O8); SCP1950 limitation goes. [umap_lineage_malignant.png regenerated; cnv_burden_validation.png right panel becomes the r histogram; cnv_heatmap_by_sample.png with G208653_SCC_4 instead of SCP1950_CCI_2]
- 5 Tumor programs: replaced by "Malignant sub-clusters". [program_jaccard_heatmap.png, program_usage_ours.png, program_usage_fan.png and table mpvar removed; umap_malignant_subclusters.png, malignant_subcluster_markers_dotplot.png new]
- 6 Metastasis: neighbours in Harmony space; Fan MP6 bullet -> sub-cluster shares; pseudo-replicate and stress-gene results go. [umap_metastasis_highlight.png regenerated; metastasis_L1_neighbours.png third panel = sub-cluster; metastasis_program_usage.png -> metastasis_subcluster_usage.png]
- 7 Precancer: pseudobulk, LOPO pseudobulk and mixed model go; tumor vs adjacent by Wilcoxon; scCODA stays. [precancer_program_heatmap.png removed; pseudobulk_volcano_epithelium.png -> volcano_epithelium_tumor_vs_adjacent.png; precancer_progression_epithelium.png regenerated]
- 8 Mapping new samples: removed. [umap_mapping_test_GSE197461.png removed]
- 9 Additional checks: Fan label transfer, contamination, v3 programs, cNMF removed; tumor sample confidence rebuilt from step 05 tables.
- 10 Limitations: rewrite (no CopyKAT/SCEVAN line; Harmony only; no benchmark).
- `sec_methods.tex`: rewrite every bullet except "Samples"; step references "scripts/00-22" -> "00-11b"; no GPU.
- Reproducibility paragraph: new script range, CPU only.
- `tables/scib_results.tsv`: obsolete (no benchmark); trash when the report is rebuilt.
- `patient_WNX004_report.tex`: Approach, "Position on the atlas map", "Distance" (OOD) and "Programs" sections depend on scArches, scANVI and NMF and must be rewritten; QC, composition, neighbours (now Harmony), CNV and SPP1 sections keep their structure. [patient_WNX004_umap.png, _neighbours.png, _composition.png regenerated by step 11]

## 5. Pre-existing problems (list only, unless marked "fixed in 2.x")

- P1. Old 02 globs every `*.h5ad` in `interim/qc/`, so leftover SCP1950 files would enter the atlas (fixed in 2.1, new 03 reads the list from samples.tsv).
- P2. Old 01b crashes without `*_rerun` QC files and lets stale ones override fresh rows (fixed in 2.1, new 02).
- P3. Old 03 skips the benchmark when `scib_results.tsv` exists, which is why 03b exists (moot: both trashed).
- P4. `scripts/validate_metadata.py` crashes: `KeyError: 'dataset_id'` (ran it in the pixi env); samples.tsv has `dataset`, and sources.tsv `dataset_id` differs for E-MTAB-12305 and S-BSST1035 (`EMTAB12305`, `SBSST1035`).
- P5. `qc.call_doublets` skips Scrublet for samples under 500 cells and swallows any Scrublet exception into `uns`, so doublets can stay without a visible error.
- P6. `params.yaml` `qc.min_cells_per_gene` and `qc.min_cells_per_sample` are read by no step (grep).
- P7. `cnv_burden(..., **_)` silently ignores the `n_jobs=12` that old 04 passes (fixed in 2.1 by dropping the argument).
- P8. Normal epithelium for T includes G168652_N (62 epithelial cells, card 20) and PRJCA008573 NC1-3 (ectocervix of endometrial-cancer patients, card 03).
- P9. Card 09 cites PMC9780385 (metastasis paper) and its 2026-11-26 update describes the metastasis paper; Commun Biol is PMC9649750. `lihua2022_fimmu_metastasis.pdftxt` holds the premalignant paper (doi 10.3389/fimmu.2022.897366).
- P10. Old 09 hard-codes "7 datasets, 44 samples, 347,281 cells" in the schematic (fixed in 2.1, new 10 reads counts from data).
- P11. `pixi.toml` pins `infercnvpy = "*"` and other packages that no step will use; `statsmodels` (old 10 B) and `louvain` (if Q3 a) are not declared; no pytest in either env.
- P12. `workflow/Snakefile` still describes the old pipeline (GPU integrate, 05_programs, mapping_test, pseudobulk target).
- P13. `sources.tsv` says Guo 2023 methods are missing; per `dataset_paper_methods.md` they are in the supplement (p26).

## 6. Open design choices and settled small choices

### 6.1 Open (change results; user decides)
- O1. Lab patient in the atlas build. (A) Patient is a row of samples.tsv (dataset `LAB_BD_Rhapsody`, condition `unknown`) and goes through steps 01-04 like every sample: same QC, same Harmony space as its own batch, lineage by the atlas clusters, CNV with its own reference and the atlas T. Tradeoff: simplest code, patient handled exactly like atlas samples; atlas clusters and HVGs change slightly with the patient, and each new patient needs a rerun of 03-11. (B) Atlas built without the patient; step 11 reruns PCA + Harmony on atlas + patient. Tradeoff: atlas numbers stay fixed when patients are added; a second clustering whose labels differ from the atlas. Recommendation: A; B wins if the PI expects more lab patients soon. A also needs a row in `metadata/sources.tsv` (lab-internal dataset).
- O2 = Q1 (3.3), O3 = Q2-Q5 (3.4).
- O4. Atlas PCs and clustering resolution. (a) 30 PCs (4 dataset papers) and resolution 0.8 (Li 2023). (b) Keep 50 PCs and 1.0 (current, no paper source). Tradeoff: (a) follows the rule "criteria from dataset papers"; lineage is a majority vote per cluster, so the effect on lineages is small either way. Recommendation: (a).
- O5. FACS-sorted scope. (a) All 13 PRJCA008573 samples get `input = FACS_sorted` (Liu 2023 sorted all, 3.6). (b) Only CESC1-8 (current samples.tsv note). Recommendation: (a); it changes samples.tsv, which the user approved as final, so it needs the user's yes.
- O6. Significance rule for Wilcoxon gene lists. (a) BH-adjusted p < 0.05 only (current). (b) |log2FC| > 0.5 and BH FDR < 0.01 (Li 2023 J Med Virol PDF p3, "Significant DEGs were defined as |log2(fold change)|>0.50 and a false discovery rate < 0.01"). (c) |log2FC| > 0.5 and adjusted p < 0.05 (Liu 2023 PDF p15, used for GO). Tradeoff: cell-level tests call thousands of genes at (a) (old run: 6,354 of 16,090 node-vs-primary genes); (b) is the strictest paper rule and uses BH like the user's choice. Recommendation: (b); report full tables either way.
- O7. Tumor vs adjacent design (step 07 D). (a) All epithelial cells, tumor vs normal_adjacent, the four paired patients pooled (current design, Wilcoxon instead of pseudobulk). (b) Malignant-like tumor cells vs adjacent epithelium. (c) Malignant vs non-malignant epithelium within tumors (Qu 2023 section 2.6). Recommendation: (a), the smallest change to the report's comparison; (c) wins if the user wants a design taken from a dataset paper.
- O8. 1q gain in the arm signature (Wang 2025 only, 3.7). (a) Drop 1q; arms from Li 2022 Commun Biol only. (b) Keep 1q. Not decided here, as the brief asks; it goes with the NCCG file question (3.7).

### 6.2 Settled small choices (one line each)
- New script names and numbers as in 1.1; `git mv` for renames; gaps removed.
- obs names: `X_harmony`, `mal_subcluster`, `cnv_corr`; `epi_class` values `malignant_like`, `cnv_high_uncorrelated`, `cnv_low`, `non_epithelial`.
- kNN k = 15 for atlas and subset (scanpy default; no paper states k).
- `doublet_expected_rate` stays 0.06 (no paper states a rate).
- Purity table keeps counts and ratio, drops the own cutoffs 100 and 10.
- CNV heatmap sample `SCP1950_CCI_2` -> `G208653_SCC_4`.
- New 09 column `p_adj_bh`.
- Stored CNV signal in `data/interim/cnv/` (only needed under Q1 a).
- Stress-gene removal of old 19 is not carried over (own gene list; old result unchanged without it, report section 6).
- Two small tests (2.3); no other tests.

## 7. Rough size

| Group | Files | Lines changed (estimate) |
|---|---|---|
| Scripts edited/renamed | 12 + README | about 430 (largest: 03 ~45, 04 ~50, 07 ~60, 08 -115, 11 -120, README ~45) |
| New script 06 | 1 | ~90 |
| src edited | 9 | about 150 |
| Tests new | 2 | ~35 |
| config | 2 edited | ~25 |
| Trashed | 23 files: 18 scripts (03, 03b, 05, 07, 08, 11_validate, 12-15, 17-22 incl. 19b, 21b), 3 src (benchmark, mapping, programs), 1 test, + fan csv | about 1,080 lines leave the pipeline |

Net: the pipeline goes from about 3,080 to about 1,900 lines of Python.

## 8. Not determined or not verified
- Q1-Q5, O1, O4-O8 need the user's answers before the owner session implements 03, 04, 06, 07.
- Harmony run time and memory on about 500,000 cells; size of the stored CNV signal (Q1 a).
- Whether the `louvain` package installs in the pixi env (only if Q3 a).
- Chen 2025, Wang 2025, Xia 2025, Sandoval 2026 and Li 2023 bioRxiv sub-clustering details were not read by me; Sandoval's full text is not in the repo.
- Treated-cohorts open items T-a/T-b and N-a/N-c (`agent_notes/tasks/2026-11-27_treated_cohorts/STATE.md`, task STATE "Assumptions"): N-a used Fan donors (now excluded by D2); N-c meant mapping HCL cervix as a query, which scArches removal turns into "integrate as its own batch" or drop. Not decided here.
- No code was run except the checks named in the text (validate_metadata.py crash, `between(200, None)`, scanpy BH default, greps).
