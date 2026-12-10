# Refactor worker log: sbatch jobs (2026-12-09)

Brief: `subagents/refactor_brief.md`. Code installed at `/l/users/sevinch.zoda/schub/projects/cervical-atlas/code/` (rsync of scripts/ src/ config/ metadata/ tests/). Logs: `<project>/logs/rerun_20261209/<job name>_<job id>.out`. Twin outputs: `<project>/work/twin/`.

Twin submissions use `ATLAS_PARAMS=config/params_twin.yaml`, `--kill-on-invalid-dep=yes`, and 4 CPU / 32 GB / 1 h unless stated.

| Job id | Name | Script | Purpose | Result |
|---|---|---|---|---|
| 362082 | twin00 | 00_sample_table.sbatch | sample table (1 CPU, 2 GB) | COMPLETED: 74 samples written |
| 362083 | twin01_E-MTAB-12305 | 01_qc.sbatch | QC, twin subsample | COMPLETED: 10 samples, 100,925 of 117,281 cells pass QC (before twin subsample) |
| 362084 | twin01_GSE236738 | 01_qc.sbatch | QC, twin subsample | COMPLETED: 6 samples, 40,783 of 48,072 cells pass QC |
| 362085 | twin01_LAB_WNX004 | 01_qc.sbatch | QC, twin subsample | COMPLETED, but barcodes were read as integers (BD Rhapsody), which broke step 03; rerun as 362102 |
| 362086 | twin01_PRJCA008573 | 01_qc.sbatch | QC, twin subsample | COMPLETED: 13 samples, 89,892 of 90,984 cells pass QC |
| 362087 | twin02 | 02_qc_figures.sbatch | merge QC tables (2 CPU, 8 GB) | COMPLETED: 238,343 of 263,847 cells pass QC over 30 samples |
| 362088 | twin03 | 03_integrate.sbatch | Harmony, UMAP, Louvain | FAILED at the h5ad write: obs 'barcode' mixed int (lab patient) and str. Harmony, UMAP, Louvain ran. Fix: io._mtx reads barcodes as str |
| 362089 | twin04cnv_E-MTAB-12305 | 04_cnv.sbatch | CNV per dataset | CANCELLED (dependency 362088 failed) |
| 362090 | twin04cnv_GSE236738 | 04_cnv.sbatch | CNV per dataset | CANCELLED (dependency 362088 failed) |
| 362091 | twin04cnv_LAB_WNX004 | 04_cnv.sbatch | CNV per dataset | CANCELLED (dependency 362088 failed) |
| 362092 | twin04cnv_PRJCA008573 | 04_cnv.sbatch | CNV per dataset | CANCELLED (dependency 362088 failed) |
| 362093 | twin04merge | 04_merge.sbatch | threshold, Qu correlation, epi_class | CANCELLED (dependency 362088 failed) |
| 362094 | twin05 | 05_tumor_call_checks.sbatch | arm signature, purity | CANCELLED (dependency 362088 failed) |
| 362095 | twin06 | 06_epithelial_subclusters.sbatch | epithelial sub-clusters | CANCELLED (dependency 362088 failed) |
| 362102 | twin01_LAB_WNX004 | 01_qc.sbatch | QC of the lab patient after the barcode fix | COMPLETED: 6,743 of 7,510 cells pass QC, 1,500 kept |
| 362103 | twin02 | 02_qc_figures.sbatch | merge QC tables (2 CPU, 8 GB) | COMPLETED: 238,343 of 263,847 cells pass QC over 30 samples |
| 362104 | twin03 | 03_integrate.sbatch | Harmony, UMAP, Louvain | COMPLETED: 45,000 cells x 16,809 genes, Harmony converged after 8 iterations, 28 Louvain clusters |
| 362105 | twin04cnv_E-MTAB-12305 | 04_cnv.sbatch | CNV per dataset | COMPLETED: signal 5,506 cells x 13,204 genes |
| 362106 | twin04cnv_GSE236738 | 04_cnv.sbatch | CNV per dataset | COMPLETED: signal 1,311 x 12,557 |
| 362107 | twin04cnv_LAB_WNX004 | 04_cnv.sbatch | CNV per dataset | COMPLETED: signal 56 x 11,762 |
| 362108 | twin04cnv_PRJCA008573 | 04_cnv.sbatch | CNV per dataset | COMPLETED: signal 7,681 x 13,234 |
| 362109 | twin04merge | 04_merge.sbatch | threshold, Qu correlation, epi_class | COMPLETED: T = 0.00905 from 1,778 normal epithelial cells; 10,140 malignant_like, 3,832 cnv_low, 582 cnv_high_uncorrelated; no GSE297041 in the twin, so no author-cluster check |
| 362110 | twin05 | 05_tumor_call_checks.sbatch | arm signature, purity | COMPLETED: signature AUC malignant vs normal 0.992 (E-MTAB-12305), 0.941 (PRJCA008573) |
| 362111 | twin06 | 06_epithelial_subclusters.sbatch | epithelial sub-clusters | COMPLETED: 14 / 18 / 21 clusters at 0.2 / 0.6 / 0.8 |
| 362127 | twin07 | 07_metastasis_precancer.sbatch | composition, node vs primary, within-tumour Wilcoxon, scCODA | COMPLETED: node vs primary 1,550 of 16,809 genes significant; malignant vs non-malignant 7,847 significant (9,312 vs 794 cells, 15 samples) |
| 362128 | twin08 | 08_robust_stats.sbatch | scCODA leave-one-patient-out | COMPLETED: 4 runs (FUD_P1-3) |
| 362129 | twin09 | 09_stats_checks.sbatch | top genes, epithelial cells per sample (2 CPU, 16 GB) | COMPLETED |
| 362130 | twin10 | 10_extra_figures.sbatch | schematic, before/after UMAP, composition, CNV heatmaps | COMPLETED |
| 362131 | twin11 | 11_lab_patient.sbatch | lab patient aggregates | COMPLETED; summary listed empty epi_class categories, fixed, rerun as 362141 |
| 362132 | twin11b | 11b_lab_patient_checks.sbatch | lab patient checks | COMPLETED: SPP1 myeloid level rank 1 of 22 |
| 362141 | twin11 | 11_lab_patient.sbatch | rerun after the summary fix | COMPLETED: 56 epithelial cells, 50 malignant_like, 6 cnv_high_uncorrelated |
| 362143 | check_gse297041_loader | sbatch --wrap (2 CPU, 16 GB, full config, reads only) | load one GSE297041 sample to test obs author_cluster (GSE297041 is not in the twin) | COMPLETED: G297041_CE321_onRT2, 1,155 cells, author_cluster filled (e.g. '3': 339), barcodes str |

Twin result: every step 00-11b completed (last code commit f121244). No file under data/ or results/ changed during the twin (find -newer, 21:00). Twin folder: 6.0 GB.

## Statistics-review fixes (commit 4dd6f94), twin steps 06-11b from `<project>/code_fix/`

`code/` was busy with the full run (362202-362212), so these jobs ran from `code_fix/` with `sbatch --wrap` (same commands as the sbatch files), `ATLAS_PARAMS=config/params_twin.yaml`, 4 CPU / 32 GB / 1 h unless stated.

| Job id | Name | Purpose | Result |
|---|---|---|---|
| 362231 | fix_twin06 | sub-clusters, markers on untreated non-patient cells | COMPLETED: 14 / 18 / 21 clusters (unchanged); markers tested on 13,803 of 14,554 cells; significant rows 9,801 / 11,915 / 13,972 (were 67,592 / 82,299 / 92,683) |
| 362232 | fix_twin07 | Seurat-scale DE, depth check, scCODA | COMPLETED: node vs primary 288 significant (134 up, 154 down; thinned to 13,161 counts: 129 / 141; 228 in both); within tumour 190 (96 / 94; thinned to 2,870 counts, non-malignant median: 330 / 239; 163 in both); max abs Seurat log2FC of significant genes 3.92 and 5.97; scCODA reference T_NK, credible at 0.05: smooth_muscle_pericyte |
| 362233 | fix_twin08 | scCODA leave-one-patient-out with fixed reference | COMPLETED: reference T_NK in all 4 runs; pertpy warned of a low acceptance rate (0.46) in one leave-one-out run |
| 362234 | fix_twin09 | top genes (2 CPU, 16 GB) | COMPLETED: 288 significant; top up IGLC2 (log2FC 3.92, nonepithelial_marker) |
| 362235 | fix_twin10 | figures | COMPLETED |
| 362236 | fix_twin11 | lab patient | COMPLETED |
| 362237 | fix_twin11b | arm baseline, SPP1 ratio | COMPLETED: baseline 844 PRJCA008573 normal epithelial cells, 119 myeloid reference cells; patient SPP1 T_NK/myeloid ratio 0.288, atlas 0.000-0.128 (median 0.010, 21 samples) |
