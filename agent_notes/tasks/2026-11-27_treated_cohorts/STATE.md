# STATE — 2026-11-27_treated_cohorts (load GSE297041 + GSE236738, rerun atlas)
Status: running (started 2026-11-27 10:08 Dubai). User asked "load the treated cohorts"; agreed: add untreated samples as tumors, flag treated ones, rerun integration + downstream; every atlas number changes.

Done:
- GEO metadata read (c0448): GSE297041 = 18 GSMs, 10 patients (321-332), 9 pre-RT (321 has none) + 9 on-RT#1/#2; one Seurat .rds. GSE236738 = 3 patients x (TN, CCRT); RAW.tar of 10x mtx (GSMxxx_NAME.matrix.mtx.gz).
- Downloads with sha256 (c0449/c0451): data/raw/GSE297041/GSE297041_CESC_18_scRNA_rmdoublet_0.2_cluster_ident_without_anchor.rds (3.29 GB, sha 81e8a186...), data/raw/GSE236738/GSE236738_RAW.tar (318.7 MB, sha eb60ccbe...).
- scripts/00_build_sample_table.py: GSE236738 rows added (G236738_P{1,2,3}_{TN,CCRT}, loader mtx_gsm_dot, chemistry 10x_unspecified, CCRT rows treatment=CCRT naive=no). Local metadata/samples.tsv regenerated (54 rows; diff = only the 6 new rows); cluster code/metadata/samples.tsv appended, sha 4e1f4459 matches repo (c0457).

- GSE236738 QC done (c0460): 6 samples, 38,233 cells after QC (P1 TN 5,631 / CCRT 6,443; P2 TN 7,228 / CCRT 5,640; P3 TN 5,779 / CCRT 7,512). Copies: data/interim/qc_metrics_GSE236738.parquet, results/tables/qc_summary_GSE236738.tsv.
- GSE297041 converted (c0454): sc-hub data/GSE297041/data.h5ad, 81,420 cells x 33,751 genes, raw integer counts; obs sampleID_v2 (CE321_3..CE332_1), category preRT/onRT1/onRT2, caseID. 9 preRT, 4 onRT1, 5 onRT2 (c0461). Symlink data/raw/GSE297041/GSE297041.h5ad.
- New loader h5ad_subset in src/cervatlas/io.py; 18 GSE297041 rows in 00_build_sample_table.py (treatment CRT_onRT1/2, naive=no for on-treatment). samples.tsv now 72 rows. Cluster io.py (5c3270ba) and samples.tsv (fa99832d) verified identical to repo (c0463).

- c0464: GSE297041 QC done, 18 samples, 64,653 cells kept (c0469 sum; confirmed by 01b total in c0478) (CE322_onRT1 only 126 cells; min_cells_per_sample in params.yaml is never enforced by any step, so it stays; it is a treated sample anyway).
- User 2026-11-27: load all 24 (12 untreated + 12 treated) and rerun; routine steps need no permission.
- Design: treated samples get condition "tumor_treated" (00_build_sample_table.py), so every existing condition=="tumor" selection (05, 06, 10, 12, 13, 16, 19, 19b, 22) stays treatment-naive with no per-step filter; "tumor_treated" added to the condition order lists of 04, 06, 09.
- Cluster/repo drift found and merged (c0471-c0474): cluster had figure fixes in 06 (title fontsize) and 09 (legend layout); repo had comments + integrate.py assert + 06 T4 guard. Merged version installed on the cluster with a patch; 10 files hash-identical. Old cluster code backed up in work/code_backup_20261127/.
- Old atlas snapshot (in job c0476): data/processed/pretreated_20261124/ (models, atlas_*.h5ad), results_pretreated_20261124/.

Results so far:
- Stage 1 (c0476) done 13:18: 02-07 all ran. 68 samples, 450,167 cells x 16,088 genes. scIB total scANVI 0.605 (was 0.583), Harmony 0.613 (0.595), scVI 0.591 (0.584). SCP1950 tumour-call AUC 0.064 (unchanged). Mapping test GSE197461 98.1% (98.0%). Malignant-like: tumor 99,329 (80,240), tumor_treated 6,215, LN 1,759 (1,477) (c0486).
- Stage 3 (c0481) done 14:02: 15, 21, 21b, 20, 14.
- Stage 2 (c0480) ran 08, 09, 11_tumor_call_checks, then stopped: 11_validate_cna_signature.py was never on the cluster. Fixed: script installed (sha 70563fbc), and its output renamed to cna_signature_validation_by_dataset.tsv because it collided with the step 11 table of the same name (commit 518ece9).

- 2026-11-27 16:20: atlas report text edited (intro removed, third person, limitation, 12,292->16,090), PDF rebuilt locally from the PRE-treated figures (view/atlas_figs_pretreated; qc_overview redrawn from the 44-sample tables, c0494; composition figure redrawn with fixed legend, c0496) and committed (12b88a9). Step 09 legend bug fixed in repo and cluster (sha 2e8f35a2): stage 2 ran 09 BEFORE the fix, so rerun 09 on the new atlas. Literature PDF untracked + gitignored.
- Snapshot gotcha: results_pretreated_20261124 was copied AFTER 01b, so its qc_overview.png / qc_summary_all.tsv are the new 68-sample versions.

- 16:35 atlas report fully rewritten (summary first, master-student style; user rule saved in memory feedback-report-writing-style) on the OLD 44-sample numbers; pushed 06cb592, 685efbd. Literature report .tex and .pdf untracked (local only).
- 16:50 user: "push changes to atlas" (= put the 68-sample rerun into the atlas report) and "patient experiments and report should be updated and rewritten like the main atlas".
- Patient follow-up checks (old cells c0439-c0446) are now a script: scripts/23b_lab_patient_checks.py (sha 0444bab8); step 23 fixed for tumor_treated (sha 95bdcf5c). Both installed on cluster, hash-checked. NOT yet committed in git.

Running (gpu partition, sequential):
- c0484 job 337426: stage 2b, at 22_cnmf_more_tumours (12,13,16,10,19,19b done; LOPO FUD_P1/P2 fail = expected).
- c0490 job 337435: 11_validate_cna_signature (writes cna_signature_validation_by_dataset.tsv).
- c0499 job 337715: snapshot old lab_patient -> pretreated_20261124/lab_patient, then 09 (legend fix), 23, 23b. Log ends 'patient done'.

Next (after compact):
1. Check logs of 337426, 337435, 337715 (grep '=====\|Traceback').
2. Commit scripts/23_lab_patient.py + scripts/23b_lab_patient_checks.py.
3. Collect NEW numbers from results/tables (qc_summary_all, scib_results, epithelial_class_by_condition, annotation_validation, mapping_test, meta_programs, step 10/16/19/22 tables, patient_WNX004_*) and compare with results_pretreated_20261124/tables.
4. Copy all report figures from results/figures to view/atlas_figs_new + patient figures to view/patient_WNX004, rsync, rebuild atlas_report.tex with new numbers (keep the new short structure; add treated-cohort section: tumor_treated kept out of untreated comparisons), and rewrite patient_WNX004_report.tex in the same style (Summary first, Result/Limitations per section, third person, no invented numbers). Build with latex-report build.sh, check pages, copy PDFs to docs/report/pdf, commit, push.
Gotchas: %%slurm --gpus --cpus --mem --time --partition --bash; gpu max 8h; rsync only view/ root; build_reports.sh copies the newest ~/Desktop/cervical_report_new/atlas_report_build/atlas_report.pdf.
