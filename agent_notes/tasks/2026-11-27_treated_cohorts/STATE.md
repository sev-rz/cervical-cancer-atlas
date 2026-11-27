# STATE — 2026-11-27_treated_cohorts (load GSE297041 + GSE236738, rerun atlas)
Status: running (started 2026-11-27 10:08 Dubai). User asked "load the treated cohorts"; agreed: add untreated samples as tumors, flag treated ones, rerun integration + downstream; every atlas number changes.

Done:
- GEO metadata read (c0448): GSE297041 = 18 GSMs, 10 patients (321-332), 9 pre-RT (321 has none) + 9 on-RT#1/#2; one Seurat .rds. GSE236738 = 3 patients x (TN, CCRT); RAW.tar of 10x mtx (GSMxxx_NAME.matrix.mtx.gz).
- Downloads with sha256 (c0449/c0451): data/raw/GSE297041/GSE297041_CESC_18_scRNA_rmdoublet_0.2_cluster_ident_without_anchor.rds (3.29 GB, sha 81e8a186...), data/raw/GSE236738/GSE236738_RAW.tar (318.7 MB, sha eb60ccbe...).
- scripts/00_build_sample_table.py: GSE236738 rows added (G236738_P{1,2,3}_{TN,CCRT}, loader mtx_gsm_dot, chemistry 10x_unspecified, CCRT rows treatment=CCRT naive=no). Local metadata/samples.tsv regenerated (54 rows; diff = only the 6 new rows); cluster code/metadata/samples.tsv appended, sha 4e1f4459 matches repo (c0457).

- GSE236738 QC done (c0460): 6 samples, 38,233 cells after QC (P1 TN 5,631 / CCRT 6,443; P2 TN 7,228 / CCRT 5,640; P3 TN 5,779 / CCRT 7,512). Copies: data/interim/qc_metrics_GSE236738.parquet, results/tables/qc_summary_GSE236738.tsv.
- GSE297041 converted (c0454): sc-hub data/GSE297041/data.h5ad, 81,420 cells x 33,751 genes, raw integer counts; obs sampleID_v2 (CE321_3..CE332_1), category preRT/onRT1/onRT2, caseID. 9 preRT, 4 onRT1, 5 onRT2 (c0461). Symlink data/raw/GSE297041/GSE297041.h5ad.
- New loader h5ad_subset in src/cervatlas/io.py; 18 GSE297041 rows in 00_build_sample_table.py (treatment CRT_onRT1/2, naive=no for on-treatment). samples.tsv now 72 rows. Cluster io.py (5c3270ba) and samples.tsv (fa99832d) verified identical to repo (c0463).

Running:
- c0464 (job 335734): step 01 QC of the 18 GSE297041 samples; copies metrics to qc_metrics_GSE297041.parquet / qc_summary_GSE297041.tsv.

Next (after compact):
1. Read c0464 result; check CE322_onRT1 (150 cells) vs min_cells_per_sample 300.
2. Merge metrics: step 01b reads qc_metrics.parquet + qc_metrics_rerun.parquet only -> concat the GSE236738/GSE297041 copies (or extend 01b) so QC figures include all 72 samples.
3. Rerun step 02 integrate (GPU; batch=dataset -> 2 new batches), 03b benchmark, 04..16 (+ step 20/21/22 if needed) with the c0416 job pattern. Check which steps filter naive=='yes' (06, 10, 16) so treated samples stay out of untreated comparisons; add a filter where missing.
4. Rerun step 23 (patient) against the new reference? Decide after; patient report numbers would change.
5. Report: update atlas_report numbers; fix the scope sentence about treated samples; rebuild via cluster + pull; commit.
Gotchas: %%slurm options --gpus --cpus --mem --time --partition --bash; gpu partition budget 16 CPU/90 GB; node-local /tmp not shared; set TMPDIR to work/tmp for R; parallel QC on one shared tar races (pre-extract first).
