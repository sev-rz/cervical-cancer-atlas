# STATE: 2026-11-23_01-05_cervical_atlas

Status: M1-M3 done. All steps 00-07 ran; report compiled on the cluster (report/atlas_report.pdf, 16 pages). Remaining: scCODA done, GSE297041/GSE236738 loading, independent validation of tumor calls.

## Key docs
- agent_notes/tasks/2026-11-23_01-05_cervical_atlas/PLAN.md
- metadata/sources.tsv (datasets, access, duplicates)
- docs/literature/latex/atlas_pipelines_and_plan.pdf (pipelines of papers, plan)
- config/reference_programs/fan2023_nmf_mp.csv

## Environment
- Cluster project: cervical-atlas (sc-hub). Data root /l/users/sevinch.zoda/schub/projects/cervical-atlas/data/raw/
- Cluster packages installed and verified (scanpy 1.12.4, scvi-tools 1.5.1, scib-metrics, harmonypy, scanorama, scrublet, bbknn, celltypist, decoupler, pydeseq2, pertpy, infercnvpy, cnmf). No GPU in workbench (CPU node); GPU jobs via `%%slurm --partition gpu --gpus 1`.
- Slots: 2 ws-ia (magic-shell + workbench); `stop("workbench")` frees one.

## Milestones
- M1 (done): package src/cervatlas, metadata/samples.tsv (48 rows, 44 included; GSE171894 excluded: normalized values only), QC for 44 samples.
  Fixes made: AD1-3 read from authors csv; PRJCA008573 CIN tables store cells in rows (orientation auto-detect); retry for Lustre EFAULT.
  Findings: SCP1950 median mito ~0.1% (consistent with nuclei); PRJCA008573 NC3 median mito 0.
- M2 (running): scVI+scANVI trained (60+25 epochs, ~5.6 s/epoch on RTX 5000 Ada), models saved. First run crashed writing h5ad to Lustre (EFAULT "Bad address"): added safe_write_h5ad retries and model reuse; rerun job 315890.
- Code written, not yet run: 03 benchmark/UMAP, 04 annotation + inferCNV, 05 programs, 06 metastasis/precancer/stats, 07 mapping test, workflow/Snakefile.

## Results so far
- QC: 44 samples, 411,421 cells raw -> 352,375 after QC; 11,352 genes shared by all samples.
- Integration (batch = dataset, 2000 HVG): scIB total scores PCA 0.499, Harmony 0.581, Scanorama 0.482, scVI 0.577, scANVI 0.593 (best bio conservation 0.682; Harmony best batch removal 0.486). Caveat: scANVI trained on the same marker labels used for scoring.
- Lustre: large direct h5ad writes fail with EFAULT; safe_write_h5ad now writes to node-local disk, copies, then replaces. A failed write deleted atlas_integrated.h5ad once; regenerating (job 315961 = steps 02+03).
- Cluster has pdflatex; report is compiled there (figures live on Lustre).

## Running jobs
- Slurm 315806 (gpu partition): downloading GSE297041 (3.3 GB .rds) and GSE236738 (RAW.tar).

## Next steps
1. Wait for user approval of PLAN.md.
2. Create branch task/cervical_atlas; build samples.tsv.
3. Package src/cervatlas + notebooks 01-03 (load/QC).

## Pending / open
- Access applications by the user: HRA001742, HRA007492, HRA004971; Zhang 2023 accession unknown (subHRA005765 only).
- Tumors of PRJCA008573 missing on OMIX server.
- SCP1950: nuclei vs whole cells to verify.
- pixi install on the Mac failed (ulimit -n); run `ulimit -n 10240` first.

## Skill adaptation
autoresearch skill installed to ~/.claude/skills/autoresearch (passive files only). No hooks, no mars_* agents, no Telegram, settings.json untouched.

## M3 results (2026-11-23)
- SCP1950 uses authors' labels for scANVI (marker agreement 0.325). scIB: scANVI 0.584, Harmony 0.570, scVI 0.565, Scanorama 0.478, PCA 0.472.
- infercnvpy crashed (pandas 3); own numpy inferCNV. Threshold 0.0194; SCP1950 validation AUC 0.42 (fails; only 165 author-malignant cells).
- Mapping test GSE197461: 96.6% lineage accuracy (marker labels).
- Outputs on Lustre: data/processed/atlas_final.h5ad, results/{tables,figures}, report/atlas_report.pdf.

## Assumptions (made off-hours)
- Fan MP6 dominance and weak SCP1950 validation are reported as limitations, not tuned away.
- scCODA: numpyro installed (env build 20261122-234412), step 06 rerun.

## Assumptions (made off-hours) 2026-11-24
- Found bug 6: qc.py drops zero-count genes per sample (filter_genes min_cells=1), shrinking the shared gene space from ~15,000 to 12,292 and removing KRT5, AGR2, POSTN, SERPINB3/4, LCN2, MUC4/5B/16 and 11-15 genes of Fan MP6-MP8. Conservative choice: NOT fixed and NOT rerun while the user is away (a rerun changes every number in the report); documented in the report and guide. Fix = remove the filter_genes call in run_qc, rerun steps 01-16.
- Fan processed file: ScienceDB server cannot resume over HTTP/2 and returns errors under parallel use; chunked HTTP/1.1 range download was started as a cluster job; if it fails the user can download the file on the Mac (https://china.scidb.cn, file id 5c40984ca6c69a06fb263b34d899107a) and ask for an upload route.
- Wardhana 2026 preprint could not be located; left open (needs title/DOI from the user).
- Immune/stromal result sections of the dataset papers were read at summary level only (not needed for atlas decisions); this is stated in the cards and the report.

## Update 2026-11-24 (user approved the gene-space fix)
- Bug 6 fixed and the whole pipeline rerun (347,281 cells, 16,090 genes). Bug 7: step 03 reused a stale scIB table; fixed with scripts/03b_benchmark_only.py (new ranking: Harmony 0.595, scVI 0.584, scANVI 0.583).
- New results are in results/tables; old ones in results/genebug_backup_20261124. Report and guide rewritten from the new tables.
- Fan chunked download job and an automatic file-check job were left running on the gpu partition.

## Assumptions (made off-hours) 2026-11-26 (user left and asked me to do the quick fixes alone)
- All quick fixes write NEW outputs (suffix _v2/_v3, steps 18-22); the main pipeline outputs and the committed report numbers were not changed.
- Immune/stromal filter (step 19): marker-based cell filtering removed only ~0.5% of malignant-like cells, so the v3 program set (19b) also excludes immune, stromal, housekeeping and mito/ribo genes from the NMF gene space; v3 is the proposed replacement program set, v2 is kept for comparison.
- CopyKAT could not be installed (curl, fs, RcppParallel, parallelDist fail to compile: system libraries missing); not forced via conda. SCEVAN not tried for the same reason.
- OOD mapping: steps 15 and 21 masked B/plasma labels but left the cells in the reference; step 21b removes the cells (fair test).
- Fan label transfer maps Fan 'Myocyte' to our smooth_muscle_pericyte and folds our mast into myeloid; 54% agreement for pericytes is partly a label-definition difference.
- Nothing from steps 18-22 is committed yet; scripts and the rebuilt report are staged in the view folder for the user to pull.

## Update 2026-11-26 (literature, Tier 2 finished) and Assumptions (made off-hours)
- All Tier 2 dataset papers have main text read in full (cards 02-20, literature_report.tex updated, PDF refreshed). New card 20 = primary GSE168652 paper; card 08 renamed (Qu, not Qiu); papers_atlas/ files renamed to Author_Year_Journal_dataset.pdf.
- Assumption: the 'Tier 3 atlas-needed' list was not stored in the repo or notes; conservative reading = method/analysis papers our pipeline relies on (scIB, scArches, scCODA, Squair 2021, cNMF, HLCA). These are still targeted reads (tag T); not fully read. Flag to user.
- Still unread: Cao 2023 Discussion/Expanded View; supplements of Liu 2023, Fan 2023 Extended Data, Wang 2024 TRM; Wardhana 2026 (title/DOI needed).
- Open items surfaced by reading (not acted on): add neutrophil lineage; load GSE297041 pre-RT only; check FUD_N3 epithelial count; SPP1+ macrophage replication; check AGR2/MUC5B/POSTN markers in node-vs-primary.
