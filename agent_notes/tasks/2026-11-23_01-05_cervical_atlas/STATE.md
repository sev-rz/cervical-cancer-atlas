# STATE: 2026-11-23_01-05_cervical_atlas

Status: M1-M3 done. All steps 00-07 ran; report compiled on the cluster (report/atlas_report.pdf, 16 pages). Remaining: scCODA (needs numpyro), GSE297041/GSE236738 loading, independent validation of tumor calls.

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
- scCODA skipped (numpyro not installed) rather than rebuilding the environment overnight.
