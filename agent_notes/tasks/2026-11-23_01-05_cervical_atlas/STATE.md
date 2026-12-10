# STATE — cervical-cancer-atlas / 2026-11-23_01-05_cervical_atlas (updated 2026-12-09 16:10 Dubai)

## Pointers
- Task status: rerun under PLAN v2 (all decisions confirmed by the user 2026-12-09 16:05). Now: code refactor.
- PLAN.md: every user decision of 2026-12-09, pipeline, compute. refactor_plan.md: per-file refactor plan (peer session, complete). subagents/dataset_paper_methods.md: what the dataset papers do (quotes, file:line).
- History and earlier results: notes_history.md. OMIX001005 file map: omix001005_check.md. infercnvpy (not used): infercnvpy_note.md. Marker sources: marker_sources.tsv.
- Last 68-sample run archived on Lustre: data/processed/archive_20261127/, data/interim/archive_20261127/, results_archive_20261127/, code_archive_20261127/. Committed report still shows the 44-sample atlas.

## Access and environment
- sc-hub MCP dropped ~07:00 (sc-hub-issues.md). Since 15:45 direct SSH: `ssh -o BatchMode=yes mbzuai-claude` (user's decision). sc-hub journal does not see this work: log jobs here.
- Project: /l/users/sevinch.zoda/schub/projects/cervical-atlas (code/ to be reinstalled). Python: /l/users/sevinch.zoda/schub/envs/cervical-atlas/current/venv/bin/python (scanpy 1.12.4, pandas 3.0.6, harmonypy 2.1.0 C++ CPU, igraph 1.0.0 = Louvain with resolution, pertpy 1.4.0, torch 2.11 cu128).
- Slurm: ws-ia 2 running jobs / 24 CPU / 107 GB per user; gpu 16 CPU / 90 GB / 1 GPU. sc-hub watchdog job 361268 (gpu, BeginTime) is sc-hub's own: leave it.

## Owners
- This session (sc-hub-workspace) owns code, cluster, git. Peer session cervical-cancer-atlas-d5 edits nothing.

## Running jobs (rerun 2, submitted 2026-12-10)
- User decisions 2026-12-09 late: S-b (Scrublet fixed threshold 0.28), scCODA est_fdr 0.05, D-a (CNV threshold per UMI quintile of normal epithelium). Plus fixes: statistics review F1-F7 (4dd6f94), Harmony 20 iterations, stale-CNV guard, metadata (4f815a5), D-a (3ff7413). Installed: 54 files sha256-equal, pytest 2 passed.
- Chain: 00 362562; 01 362563-362571; 02 362572; 03 362573 (72G); 04 CNV 362574-362582 (32G; 4 on gpu partition CPU-only); merge 362583; 05 362584 (gpu partition, 88G); 06 362585. User picked main_resolution 0.2 (2026-12-10; commit ba28cfd, also adds 11b mixing check). Chained after 06: 07 362770, 08 362771 (ws-ia); 09 362772 (after 07); 10 362773, 11 362774 (gpu, 88G), 11b 362775 (gpu). 06 done 2026-12-10. HSIL check done: malignant_like cells in HSIL/CIN/normal sit at median 1.1-1.6x T vs 2.4-3.3x in tumors; G208653_HSIL_2 (2,412 cells) 1.24x, arm signature share 0.8% (Qu Fig 1D-F shows HSIL_2 CNV-quiet). User chose A (2026-12-10): keep the rule; the report shows burden/T by condition next to every malignant_like share and calls HSIL/CIN/normal calls low-amplitude CNV. Still to check: E-MTAB-12305 +68% cells vs Li & Hua 2022; GSE297041 epithelium 25,347 vs 34,484 tumour cells (Sandoval).
- First run (rerun 1) outputs were overwritten; its QC numbers: 464,107 of 519,995 cells, 70 samples (automatic Scrublet).
- Reviews: statistics (all fixed), correctness (F1 depth -> D-a; F2 T transfer = limitation, merge writes per-dataset normal share above T; F3, F4 fixed). Literature cleanup done (110f26f, d205478, 9ac3704).

## Next steps
1. Refactor (one worker): code per refactor_plan.md + PLAN.md decisions; local smoke test; commit; push.
2. Install code on Lustre (hash-check), twin run, then full run 00-06; PAUSE: user picks sub-cluster resolution.
3. Steps 07-11b; figures to view/, pull with ./schub-view --once.
4. Rewrite atlas + patient reports, PDFs to docs/report/pdf; REPORT.md; commit + push.

## Assumptions pending user confirmation
- none open (infercnvpy conflict: later answer "not used" holds; PLAN.md Assumptions).
