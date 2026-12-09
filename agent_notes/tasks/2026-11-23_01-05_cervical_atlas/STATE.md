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

## Running jobs (21:40)
- Refactor done: commits 17e764d..f121244 (worker report in chat; job list subagents/refactor_log.md). Installed in code/, 56 sha256 equal. Twin 00-11b OK under work/twin/ (6.0 GB).
- FULL RUN stage A: 00 = 362154; 01 QC ws-ia 40G: E-MTAB-12305 362155, GSE168652 362156, GSE197461 362157, GSE208653 362158, GSE236738 362159, LAB_WNX004 362160, S-BSST1035 362161; 01 QC gpu partition CPU-only 44G: PRJCA008573 362162, GSE297041 362163; 02 = 362164 (afterok all). Logs: <project>/logs/rerun_20261209/.
- Twin flags to resolve before 07: tumor DE depth-driven (malignant median 17,488 UMI vs 7,252), lab patient all 56 epithelial cells above T (myeloid-only reference), FUD_H1 0.61 malignant-like, Qu rule passes 41/84 normal cells above T, Scrublet 0-2 doublets in several samples, 09 top-gene table sorted by log2FC without significance filter (bug).
- sacct does not work (slurmdbd connection refused): no MaxRSS; memory sized from twin success.

## Next steps
1. Refactor (one worker): code per refactor_plan.md + PLAN.md decisions; local smoke test; commit; push.
2. Install code on Lustre (hash-check), twin run, then full run 00-06; PAUSE: user picks sub-cluster resolution.
3. Steps 07-11b; figures to view/, pull with ./schub-view --once.
4. Rewrite atlas + patient reports, PDFs to docs/report/pdf; REPORT.md; commit + push.

## Assumptions pending user confirmation
- none open (infercnvpy conflict: later answer "not used" holds; PLAN.md Assumptions).
