# Review brief — refactored atlas pipeline before the full run of steps 03+

## Goal of the work
A single-cell RNA atlas of cervical cancer (normal, HPV, CIN/HSIL, tumor, lymph-node metastasis, treated tumors, one lab patient), about 69 samples and roughly 500,000 cells, rebuilt so that every criterion comes from the papers of the datasets used. The user's decisions are in `PLAN.md` (same folder as this brief). The pipeline was just refactored and passed a twin run (subsample of 4 datasets). QC of the full data (steps 00-02) is running now; steps 03+ start after this review.

## Under review
- Repo: `/Users/sev_rz/Desktop/zhao lab/cervical-cancer-atlas` (quote the path; it has a space), branch `task/cervical_atlas`, commits `1aa0fa9..f121244` (`git diff 1aa0fa9..f121244 -- scripts src config tests metadata`).
- Files: `scripts/03_integrate.py` … `scripts/11b_lab_patient_checks.py`, `src/cervatlas/*.py`, `config/params.yaml`, `config/params_twin.yaml`, `scripts/slurm/*.sbatch`.
- Decisions the code must implement: `agent_notes/tasks/2026-11-23_01-05_cervical_atlas/PLAN.md`. Method sources: `subagents/dataset_paper_methods.md`, `refactor_plan.md` sections 3.3-3.6 (PLAN.md wins where they differ).
- Twin outputs on the cluster (read-only): `/l/users/sevinch.zoda/schub/projects/cervical-atlas/work/twin/` and logs `/l/users/sevinch.zoda/schub/projects/cervical-atlas/logs/rerun_20261209/twin*`. Reach them only with `ssh -o BatchMode=yes mbzuai-claude '<read-only command>'` (ls, cat, head, grep, and short python that reads obs/tables with `/l/users/sevinch.zoda/schub/envs/cervical-atlas/current/venv/bin/python`). Keep cluster python under about 5 minutes and 8 GB on the login node; do not load full matrices there.

## Claims to attack
1. Step 03 builds the atlas space as decided: merge of all included samples, 2,000 HVGs (seurat_v3, batch-aware), 30 PCs, Harmony with batch = dataset (lab patient its own batch), kNN graph, UMAP, Louvain at resolution 0.8 via igraph `community_multilevel` on the connectivities, with a fixed seed.
2. Step 04 lineage labels = majority marker label per Louvain cluster; the CNV caller computes burden per dataset with non-epithelial reference cells of the same dataset; threshold T = 95th percentile of the smoothed burden of normal epithelium; the Qu rule is Pearson r per cell against the leave-one-out mean CNV signal of the cells of the same SAMPLE with burden_smooth > T; malignant_like = burden_smooth > T AND r > 0.5. Leave-one-out, NaN handling and per-sample grouping are correct.
3. Step 06 clusters ALL epithelial cells pooled: new 2,000 HVGs on the subset, regress total_counts and pct_counts_mt, scale, 30 PCs, Harmony batch = dataset, Louvain at 0.2 / 0.6 / 0.8; the summary table per resolution (cells, patients, largest single-patient share, malignant_like share, condition mix) is correct; steps 07+ refuse to run while `subclusters.main_resolution` is null.
4. DE everywhere = Wilcoxon on cells, BH, significant = |log2FC| > 0.5 and FDR < 0.01; full tables saved.
5. Treated samples (condition `tumor_treated`) never enter a test; all 13 PRJCA008573 samples (FACS-sorted) never enter a composition analysis (scCODA, composition shares used as results).
6. Node vs primary (FUD_L1 vs FUD_T4, same patient) and the within-tumor comparison (malignant_like vs non-malignant epithelium in all untreated tumors) compare what they claim to compare.
7. Nothing in steps 03-11b writes outside the configured output root (the twin config must never write into data/processed, data/interim or results).
8. The code will run at full size: memory and time requests in `scripts/slurm/*.sbatch` (ws-ia per-user cap 2 running jobs, 24 CPU, 107 GB; gpu partition 16 CPU, 90 GB) are plausible for about 500,000 cells x 16,000+ genes; dense conversions of the full matrix, per-cell Python loops over 500,000 cells, or O(n^2) steps would be failures.

## Known twin flags (judge cause and severity; propose the minimal fix or say it is not a bug)
- F1. Tumor DE: 7,847 of 16,809 genes significant; malignant_like cells median 17,488 UMI vs 7,252 for cnv_low. Is the DE, or the CNV burden itself, driven by sequencing depth through the code path (normalization, burden definition, smoothing)?
- F2. Lab patient: all 56 epithelial cells above T; its reference is 1,311 of 1,500 myeloid cells; normal epithelium with a myeloid-only reference gives 0.648 above T.
- F3. HSIL sample FUD_H1: 90 of 148 epithelial cells malignant_like.
- F4. Qu rule passes 41 of 84 normal_healthy cells above T.
- F5. Scrublet calls 0-2 doublets in several samples but 549 and 703 in FUD_N1 and FUD_N2.
- F6. Step 09's top-gene table is sorted by log2FC without a significance filter (DNAI2 log2FC 23.1, p_adj 1.0).

## What "wrong" looks like
A decision of PLAN.md implemented differently; a statistic computed on the wrong cells or samples; leakage of treated/FACS samples into tests; a silent fallback that hides an error; a full-size job that will run out of memory or time; a number in the twin outputs that the code path cannot produce or that contradicts another table.

## Out of scope
Steps 00-02 (QC; running now) except where they feed a later bug; the reports in docs/report; literature; the choice of the decisions themselves (they are the user's).

## Rules
Read-only everywhere: no edits, no commits, no sbatch, no files written on the cluster or in the repo. Data stays on the cluster: never copy matrices or h5ad files to the Mac. You may write scratch files only under `/private/tmp/claude-501/-Users-sev-rz-sc-hub-workspace/65d85cc7-bd9c-4aa9-ad8c-978f8f0ea7b5/scratchpad/review_atlas/`.

## Output format
Verdict (ready / ready after fixes / not ready). Findings ranked by severity (blocker, major, minor, nit), each with: file:line, the claim it breaks, evidence (code excerpt or twin number with its source file), and a concrete verification step. Then the twin flags F1-F6 one by one (cause, severity, minimal fix or "not a bug"). Then open questions. At most about 120 lines.
