# Brief: refactor the atlas pipeline, install it on the cluster, pass a twin run

Repo: `/Users/sev_rz/Desktop/zhao lab/cervical-cancer-atlas` (quote the path, it has a space), branch `task/cervical_atlas`. Cluster project: `/l/users/sevinch.zoda/schub/projects/cervical-atlas` (Lustre).

## Read first (in this order)
1. Invoke the `code` skill before the first edit.
2. `agent_notes/tasks/2026-11-23_01-05_cervical_atlas/PLAN.md` — the user's final decisions (2026-12-09). **Where PLAN.md and refactor_plan.md differ, PLAN.md wins.**
3. `agent_notes/tasks/2026-11-23_01-05_cervical_atlas/refactor_plan.md` — per-file plan (sections 1, 2, 3, 6.2). Its recommendations in 3.3, 3.4 and 6.1 were overridden by the user as follows:
   - Q1 Qu rule: (a) leave-one-out mean of the sample's cells with burden_smooth > T; Pearson r over chr1-22 signal; malignant_like = burden_smooth > T AND r > 0.5.
   - Q2: **all epithelial cells of all conditions, pooled** (not malignant only). Malignancy is read per cluster (share of malignant_like cells). Treated and lab-patient epithelial cells are clustered too; treated stay out of every test.
   - Q3: **Louvain** for the atlas clustering (step 03) AND the sub-clusters. Implement with python-igraph `Graph.community_multilevel(weights=..., resolution=...)` on the scanpy connectivities graph (igraph 1.0.0 in the cluster env supports `resolution`; the `louvain` package is NOT installed and must not be added). Seed igraph's RNG (`random.seed(0)` before the call; igraph uses Python's `random`). One small helper in `src/cervatlas/`.
   - Q4: sub-clusters at resolutions 0.2, 0.6 and 0.8, all stored (`epi_louvain_r0.2` etc.). Step 06 writes a resolution summary table: clusters per resolution, cells per cluster, number of patients, largest single-patient share, malignant_like share, condition mix. The main resolution is a config key (`subclusters.main_resolution: null`); steps 07+ stop with a clear message while it is null (the user picks it after step 06).
   - Q5: subset = new 2,000 HVGs, regress total_counts and pct_counts_mt, scale, 30 PCs, Harmony batch = dataset.
   - O1: lab patient = a samples.tsv row going through every step as its own batch (dataset id of your choice, e.g. `LAB_WNX004`), plus a sources.tsv row marked lab-internal/restricted. Raw data: `data/raw/lab_patient/WNX_004_CTL_2` on Lustre; read old `scripts/23_lab_patient.py` for how it was loaded.
   - O4: atlas 30 PCs, Louvain resolution 0.8.
   - O5: all 13 PRJCA008573 samples flagged FACS-sorted (samples.tsv `input`), excluded from composition (scCODA, composition figures).
   - O6: DE significant = |log2FC| > 0.5 and BH FDR < 0.01; save full tables.
   - O7: tumor comparison = malignant_like vs non-malignant epithelium within tumors (Qu 2023 section 2.6), **all untreated tumors** (condition == "tumor").
   - O8: drop 1q from the arm signature (arms from Li 2022 Commun Biol only); trash `config/reference_programs/wang2025_NCCG_46.txt`.
4. `agent_notes/tasks/2026-11-23_01-05_cervical_atlas/subagents/dataset_paper_methods.md` — paper sources; cite them in code comments only where a threshold needs its source (one short line, "why" not "what").

## Do
1. Refactor the repo per the above: SCP1950, Fan 2023, scVI/scANVI/scIB, scArches mapping, pseudobulk/DESeq2 and NMF removed; steps renumbered (`git mv` for renames, `trash <path>` for dropped files — never `rm`); `scripts/README.md` with the old->new table; top-level `README.md` pipeline section and `workflow/Snakefile` updated or trashed as refactor_plan.md says; `config/params.yaml` (QC 200/200/20%, no max_umi; harmony; louvain; subclusters; de cut-offs) with every threshold's paper source in a short comment. Do NOT edit `docs/report/`, `agent_notes/` (except your log, below), CLAUDE.md, or anything under `docs/literature/`.
2. `qc.filter_cells`: a missing upper bound means no upper bound (pandas 3: `Series.between(200, None)` returns all False — verified).
3. Steps that are per dataset (01 QC, the CNV part of 04) accept `--dataset <id>` so they can run as parallel Slurm jobs; a merge step collects their outputs. Add `scripts/slurm/` with sbatch files for each stage (CPU only; default partition ws-ia; request realistic CPUs/memory; per-user caps: ws-ia 2 running jobs, 24 CPU, 107 GB; gpu partition 16 CPU, 90 GB). Use the project python `/l/users/sevinch.zoda/schub/envs/cervical-atlas/current/venv/bin/python`, `cd` to the project `code/` folder, `export OMP_NUM_THREADS` = cpus. Logs to `<project>/logs/rerun_20261209/`.
4. Twin mode: a config override (e.g. `config/params_twin.yaml` or an env var) that writes everything under `<project>/work/twin/` and subsamples to about 1,500 cells per sample for a few datasets that together cover normal, HSIL/CIN, tumor, node, treated and the lab patient (e.g. E-MTAB-12305, PRJCA008573, GSE236738, lab patient). The twin must never write into `data/processed`, `data/interim` or `results`.
5. Local smoke test on synthetic data only, with the repo pixi env (`.pixi/envs/default/bin/python`): filter_cells with no max, the Louvain helper, the Qu correlation (leave-one-out, NaN when the profile is undefined). Keep at most the two small tests refactor_plan.md 2.3 names.
6. Commit on `task/cervical_atlas` in a few logical commits (no Claude attribution lines, no "Co-Authored-By"). Do NOT push.
7. Install on the cluster: `rsync -a --delete` the repo's `scripts/ src/ config/ metadata/` (and `tests/` if useful) to `<project>/code/` over `ssh -o BatchMode=yes mbzuai-claude` (the old code is archived in `code_archive_20261127/`; `code/` does not exist yet). Exclude `__pycache__`. Then compare sha256 of every installed file with the local file and report the result.
8. Twin run on the cluster through `sbatch` (CPU, ws-ia): steps 00-06 and as much of 07-11b as runs with `subclusters.main_resolution` set to 0.8 **in the twin config only**. Fix every error, reinstall, rerun. Read logs with `ssh ... tail/grep`. Small twin jobs only (a few CPUs, <= 32 GB, <= 1 h each).

## Rules
- Data never leaves the cluster: do not copy matrices, h5ad, or lab-patient data to the Mac. Only code goes up; only short text (logs, small tables) is read back.
- Never change `data/raw/`; never touch the `*_archive_*`, `*backup*`, `pretreated_*` folders.
- `ssh -o BatchMode=yes mbzuai-claude` only. No other hosts. Do not cancel jobs you did not submit (job 361268 is sc-hub's own watchdog).
- No new Python packages.
- Keep a log of every sbatch (job id, script, purpose, result) in `agent_notes/tasks/2026-11-23_01-05_cervical_atlas/subagents/refactor_log.md`.

## Return (at most 40 lines)
Files kept/renamed/new/trashed (counts), commits (hashes), install hash check result, twin job ids and outcome per step, twin numbers that look wrong or suspicious (with the table and line they came from), anything you could not do, and the exact commands to launch the full run stage by stage.
