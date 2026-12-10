# Brief: copy-number subclones of the node-primary pair (FUD_T4 primary, FUD_L1 lymph-node metastasis)

Repo: `/Users/sev_rz/Desktop/zhao lab/cervical-cancer-atlas` (quote the path), branch `task/cervical_atlas`. Cluster project: `/l/users/sevinch.zoda/schub/projects/cervical-atlas` (code in `code/`, outputs in `results/`, atlas in `data/processed/atlas_final.h5ad`). Reach it only with `ssh -o BatchMode=yes mbzuai-claude` and `rsync`. Python: `/l/users/sevinch.zoda/schub/envs/cervical-atlas/current/venv/bin/python`. No new packages.

## Question
Was the lymph node seeded late from the primary's main clone (linear progression) or early, after which both sites evolved apart (parallel progression)? One patient only (E-MTAB-12305: FUD_T4 = Li & Hua 2022 "tumor 3", FUD_L1 = its positive node; the pairing is inferred from the shared age in the SDRF). Exploratory, reported as such.

## What is known
- Malignant_like cells: FUD_L1 1,736, FUD_T4 4,924 (`results/tables/epithelial_class_by_sample.tsv`). Arm-signature median 0.250 vs 0.248 (`cna_signature_by_sample.tsv`).
- The pipeline's CNV caller is in `src/cervatlas/malignant.py` (`cnv_signal`, `cnv_burden`, `ensure_gtf`); step 04 (`scripts/04_annotate_malignant.py`) runs it per dataset with that dataset's non-epithelial cells as reference; step 11b (`scripts/11b_lab_patient_checks.py`, parts (c)-(d)) shows how per-cell signals and arm calls with a normal-epithelium baseline are computed. Reuse these; do not write a new caller.
- Li & Hua 2022 (metastasis paper) state only that primary and node "exhibited high CNV levels in different regions" (no test).

## Do
1. Invoke the `code` skill before writing code. Add `scripts/12_node_primary_subclones.py` and `scripts/slurm/12_node_primary_subclones.sbatch` in the style of the existing steps (CPU, ws-ia or `-p gpu` CPU-only, <= 8 CPU, <= 64 GB, <= 1 h). Install with rsync to `code/` and check sha256.
2. Method (fix every threshold BEFORE looking at node-vs-primary results; write them in the script header):
   - Per-cell CNV signal for the malignant_like cells of FUD_T4 and FUD_L1, with the E-MTAB-12305 non-epithelial reference as in step 04; arm-level means per cell (arms with >= 30 genes).
   - Per-arm gain/loss calls per cell against a baseline from normal epithelium of E-MTAB-12305 (normal_adjacent), e.g. the 95th / 5th percentile of that baseline per arm.
   - Subclones: subsample both sites to the same number of cells (seeded), cluster the pooled cells on arm-level profiles (hierarchical, Ward; choose k in 2-6 by silhouette), report per subclone its share of node and primary cells and its arm profile; tree of subclone mean profiles (scipy linkage).
   - Shared vs private events: an arm event is present at a site if the share of called cells is >= 30% and >= 3x the baseline share. Noise floor: split the primary's cells randomly in two halves 100 times and count "private" events between the halves with the same rule.
   - Pre-registered reading: linear-like if the node's events are a superset of the primary's main-clone events (few node-private events above the noise floor) and node cells fall in a branch of the primary's subclones; parallel-like if node and primary share mainly the truncal events (3q gain, 3p/5/13 loss) and each has private events above the noise floor; otherwise undetermined.
3. Outputs: `results/tables/node_primary_subclones_*.tsv`, one figure `results/figures/node_primary_subclones.png` (arm heatmap of cells ordered by subclone with a site bar, plus the subclone tree). Copy the figure and the small tables (no per-cell data) to `docs/report/figures/`.
4. Write `agent_notes/tasks/2026-11-23_01-05_cervical_atlas/subagents/subclone_results.md` (at most 40 lines): method in 5 lines, the numbers with their table names, shared/private events vs noise floor, subclone shares by site, the reading by the pre-registered rule, limitations (one patient; RNA-inferred CNV sees only large segments; node epithelium carries plasma-cell RNA; a phylogeny needs DNA).
5. Do NOT commit (another agent is committing in the same repo); list the files you added or changed. Log your sbatch jobs in `subagents/subclone_log.md`. Touch nothing in `docs/report/*.tex`, READMEs or `agent_notes/` except your two files.

## Return (at most 20 lines)
Job ids and outcome, files added, the reading (linear-like / parallel-like / undetermined) with its key numbers, anything that did not work.
