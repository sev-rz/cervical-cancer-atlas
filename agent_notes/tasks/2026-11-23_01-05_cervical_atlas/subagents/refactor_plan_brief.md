# Brief: plan the pipeline refactor for the next atlas rerun (plan only, no code edits)

## Context
Repo `/Users/sev_rz/Desktop/zhao lab/cervical-cancer-atlas` (quote the path; it has a space), branch `task/cervical_atlas`.
Single-cell RNA atlas of cervical cancer. PI priority: (1) metastasis atlas, (2) whole atlas, (3) precancer,
(4) map the lab's own patient. The pipeline is `scripts/00_*.py` to `scripts/23b_*.py` plus `src/cervatlas/*.py`,
run on a SLURM cluster (data on Lustre, never in the repo). The last full run (2026-11-27) had 68 samples, 450,167 cells.
The user took the decisions below on 2026-12-09. They are final; do not re-argue them (in particular not the
Wilcoxon choice). Read first:
- `agent_notes/tasks/2026-11-23_01-05_cervical_atlas/STATE.md` (section "User decisions 2026-12-09")
- `agent_notes/tasks/2026-11-23_01-05_cervical_atlas/infercnvpy_note.md`
- `agent_notes/tasks/2026-11-27_treated_cohorts/STATE.md` (a related task that touched step 23 and treated samples)
- `config/params.yaml`, `config/marker_genes.yaml` (already rebuilt; do not change), `metadata/samples.tsv`
  (already regenerated: 73 rows, no SCP1950, CESC1-8 added)

## Decisions to implement
1. SCP1950 removed entirely. Code still references it: scripts 01, 02, 04, 09, 11 (both 11_*), 13, 20,
   `src/cervatlas/annotate.py` (AUTHOR_LABELS, author_lineage_labels), `src/cervatlas/io.py` (loader "scp"),
   `tests/test_author_labels.py`.
2. Fan 2023: no influence. Remove `config/reference_programs/fan2023_nmf_mp.csv` and every use (fan_program column in
   `metastasis.py`; steps 05, 06, 12, 14, 22, 23), steps 17, 18, 20 (Fan files, caller and label transfer),
   the step 11 normal-epithelium-reference check attributed to Fan, Fan citations in comments and params.yaml.
   Every remaining criterion must come from the papers of datasets we use (cards in `docs/literature/cards/`).
   Also check `config/reference_programs/wang2025_NCCG_46.txt`: say which paper it comes from and whether that paper's
   data is used by the atlas (see `metadata/sources.tsv`); if not, list it as an open item, do not decide.
3. QC: genes >= 200, UMI >= 200, mito <= 20%, no upper bound for genes or UMI, Scrublet doublets.
   `qc.filter_cells` must accept a missing max_umi (it uses `total_counts.between(min_umi, max_umi)` now).
4. Integration: Harmony defines the atlas space (neighbors, UMAP, lineage labels, node kNN). Today
   `scripts/03_embed_benchmark.py:46` uses `X_scANVI`. scVI/scANVI may stay only if a benchmark step needs them;
   say whether it should. The lab patient is integrated as its own batch (no scArches mapping); mapping tests
   07, 15, 21, 21b go to trash, and `mapping.py` if nothing else uses it.
5. Differential expression: Wilcoxon on cells with BH correction; no pseudobulk/DESeq2 (steps 06, 10, 16,
   `stats.py`, 09 where it plots them). scCODA (composition) stays.
6. Tumor calls (C2): keep the own caller `infer_cnv`/`cnv_burden` in `src/cervatlas/malignant.py` (window 250,
   mean-absolute score, 95th percentile of normal-epithelium burden as threshold, step 04). Add Qu 2023's second
   criterion: the cell's CNV profile must correlate with its tumor's reference profile at r > 0.5. Find Qu's exact
   definition of that reference profile and correlation in the full text
   `docs/literature/notes/PMC10631485.txt` (Qu 2023 Cancer Commun) and quote it; propose how to compute it per sample.
7. infercnvpy cross-check (decided 2026-12-09): run infercnvpy 0.6.1 on the same cells and reference as the own
   caller, with `var_names.astype(object)` before `cnv.tl.infercnv`, positions from the repo's `gene_positions(gtf)`,
   window 250. Report agreement (per-cell score correlation; call agreement under the same 95th-percentile rule).
   It never changes the tumor call. Propose where it lives (step 04 or its own step) and its outputs.
8. Programs (4b): no NMF meta-programs. Malignant cells are sub-clustered with Leiden, as the dataset papers do;
   node vs primary compares sub-clusters. NMF steps 05, 12, 13, 14, 19, 19b, 22 and `programs.py` are replaced or
   trashed. Check in the cards (01, 09, 16, 03, 08, 04, 05, 20) how those papers sub-cluster epithelial/malignant cells
   (space, resolution, per patient or pooled) and propose a concrete method with sources.
9. PRJCA008573 stage = Liu 2023 groups only (already in samples.tsv). CESC1-8 are FACS-sorted fractions: exclude
   them from composition analyses (scCODA etc.); check the code honours that note or propose how.

## Do
Read the scripts and modules, then write `agent_notes/tasks/2026-11-23_01-05_cervical_atlas/refactor_plan.md`
(internal register: plain, exact, short sentences; outcome first). It must contain:
1. The new pipeline as an ordered step list: script name, what it does, inputs, outputs, which decision it serves.
   Keep existing script names where the job stays the same.
2. A per-file table for every file under `scripts/`, `src/cervatlas/`, `tests/`, `config/`: keep / edit (what
   exactly) / trash / new. Include `scripts/README.md`, `scripts/build_reports.sh`, `scripts/validate_metadata.py`.
3. Downstream effects on the atlas report (`docs/report/`): which sections and figures depend on removed steps.
4. Open design choices that change results, each with 2-3 options, the tradeoff and a recommendation. Small
   choices (names, file layout) you settle yourself and list in one line each.
5. Pre-existing problems you notice that the refactor does not need to fix (list only).
6. A rough size: lines changed per file, number of files trashed.

## Rules
- Write only `refactor_plan.md`. Edit no other file, trash nothing, commit nothing. No cluster access is needed.
- Use the repo's pixi env (`.pixi/envs/default/bin/python`) if you need to run Python; never system Python.
- Cite paper text only from full texts in the repo (`docs/literature/notes/*.txt|*.pdftxt`,
  `/Users/sev_rz/Desktop/zhao lab/papers_atlas/*.pdf`), with file and location.

## Return (at most 40 lines)
The step list, counts of keep/edit/trash/new, the open design choices with your recommendations, and anything
you could not determine.
