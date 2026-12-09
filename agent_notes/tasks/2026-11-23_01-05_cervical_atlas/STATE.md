# STATE — cervical-cancer-atlas / 2026-11-23_01-05_cervical_atlas (updated 2026-12-09 05:58 Dubai)

## Pointers
- Task status: atlas built (68 samples, 450,167 cells, rerun of 2026-11-27); committed report still shows the old 44-sample atlas. Now: preparing the next rerun under the new user rules below. PLAN.md is from 2026-11-23 (outdated on QC, integration, DE, Fan, SCP1950).
- History, environment, earlier results and off-hours assumptions: notes_history.md (this folder).
- OMIX001005 (PRJCA008573) file map, problems, cluster download commands, author email draft: omix001005_check.md, omix001005_inventory.tsv.
- High-UMI check of CESC1-8: high_umi_group_summary.tsv, high_umi_per_tumor_gt50k.tsv.
- Treated cohorts task (rerun, report update pending): agent_notes/tasks/2026-11-27_treated_cohorts/STATE.md.
- Uncommitted: metadata/sources.tsv, metadata/samples.tsv (73 rows), scripts/00_build_sample_table.py, config/params.yaml (SCP1950 override removed), docs/literature/cards/03_liu2023_SciAdv_PRJCA008573.md, this folder. Commit waits for the user.

## User decisions 2026-12-09 (apply in the next rerun)
- SCP1950 removed entirely (rows, sources row, QC override gone). Code still to clean: steps 01, 02, 04, 09, 11, 13, 20, annotate.py (AUTHOR_LABELS), io.py (loader scp).
- Fan 2023: no influence at all. Remove QC comment, NMF rule attribution, config/reference_programs/fan2023_nmf_mp.csv and every Fan-program use (steps 05, 06, 12, 14, 22, 23, metastasis.py fan_program), Fan label transfer and checks (steps 17, 18, 20), step 11 normal-epithelium-reference check (attributed to Fan), Fan validation in the report. Every criterion must come from the papers of the datasets we use.
- QC: genes >= 200, UMI >= 200, mito <= 20%, no upper bound for genes or UMI, Scrublet. qc.py filter_cells must accept a missing max_umi.
- Integration: Harmony defines the space (neighbors, UMAP, lineages, node kNN). Lab patient integrated as its own batch, not mapped; scArches mapping tests (07, 15, 21, 21b) to trash.
- DE: Wilcoxon on cells, BH; no pseudobulk (steps 06, 10, 16). scCODA stays.
- No CopyKAT.
- Lineage markers (user chose L1): config/marker_genes.yaml rebuilt 2026-12-09 (48 genes, 8 panels, all in the OMIX gene list; per-gene quotes in marker_sources.tsv; single-paper quotes spot-checked in the full texts). User decided: CDKN2A, IGHG4, ACTA2 and TAGLN left out (smooth_muscle_pericyte = ACTG2, RGS5, MYH11). No neutrophil panel. Card 09 update of 2026-11-26 seems to describe paper 01 (check). Check lineages against author labels where a deposit has them; GSE297041 label columns still unchecked (needs the cluster).
- Tumor calls (user chose C2): keep the own caller (src/cervatlas/malignant.py) and its threshold (95th percentile of normal epithelium), plus Qu 2023's criterion: a cell's CNV profile must correlate with its tumor's mean profile (r > 0.5). Window 250 and the mean-absolute score stay (the I1 changes were not chosen).
- Programs (user chose 4b): no NMF meta-programs. Sub-cluster malignant cells (Leiden), as the dataset papers do; node vs primary compares sub-clusters. NMF steps 05, 12, 13, 14, 19, 19b, 22 and programs.py are replaced or trashed.
- PRJCA008573: add CESC1-8 (in samples.tsv; files not yet on Lustre); keep NC set B (-14/-15/-16), user emails authors about set A; stage = Liu 2023 groups only.

## User decisions 2026-12-09 05:55 (before the overnight run)
- Harmony only: no scIB benchmark, no scVI/scANVI (steps 03, 03b, benchmark.py to trash). Whole rerun on CPU unless memory forces the gpu partition.
- infercnvpy not used. Treated samples integrated (condition tumor_treated) and kept out of every test.
- Repo: dropped scripts to trash/, kept steps renumbered by stage, old->new table in scripts/README.md. Push task/cervical_atlas at milestones; no PR, no merge.
- Pull figures/PDFs with ./schub-view --once (rsync of view/ only). Old Lustre outputs: mv to data/processed/archive_20261127/ and results_archive_20261127/.
- Malignant sub-clusters: follow what the dataset papers do (read their texts/cards first).
- Overnight run: user asleep; resume after token-limit resets without asking.

## Running jobs
- Refactor planning worker (started 2026-12-09 05:50 Dubai, plan only, no code edits): brief subagents/refactor_plan_brief.md, output refactor_plan.md.
- No cluster jobs from this session. Cluster jobs 337426, 337435, 337715 (2026-11-27, treated-cohorts task) were never checked. The sc-hub tools were not loaded in this session; the user must connect sc-hub (/mcp).

## Next steps
1. With sc-hub: download CESC1-8 (omix001005_check.md), copy samples.tsv and code to the cluster (hash-check).
2. Refactor (one worker): QC, Harmony, Wilcoxon, SCP1950 and Fan removal; then rerun from step 01.
3. Update atlas report and PDF from the new run.
4. infercnvpy (done 2026-12-09, infercnvpy_note.md): 0.6.1 + pandas 3 crashes because var_names are pyarrow strings (_infercnv.py:347/217); `var_names.astype(object)` before the call fixes it (verified on synthetic data, macOS). Gene positions must come from our gene_positions(gtf), since gtfparse is not in the lock. User decided 2026-12-09 ~05:50 (in session cervical-cancer-atlas-d5): own caller stays the tumor call; infercnvpy 0.6.1 (with the cast) runs on the same cells as a cross-check. CONFLICT: the later section "05:55 (before the overnight run)" says "infercnvpy not used". The later entry is followed until the user says otherwise.

## Assumptions pending user confirmation
- Open: treated cohorts T-a (compare old/new tables) / T-b (untreated-only reference); normals N-a (Fan HD01-03, now excluded by the no-Fan rule) / N-c (HCL cervix as query).
- Read as no UMI upper bound (user named only UMI >= 200).
