# PLAN: cervical cancer single-cell atlas (metastasis first)

Status: APPROVED by the user on 2026-11-23 (decisions 1-4 accepted; commit at milestones and push the task branch without asking).

## Objective
Build a batch-aware integrated scRNA-seq atlas of cervical cancer from public datasets, in the PI's order:
1. metastasis atlas, 2. whole atlas, 3. include precancer, 4. place the lab's own patient on the atlas (cancer-program heterogeneity, which cluster the patient represents).
Success = reproducible pipeline + saved scANVI reference model + figures/tables + LaTeX report with a plain-language explanation chapter.

## Deliverables
- Package `src/cervatlas/` + numbered notebooks `notebooks/00-09` + `config/params.yaml` + Snakemake `workflow/`.
- `metadata/samples.tsv` (one row per sample, donor_group for duplicates).
- Atlas object + model on Lustre `/l/users/sevinch.zoda/schub/projects/cervical-atlas/data/processed/`.
- Report: `docs/report/atlas_report.tex` -> PDF (progress, methods, results, simple explanation).

## Baseline / metrics (pinned at intake)
- Baseline integration methods: Harmony, Scanorama, BBKNN vs scVI/scANVI; score with scib-metrics (batch removal vs biology conservation, 0.4:0.6 as in HLCA); leave-one-dataset-out label-transfer accuracy.
- Malignant calling: infercnvpy, checked against SCP1950 author labels.
- Programs: per-tumor NMF with Fan 2023 robust-program rules (K 4-9, >=150 malignant cells, >=70% overlap across K, >=20% across tumors, <=20% within tumor, UPGMA on Jaccard, assign if runner-up <=85% of top) + Fan's 8 published meta-programs.
- Statistics: per-patient pseudobulk (decoupler + pydeseq2), scCODA (pertpy); metastasis node results descriptive only (n=1).

## Data (from metadata/sources.tsv, on Lustre data/raw)
Include: E-MTAB-12305 (H1,H2,N1-3,T1-4,L1; master copy), S-BSST1035 AD1-3, GSE168652, GSE197461, GSE208653, PRJCA008573 NC1-3 + CIN1-2, GSE171894, SCP1950 (flagged module), GSE297041 + GSE236738 (treated, flagged; naive pre-treatment samples only in main comparisons).
Exclude: duplicate copies (E-MTAB-11948, S-BSST1035 SCC1-3), bulk (GSE168009, GSE297038), spatial (GSE208654), GSE308792 (HTTP 403), controlled sets (HRA001742, HRA007492, HRA004971, PRJCA059199, PRJCA026222) until access.

## Steps
0 sample table + dedup + config; 1 load + QC per dataset (genes>200, UMI 500-30000, mito<15% start, Scrublet); 2 merge in Ensembl gene space, 2000 HVG per batch; 3 integration + benchmark (GPU job, one at a time); 4 hierarchical annotation (markers, CellTypist, author labels); 5 malignant cells + programs; 6 metastasis module (L1 vs T4, descriptive) + precancer progression; 7 mapping function tested by holding out a dataset; 8 report + cleanup.

## Decisions awaiting the user
1. Treated samples included but flagged; main tumor comparisons use treatment-naive only.
2. SCP1950 kept as flagged module until nuclei-vs-cells is resolved.
3. GPU: one job at a time, up to 8 h.
4. Git: task branch `task/cervical_atlas`, commit at milestones, no merging; push policy to be confirmed.

## Assumptions (made off-hours)
(none yet)
