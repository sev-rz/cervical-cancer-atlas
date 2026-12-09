# Atlas pipeline

The scripts build the cervical cancer atlas from the samples in `metadata/samples.tsv`, in numbered steps that run on CPU. Every step reads `config/params.yaml` and writes under the Lustre project folder (`paths` in the config). The code runs from `<project>/code/`, a copy of this repository's `scripts/`, `src/`, `config/`, `metadata/` and `tests/`.

## Steps

| Step | Script | What it does | Writes (main outputs) |
|---|---|---|---|
| 00 | `00_build_sample_table.py` | one row per sample, with the FACS flag in `input` and the lab patient as its own dataset | `metadata/samples.tsv` |
| 01 | `01_load_qc.py [--dataset ID]` | load and QC each sample: genes >= 200, UMI >= 200, mito <= 20%, no upper bound, Scrublet | `data/interim/qc/<sample>.h5ad`, `data/interim/qc_tables/<dataset>_*` |
| 02 | `02_qc_figures.py` | merge the per-dataset QC tables; stops if a sample failed | `qc_summary.tsv`, `qc_overview.png` |
| 03 | `03_integrate.py` | merge samples, marker labels, 2,000 HVGs, 30 PCs, Harmony (batch = dataset), UMAP, Louvain 0.8 | `atlas_integrated.h5ad`, `umap_atlas_overview.png` |
| 04 | `04_annotate_malignant.py [--dataset ID \| --merge]` | lineage per cluster, check against the GSE297041 author clusters, CNV burden per dataset, threshold T, CNV correlation (Qu 2023), `epi_class` | `atlas_annotated.h5ad`, `data/interim/cnv/`, `annotation_validation.tsv` |
| 05 | `05_tumor_call_checks.py` | arm-level CNA signature check, purity per sample | `cna_signature_*.tsv`, `sample_purity_and_reference.tsv` |
| 06 | `06_epithelial_subclusters.py` | all epithelial cells pooled: new HVGs, regress-out, Harmony, Louvain at 0.2, 0.6 and 0.8, markers | `atlas_final.h5ad`, `epithelial_subclusters_*.tsv` |
| 07 | `07_metastasis_precancer.py` | composition, node vs primary, precancer, malignant vs non-malignant epithelium in tumours, scCODA | tables and figures |
| 08 | `08_robust_stats.py` | scCODA with each patient left out | `sccoda_lopo_inclusion_probability.tsv` |
| 09 | `09_stats_checks.py` | node vs primary top genes, epithelial cells per tumour and adjacent sample | two tables |
| 10 | `10_extra_figures.py` | overview schematic, UMAP before and after Harmony, composition bars, CNV heatmaps | figures |
| 11 | `11_lab_patient.py` | the lab patient read from the atlas: composition, neighbours, CNV, sub-clusters, SPP1 | `patient_WNX004_*` |
| 11b | `11b_lab_patient_checks.py` | follow-up checks of the lab patient | `patient_WNX004_*` |

Steps 01 and 04 have a per-dataset part, so their datasets can run as parallel Slurm jobs. Step 02 collects the QC jobs, and `04 --merge` collects the CNV jobs. Run without arguments, both steps handle every dataset in one process.

Step 06 clusters at three resolutions and stops there. Steps 07 to 11b exit with a message until `subclusters.main_resolution` in `config/params.yaml` names one of them. The tables `epithelial_subclusters_by_resolution.tsv` and `epithelial_subclusters_summary.tsv` give, per resolution and cluster, the cells, the number of patients, the largest single-patient share, the share of malignant-like cells and the condition mix.

`list_datasets.py` prints the datasets of the current run, and `validate_metadata.py` and `build_reports.sh` are helpers outside the pipeline.

## Running on the cluster

The Slurm files in `slurm/` run one step each on the `ws-ia` partition with the project Python, log to `<project>/logs/rerun_20261209/` and accept the usual `sbatch` overrides of CPUs, memory and time. Submit from `<project>/code/`, one stage after the other:

```bash
cd /l/users/sevinch.zoda/schub/projects/cervical-atlas/code
PY=/l/users/sevinch.zoda/schub/envs/cervical-atlas/current/venv/bin/python
sbatch scripts/slurm/00_sample_table.sbatch
for ds in $($PY scripts/list_datasets.py); do sbatch -J atlas01_$ds scripts/slurm/01_qc.sbatch $ds; done
sbatch scripts/slurm/02_qc_figures.sbatch
sbatch scripts/slurm/03_integrate.sbatch
for ds in $($PY scripts/list_datasets.py); do sbatch -J atlas04cnv_$ds scripts/slurm/04_cnv.sbatch $ds; done
sbatch scripts/slurm/04_merge.sbatch
sbatch scripts/slurm/05_tumor_call_checks.sbatch
sbatch scripts/slurm/06_epithelial_subclusters.sbatch
```

Wait for each stage to finish before the next, or chain them with `--dependency=afterok:<job ids>`. The per-user limit on `ws-ia` is 2 running jobs, so the per-dataset jobs queue two at a time. After step 06, set `subclusters.main_resolution`, reinstall the config, and run 07, 08, 09, 10, 11 and 11b the same way.

## Twin run

A twin run sends a small subset through every step before the full run: 1,500 QC-passing cells per sample of E-MTAB-12305, PRJCA008573, GSE236738 and the lab patient, written only under `<project>/work/twin/`. The variable `ATLAS_PARAMS=config/params_twin.yaml` selects it, and `sbatch` passes it to the job:

```bash
export ATLAS_PARAMS=config/params_twin.yaml
sbatch -J twin00 --cpus-per-task=1 --mem=2G --time=00:10:00 scripts/slurm/00_sample_table.sbatch
```

The other stages follow as in the full run, with smaller requests such as `--cpus-per-task=4 --mem=32G --time=01:00:00`. The twin config sets `main_resolution: 0.8` so that steps 07 to 11b run.

## Old and new step numbers

The rerun of 2026-12-09 dropped SCP1950, Fan 2023, scVI/scANVI, the scIB benchmark, scArches mapping, pseudobulk DESeq2 and NMF programs. Dropped scripts are in the repository's `trash/` folder and in git history.

| Old script | New script | Fate |
|---|---|---|
| 00_build_sample_table.py | 00_build_sample_table.py | edited |
| 01_load_qc.py | 01_load_qc.py | edited |
| 01b_qc_figures.py | 02_qc_figures.py | renamed, edited |
| 02_integrate.py | 03_integrate.py | renamed, rewritten (Harmony) |
| 03_embed_benchmark.py | neighbours, UMAP and clustering moved to 03, before/after UMAP to 10 | trashed |
| 03b_benchmark_only.py | - | trashed |
| 04_annotate_malignant.py | 04_annotate_malignant.py | edited |
| 05_programs.py | 06_epithelial_subclusters.py (new code) | trashed |
| 06_metastasis_precancer.py | 07_metastasis_precancer.py | renamed, edited |
| 07_mapping_test.py | - | trashed |
| 08_replot_umaps.py | figures come from 03 and 10 | trashed |
| 09_extra_figures.py | 10_extra_figures.py | renamed, edited |
| 10_robust_stats.py | 08_robust_stats.py | renamed, scCODA part kept |
| 11_tumor_call_checks.py | 05_tumor_call_checks.py | renamed, edited |
| 11_validate_cna_signature.py | merged into 05 | trashed |
| 12_program_baselines.py, 13_program_variants.py, 14_cnmf_check.py | - | trashed |
| 15_mapping_uncertainty.py | - | trashed |
| 16_stats_checks.py | 09_stats_checks.py | renamed, edited |
| 17_fan_file_checks.py, 18_fan_caller_check.py | - | trashed |
| 19_clean_programs.py, 19b_clean_programs_v3.py | - | trashed |
| 20_fan_label_transfer.py | - | trashed |
| 21_mapping_ood.py, 21b_mapping_unseen_lineage_removed.py | - | trashed |
| 22_cnmf_more_tumours.py | - | trashed |
| 23_lab_patient.py | 11_lab_patient.py | renamed, rewritten (patient read from the atlas) |
| 23b_lab_patient_checks.py | 11b_lab_patient_checks.py | renamed, edited |
