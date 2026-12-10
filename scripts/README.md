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
| 12 | `12_node_primary_subclones.py` | node-primary copy-number subclones (exploratory, one patient: FUD_T4 and its node FUD_L1) | `node_primary_subclones_*.tsv`, `node_primary_subclones.png` |

Each step reads what the steps before it wrote: 01 reads the raw files that `samples.tsv` points to, 03 the QC'd samples, 04 `atlas_integrated.h5ad`, 05 and 06 `atlas_annotated.h5ad`, and 07 to 12 `atlas_final.h5ad`. Step 09 also reads a table of step 07.

Steps 01 and 04 have a per-dataset part, so their datasets can run as parallel Slurm jobs. Step 02 collects the QC jobs, and `04 --merge` collects the CNV jobs. Run without arguments, both steps handle every dataset in one process.

Step 06 clusters at three resolutions and stops there. Steps 07 to 11b exit with a message until `subclusters.main_resolution` in `config/params.yaml` names one of them. The tables `epithelial_subclusters_by_resolution.tsv` and `epithelial_subclusters_summary.tsv` give, per resolution and cluster, the cells, the number of patients, the largest single-patient share, the share of malignant-like cells and the condition mix.

Three helpers sit outside the pipeline. `list_datasets.py` prints the datasets of the current run. `build_reports.sh` rebuilds the report PDFs. `validate_metadata.py` is meant to check that `metadata/samples.tsv` and `metadata/sources.tsv` agree on dataset ids, but it reads a column `dataset_id` that `samples.tsv` calls `dataset`, so it stops with a KeyError.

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

Wait for each stage to finish before the next, or chain them with `--dependency=afterok:<job ids>`. The per-user limit on `ws-ia` is 2 running jobs, so the per-dataset jobs queue two at a time. After step 06, set `subclusters.main_resolution`, reinstall the config, and run 07, 08, 09, 10, 11, 11b and 12 the same way, with 09 after 07.

## Twin run

A twin run sends a small subset through every step before the full run: 1,500 QC-passing cells per sample of E-MTAB-12305, PRJCA008573, GSE236738 and the lab patient, written only under `<project>/work/twin/`. The variable `ATLAS_PARAMS=config/params_twin.yaml` selects it, and `sbatch` passes it to the job:

```bash
export ATLAS_PARAMS=config/params_twin.yaml
sbatch -J twin00 --cpus-per-task=1 --mem=2G --time=00:10:00 scripts/slurm/00_sample_table.sbatch
```

The other stages follow as in the full run, with smaller requests such as `--cpus-per-task=4 --mem=32G --time=01:00:00`. The twin config sets `main_resolution: 0.8` so that steps 07 to 11b run.

<details>
<summary>Step numbers before the rerun of 2026-12-09</summary>

Older notes, such as the literature cards, use the step numbers of the first run. The rerun dropped SCP1950, Fan 2023, scVI/scANVI, the scIB benchmark, scArches mapping, pseudobulk DESeq2 and NMF programs, and renumbered the steps that stayed:

| Old script | New script |
|---|---|
| 00_build_sample_table, 01_load_qc, 04_annotate_malignant | same number |
| 01b_qc_figures | 02_qc_figures |
| 02_integrate (neighbours, UMAP and clustering of 03_embed_benchmark added) | 03_integrate |
| 11_tumor_call_checks (with 11_validate_cna_signature) | 05_tumor_call_checks |
| 05_programs | replaced by new code in 06_epithelial_subclusters |
| 06_metastasis_precancer | 07_metastasis_precancer |
| 10_robust_stats (scCODA part) | 08_robust_stats |
| 16_stats_checks | 09_stats_checks |
| 09_extra_figures | 10_extra_figures |
| 23_lab_patient, 23b_lab_patient_checks | 11_lab_patient, 11b_lab_patient_checks |

All other old scripts (03b, 07, 08, 12 to 15, 17 to 22) were dropped. They are in the repository's `trash/` folder and in git history.

</details>
