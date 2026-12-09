# Cervical Cancer Atlas

Integrated single-cell / single-nucleus RNA-seq atlas of cervical cancer
progression (normal cervix → CIN/HSIL → microinvasive → invasive CESC → nodal
metastasis), built from public datasets. Zhao lab. Private repository.

Author: Sevinch Rakhmon-Zoda

## Reproduce

You need [Pixi](https://pixi.prefix.dev/latest/).

```bash
pixi install
pixi run validate-metadata
pixi run reproduce     # pipeline steps 00-06 (workflow/Snakefile)
```

Some datasets need an account or manual download (see `access` in
`metadata/sources.tsv` and `docs/data_access.md`).

## Pipeline

The atlas is built on the cluster, where the data live, by the numbered
steps in `scripts/`: sample table (00), QC per dataset (01-02), Harmony
integration with Louvain clusters (03), lineages and tumour-cell calls from
inferred copy number (04-05), epithelial sub-clusters (06), metastasis,
precancer and composition analyses (07-10) and the lab patient (11, 11b).
Every step runs on CPU and reads its thresholds from `config/params.yaml`,
where each one names its dataset-paper source. `scripts/README.md` lists the
steps, the Slurm commands for a full or a twin run, and the old and new step
numbers of the 2026-12-09 rerun.

## What is where

| Folder | What goes in it | Rule |
|--------|-----------------|------|
| `data/raw/<dataset_id>/` | Data exactly as downloaded | Read-only. Not committed. |
| `data/interim/` | One QC'd `.h5ad` per sample, per-dataset QC tables and CNV signal | Regenerated. Not committed. |
| `data/processed/` | Merged / integrated atlas objects | Regenerated. Not committed. |
| `metadata/` | Dataset catalog, sources, samples, checksums, data dictionary, references | Small text files, committed. |
| `scripts/` | Pipeline steps 00-11b, Slurm files in `scripts/slurm/` | Committed. |
| `workflow/` | Snakemake version of the same steps | Committed. |
| `config/` | `params.yaml` (thresholds, integration settings), `marker_genes.yaml` | Committed. |
| `notebooks/` | Exploration | Committed, outputs cleared. |
| `results/` | Figures, tables, logs | Regenerated. Not committed. |
| `docs/` | Data-access notes, annotation decisions, meeting notes | Committed. |
| `envs/`, `containers/` | Conda export, container recipes | Committed. |

Every dataset has one `dataset_id` (e.g. `GSE168652`) used in folder names,
`sources.tsv`, `samples.tsv` and the `dataset` column of the atlas.

## Data

See `metadata/dataset_catalog.csv` (curated list with key findings) and
`metadata/sources.tsv` (accessions, access type, license, download date).
Some data are human patient data with access terms; do not share outside
the terms recorded in `sources.tsv`.
