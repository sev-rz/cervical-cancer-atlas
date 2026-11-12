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
pixi run reproduce     # download open datasets, QC each, harmonize, integrate
```

Some datasets need an account or manual download (see `access` in
`metadata/sources.tsv` and `docs/data_access.md`).

## What is where

| Folder | What goes in it | Rule |
|--------|-----------------|------|
| `data/raw/<dataset_id>/` | Data exactly as downloaded | Read-only. Not committed. |
| `data/interim/` | One QC'd, standardized `.h5ad` per dataset | Regenerated. Not committed. |
| `data/processed/` | Merged / integrated atlas objects | Regenerated. Not committed. |
| `metadata/` | Dataset catalog, sources, samples, checksums, data dictionary, references | Small text files, committed. |
| `scripts/` | Python code (download, QC, harmonize) | Committed. |
| `workflow/` | Snakemake pipeline: QC → harmonize → integrate → annotate | Committed. |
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
