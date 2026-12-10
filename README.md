# Cervical cancer single-cell atlas

A single-cell RNA atlas of the cervix that runs from normal tissue through precancer (CIN, HSIL) to untreated and treated tumors and one lymph-node metastasis. It integrates 69 samples from eight public datasets with one sample of the Zhao lab. Most of its thresholds come from the papers of those datasets, and `config/params.yaml` names the source of each one (a paper, a user decision or a tool default). Private repository of the Zhao lab. Author: Sevinch Rakhmon-Zoda.

## Data

| Dataset | Paper | Samples | Conditions | Chemistry |
|---|---|---|---|---|
| E-MTAB-12305 | Li et al. 2022 and Li & Hua 2022, Front Immunol | 10 | 3 adjacent normal, 2 HSIL, 4 tumor, 1 lymph-node metastasis | 10x 3′ |
| S-BSST1035 | Li et al. 2023, J Med Virol | 3 | 3 adenocarcinoma | 10x 3′ |
| GSE168652 | Li et al. 2021, Mol Ther Nucleic Acids | 2 | 1 tumor and its adjacent normal | 10x 3′ |
| GSE197461 | Qu et al. 2023, Cancer Commun | 8 | 8 tumor (3 squamous, 5 adenocarcinoma) | 10x 5′ |
| GSE208653 | Guo et al. 2023, Clin Transl Med | 9 | 2 normal, 2 HPV-infected normal, 2 HSIL, 3 tumor | 10x, kit not stated |
| PRJCA008573 | Liu et al. 2023, Sci Adv | 13 | 3 normal, 2 CIN, 8 tumor | 10x 3′ v3, cells FACS-sorted |
| GSE236738 | Dai et al. 2024, Cell Rep Med | 6 | 3 tumor before and 3 after chemoradiotherapy | 10x 3′ |
| GSE297041 | Sandoval et al. 2026, Cancer Res | 18 | 9 tumor before and 9 during chemoradiation | 10x, kit not stated |
| LAB_WNX004 | none (lab-internal) | 1 | one lab sample | BD Rhapsody WTA |

`metadata/samples.tsv` has one row per sample and `metadata/sources.tsv` one row per dataset, with the accession, the access terms and the download notes. Treated tumors are integrated but kept out of every test, and PRJCA008573 stays out of the composition tests because its cells were sorted by compartment before sequencing. The three PRJCA008573 normal samples are ectocervix from patients with endometrial cancer. E-MTAB-11948 and the three squamous samples of S-BSST1035 are the same files as E-MTAB-12305 samples, so each sample is counted once. GSE171894 is listed but not used, because its deposit holds only normalized values.

The data live on the MBZUAI cluster, in the project folder that `paths.project` in `config/params.yaml` names, and nothing large is committed. The lab sample is restricted: its data stay on the cluster, and this repository holds only aggregate figures and tables of it.

## Pipeline

Each step is one script in `scripts/`, runs on CPU and reads its settings from `config/params.yaml`.

| Step | What it does |
|---|---|
| 00 | builds the sample table |
| 01 | loads every sample and applies quality control (one job per dataset) |
| 02 | collects the QC tables and draws the QC figures |
| 03 | merges the samples, integrates them with Harmony (batch = dataset), clusters with Louvain and draws the UMAP |
| 04 | assigns a lineage per cluster and calls malignant-like cells from inferred copy number (one job per dataset, then a merge) |
| 05 | checks the tumor calls against an arm-level copy-number signature and estimates purity per sample |
| 06 | sub-clusters all epithelial cells at resolutions 0.2, 0.6 and 0.8 |
| 07 | composition, node versus primary, precancer, malignant versus non-malignant epithelium, scCODA |
| 08 | repeats scCODA with each patient left out |
| 09 | statistics checks of the node-versus-primary genes and the epithelial counts |
| 10 | extra figures: overview, UMAP before and after Harmony, composition bars, CNV heatmaps |
| 11 | reads the lab sample from the atlas: composition, neighbors, copy number, sub-clusters |
| 11b | follow-up checks of the lab sample |
| 12 | node-primary copy-number subclones (exploratory, one patient) |

## Running it

The steps run as Slurm jobs on the cluster, from a copy of this repository in the project folder. `scripts/README.md` gives the order, the `sbatch` commands and a small twin run that tests every step on a subset first. `workflow/Snakefile` holds the same steps as Snakemake rules (`workflow/README.md`).

`scripts/build_reports.sh` rebuilds the report PDFs with tectonic. The pre-commit hook in `.githooks/` runs it once `git config core.hooksPath .githooks` is set.

## Results

- The atlas report: [`docs/report/pdf/cervical_atlas_report.pdf`](docs/report/pdf/cervical_atlas_report.pdf), with its source, figures and small tables in `docs/report/`.
- The literature review of the dataset papers: [`docs/literature/literature_review.pdf`](docs/literature/literature_review.pdf). [`docs/literature/README.md`](docs/literature/README.md) lists the papers and their read status.
- The full tables and figures of a run stay on the cluster, in `results/` of the project folder.

## Layout

```
config/           params.yaml (settings with their sources), params_twin.yaml, marker_genes.yaml
data/             placeholders: the data live on the cluster
docs/report/      atlas report (.tex, PDF, figures, tables)
docs/literature/  literature review, paper PDFs, reading cards
docs/data_access.md  how each repository is accessed
metadata/         samples.tsv, sources.tsv, checksums, references.bib
scripts/          pipeline steps 00-12, Slurm files in scripts/slurm/
src/cervatlas/    code shared by the steps
tests/            pytest tests
workflow/         the steps as a Snakefile
agent_notes/      working notes of the analysis
```
