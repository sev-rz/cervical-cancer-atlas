# Sandoval TA et al. Cancer Res 2026;86:1639 (doi 10.1158/0008-5472.CAN-25-3776; PMC13007708) - GSE297041
Read status: Introduction, Methods (cohorts, scRNA processing, CellChat), and legends read; results on tumor-cell sub-clustering and communication skimmed.
Design: two longitudinally sampled chemoradiation cohorts (cohort 1: 15 patients with HPV genotypes and ancestry; samples before, during and after therapy), scRNA-seq plus mouse models and flow cytometry; HPV16/18/45 expression read directly from single-cell reads ("HPV enrichment mapping").
Methods: Cell Ranger 3.1.0 GRCh38; Seurat 3.1.2 ("stringent filtering" without thresholds in the text); marker annotation; Wilcoxon; ssGSEA; CellChat; legends show one dot per patient in violins.
Relevance: treated samples (flag, naive-only comparisons); public processed Seurat object; HPV quantification is feasible only with raw reads.
