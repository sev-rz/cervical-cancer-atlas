# Task: load treated cohorts GSE297041 (Sandoval 2026) and GSE236738 (ACKR2/CCRT) into the atlas
User request 2026-11-27: "load the treated cohorts". Agreed scope (from the reply before): download, add pre-treatment samples as untreated tumors, flag treated time points (excluded from untreated comparisons, Sandoval card 15 rule), rerun integration and downstream; every atlas number changes.
Steps: inspect GEO (formats, per-sample metadata) -> bench.fetch on cluster -> samples.tsv rows from GEO metadata only -> loaders (Seurat .rds via bench.import_seurat; RAW.tar) -> QC -> rerun steps 01..16 (+03b) -> report update -> commit/push.
Open: whether .rds keeps raw counts (needed for scVI); treated samples go into the model (flagged) but not into untreated comparisons.
