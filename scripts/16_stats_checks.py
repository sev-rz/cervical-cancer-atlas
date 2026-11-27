"""Step 16 (CPU): statistics (proposal 2). Keep pseudobulk, mixed model and leave-one-patient-out (step 10); here:
 (a) cell-level Wilcoxon p-values for node versus primary are KEPT and reported (labelled exploratory, one patient);
 (b) pseudobulk tumour versus adjacent with a lower minimum cell count, to bring small normal samples back in."""
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
import scipy.stats as st

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from cervatlas import load_params, project_paths
from cervatlas.stats import paired_deseq, pseudobulk

params = load_params(); P = project_paths(params); tab = P["results"] / "tables"
w = pd.read_csv(tab / "L1_vs_T4_DE_exploratory.tsv", sep="\t")
w = w.rename(columns={"names": "gene", "logfoldchanges": "log2fc_node_vs_primary", "pvals": "p_value", "pvals_adj": "p_adj_bonferroni_or_bh"})
sig = w[w["p_adj_bonferroni_or_bh"] < 0.05]
print("cell-level Wilcoxon, node vs primary:", len(w), "genes,", len(sig), "with adjusted p < 0.05", flush=True)
top = pd.concat([w.sort_values("log2fc_node_vs_primary").tail(15), w.sort_values("log2fc_node_vs_primary").head(15)])
top.to_csv(tab / "L1_vs_T4_wilcoxon_top_genes_with_pvalues.tsv", sep="\t", index=False)
print(top[["gene", "log2fc_node_vs_primary", "p_value", "p_adj_bonferroni_or_bh"]].head(8).to_string(), flush=True)

a = sc.read_h5ad(P["processed"] / "atlas_final.h5ad")
sub = a[a.obs["condition"].isin(["tumor", "normal_adjacent"]).values & (a.obs["lineage"] == "epithelial").values].copy()
cnt_all = sub.obs.groupby(["sample_id", "patient_id", "condition", "dataset"], observed=True).size().rename("epithelial_cells").reset_index()
cnt_all.to_csv(tab / "epithelial_cells_per_sample_tumor_adjacent.tsv", sep="\t", index=False); print(cnt_all.to_string(), flush=True)
# the earlier min_cells sensitivity (all tumours vs the two adjacent samples) confounded dataset with condition and was removed;
# only FUD_N1 and FUD_N2 have adjacent epithelium, so lowering min_cells adds no sample (see epithelial_cells_per_sample_tumor_adjacent.tsv)
print("done", flush=True)
