"""Step 9 (CPU): (a) node versus primary, cell-level Wilcoxon (step 7, exploratory, one patient): top genes with their BH-adjusted
p-values and the significance rule of config de; (b) epithelial cells per tumour and adjacent sample (the scCODA pairs)."""
import sys
import warnings
from pathlib import Path

import pandas as pd
import scanpy as sc

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from cervatlas import load_params, project_paths
from cervatlas.utils import main_subcluster_key

params = load_params(); main_subcluster_key(params); P = project_paths(params); tab = P["results"] / "tables"
w = pd.read_csv(tab / "L1_vs_T4_DE_exploratory.tsv", sep="\t")
w = w.rename(columns={"names": "gene", "logfoldchanges": "log2fc_node_vs_primary", "pvals": "p_value", "pvals_adj": "p_adj_bh"})
sig = w[w["significant"]]
print("cell-level Wilcoxon, node vs primary:", len(w), "genes,", len(sig), f"significant (|log2FC| > {params['de']['min_abs_log2fc']}, BH FDR < {params['de']['max_fdr']})", flush=True)
top = pd.concat([w.sort_values("log2fc_node_vs_primary").tail(15), w.sort_values("log2fc_node_vs_primary").head(15)])
top.to_csv(tab / "L1_vs_T4_wilcoxon_top_genes_with_pvalues.tsv", sep="\t", index=False)
print(top[["gene", "log2fc_node_vs_primary", "p_value", "p_adj_bh", "significant"]].head(8).to_string(), flush=True)

a = sc.read_h5ad(P["processed"] / "atlas_final.h5ad", backed="r")
o = a.obs
sub = o[o["condition"].isin(["tumor", "normal_adjacent"]).values & (o["lineage"] == "epithelial").values]
cnt_all = sub.groupby(["sample_id", "patient_id", "condition", "dataset"], observed=True).size().rename("epithelial_cells").reset_index()
cnt_all.to_csv(tab / "epithelial_cells_per_sample_tumor_adjacent.tsv", sep="\t", index=False); print(cnt_all.to_string(), flush=True)
print("done", flush=True)
