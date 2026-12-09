"""Step 9 (CPU): (a) node versus primary, cell-level Wilcoxon (step 7, exploratory, one patient): the 15 most up- and 15 most
down-regulated significant genes (rule of config de) by the Seurat-scale fold change, with BH-adjusted p-values and the share of
cells expressing them; (b) epithelial cells per tumour and adjacent sample (the scCODA samples)."""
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
w = w.rename(columns={"names": "gene", "log2fc_seurat": "log2fc_node_vs_primary", "pct_in": "pct_node", "pct_out": "pct_primary",
                      "pvals": "p_value", "pvals_adj": "p_adj_bh"})
sig = w[w["significant"]].sort_values("log2fc_node_vs_primary", ascending=False)
print("cell-level Wilcoxon, node vs primary:", len(w), "genes,", len(sig), f"significant (|log2FC| > {params['de']['min_abs_log2fc']}, BH FDR < {params['de']['max_fdr']})", flush=True)
top = pd.concat([sig.head(15), sig[sig["log2fc_node_vs_primary"] < 0].tail(15)])
cols = ["gene", "log2fc_node_vs_primary", "pct_node", "pct_primary", "p_value", "p_adj_bh", "significant_in_thinned", "nonepithelial_marker"]
top[cols].to_csv(tab / "L1_vs_T4_wilcoxon_top_genes_with_pvalues.tsv", sep="\t", index=False)
print(top[cols].head(8).to_string(), flush=True)

a = sc.read_h5ad(P["processed"] / "atlas_final.h5ad", backed="r")
o = a.obs
sub = o[o["condition"].isin(["tumor", "normal_adjacent"]).values & (o["lineage"] == "epithelial").values]
cnt_all = sub.groupby(["sample_id", "patient_id", "condition", "dataset"], observed=True).size().rename("epithelial_cells").reset_index()
cnt_all.to_csv(tab / "epithelial_cells_per_sample_tumor_adjacent.tsv", sep="\t", index=False); print(cnt_all.to_string(), flush=True)
print("done", flush=True)
