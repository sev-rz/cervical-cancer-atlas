"""Step 16 (CPU): statistics. Keep pseudobulk, mixed model and leave-one-patient-out (step 10); here:
 (a) cell-level Wilcoxon p-values for node versus primary are KEPT and reported (labelled exploratory, one patient: cells are not independent);
 (b) the number of epithelial cells per tumour/adjacent sample (only FUD_N1 and FUD_N2 have adjacent epithelium, so a lower min_cells adds no sample).
A first version of (b) pooled all tumours against the two adjacent samples and confounded dataset with condition; it was removed."""
import sys
import warnings
from pathlib import Path

import pandas as pd
import scanpy as sc

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from cervatlas import load_params, project_paths

params = load_params(); P = project_paths(params); tab = P["results"] / "tables"
w = pd.read_csv(tab / "L1_vs_T4_DE_exploratory.tsv", sep="\t")
w = w.rename(columns={"names": "gene", "scores": "wilcoxon_z", "logfoldchanges": "log2fc_node_vs_primary", "pvals": "p_value", "pvals_adj": "p_adj"})
print("cell-level Wilcoxon, node vs primary:", len(w), "genes,", int((w["p_adj"] < 0.05).sum()), "with adjusted p < 0.05,", int((w["p_adj"] < 0.001).sum()), "below 0.001", flush=True)
w = w[w["log2fc_node_vs_primary"].abs() < 10]          # drop near-zero-expression genes with huge fold changes
top = pd.concat([w.sort_values("wilcoxon_z", ascending=False).head(15).assign(direction="higher in node"),
                 w.sort_values("wilcoxon_z").head(15).assign(direction="higher in primary")])
top.to_csv(tab / "L1_vs_T4_wilcoxon_top_genes_with_pvalues.tsv", sep="\t", index=False)
print(top[["gene", "wilcoxon_z", "log2fc_node_vs_primary", "p_value", "p_adj", "direction"]].head(8).to_string(), flush=True)

a = sc.read_h5ad(P["processed"] / "atlas_final.h5ad", backed="r")
o = a.obs[a.obs["condition"].isin(["tumor", "normal_adjacent"]) & (a.obs["lineage"] == "epithelial")]
cnt = o.groupby(["sample_id", "patient_id", "condition", "dataset"], observed=True).size().rename("epithelial_cells").reset_index()
cnt.to_csv(tab / "epithelial_cells_per_sample_tumor_adjacent.tsv", sep="\t", index=False); print(cnt.to_string(), flush=True)
print("done", flush=True)
