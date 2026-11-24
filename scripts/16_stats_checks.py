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
rows = []
base = pd.read_csv(tab / "pseudobulk_epithelium_tumor_vs_adjacent.tsv", sep="\t", index_col=0)
for mc in (100, 50, 20):
    both = cnt_all[cnt_all["epithelial_cells"] >= mc]
    pats = both.groupby("patient_id")["condition"].nunique()
    use = sub[sub.obs["patient_id"].isin(pats[pats == 2].index.tolist() + both[both["condition"] == "tumor"]["patient_id"].tolist()).values & sub.obs["dataset"].isin(["E-MTAB-12305", "GSE208653", "GSE168652", "S-BSST1035", "GSE197461"]).values]
    cnt, ncell = pseudobulk(use, "sample_id", min_cells=mc)
    meta = use.obs.groupby("sample_id", observed=True)[["patient_id", "condition"]].first().loc[cnt.index].astype(str)
    if meta["condition"].nunique() < 2: continue
    try:
        r = paired_deseq(cnt, meta, ["condition", "tumor", "normal_adjacent"])
    except Exception as ex:
        print("fail", mc, type(ex).__name__, str(ex)[:150], flush=True); continue
    s = r.index[r["padj"] < 0.05]; common = r.index.intersection(base.index)
    rows.append({"min_cells": mc, "samples": len(cnt), "tumor": int((meta.condition == "tumor").sum()), "adjacent": int((meta.condition == "normal_adjacent").sum()),
                 "patients": meta.patient_id.nunique(), "genes_tested": len(r), "significant": len(s), "spearman_lfc_vs_main": st.spearmanr(r.loc[common, "log2FoldChange"], base.loc[common, "log2FoldChange"])[0],
                 "overlap_with_main_significant": len(set(s) & set(base.index[base["padj"] < 0.05]))})
    r.to_csv(tab / f"pseudobulk_epithelium_tumor_vs_adjacent_mincells{mc}.tsv", sep="\t"); print(rows[-1], flush=True)
pd.DataFrame(rows).to_csv(tab / "pseudobulk_min_cells_sensitivity.tsv", sep="\t", index=False); print("done", flush=True)
