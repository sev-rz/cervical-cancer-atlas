"""Step 12 (CPU): program checks (proposal 3 of the literature review).
 (a) score the Fan and our programs in ALL epithelial cells, so normal epithelium gives a baseline (is MP6 tumour-specific?);
 (b) save every program score per cell (not only the winner); (c) rescore with a rank-based method (AUCell, decoupler) and compare assignments."""
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
from sklearn.metrics import roc_auc_score

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from cervatlas import load_params, project_paths
from cervatlas.annotate import lognorm_copy
from cervatlas.programs import assign_program, score_programs

params = load_params(); P = project_paths(params); tab = P["results"] / "tables"
a = sc.read_h5ad(P["processed"] / "atlas_final.h5ad")
epi = a[(a.obs["lineage"] == "epithelial").values].copy(); del a
e = lognorm_copy(epi); e.obs = epi.obs.copy()
NORMAL = ["normal_healthy", "normal_adjacent", "HPV_infected_normal"]
fan = pd.read_csv("config/reference_programs/fan2023_nmf_mp.csv", index_col=0)
sets = {"fan": {c: fan[c].dropna().tolist() for c in fan.columns}}
ours = pd.read_csv(tab / "meta_programs_ours.tsv", sep="\t"); sets["ours"] = {c: ours[c].dropna().tolist() for c in ours.columns}
o = e.obs
group = np.where(o["condition"].isin(NORMAL), "normal_epithelium", np.where(o["epi_class"] == "malignant_like", "tumor_malignant_like", "other_epithelium"))
group = np.where((group == "other_epithelium") & o["condition"].isin(["tumor", "LN_metastasis"]), "tumor_cnv_low", group)
o["group"] = group
cp = P["interim"] / "tumor_calls_by_method.parquet"
if cp.exists():
    cons = pd.read_parquet(cp)["consensus_call"].reindex(o.index).fillna(False).astype(bool)
    o["group_consensus"] = np.where(o["condition"].isin(NORMAL), "normal_epithelium", np.where(cons & o["condition"].isin(["tumor", "LN_metastasis"]), "tumor_consensus_malignant", "other"))
percell = pd.DataFrame(index=o.index)
out_rows, share_rows, auc_rows = [], [], []
for pref, progs in sets.items():
    score_programs(e, progs, f"{pref}all")
    cols = [f"{pref}all_{k}" for k in progs if f"{pref}all_{k}" in e.obs]
    S = e.obs[cols].copy(); S.columns = [c.replace(f"{pref}all_", "") for c in cols]
    percell[[f"{pref}_{c}" for c in S.columns]] = S.values; percell[f"{pref}_assigned"] = assign_program(S).values
    for g, d in S.groupby(o["group"]): out_rows.append(pd.concat([d.mean().rename(lambda c: f"{pref}_{c}"), pd.Series({"group": g, "cells": len(d), "method": "score_genes"})]))
    t = pd.crosstab(o["group"], percell[f"{pref}_assigned"], normalize="index"); t.insert(0, "set", pref); t.insert(1, "method", "score_genes"); share_rows.append(t.reset_index())
    nm, mal = (o["group"] == "normal_epithelium").values, (o["group"] == "tumor_malignant_like").values
    for c in S.columns:
        y = np.r_[np.zeros(nm.sum()), np.ones(mal.sum())]; x = np.r_[S.loc[nm, c], S.loc[mal, c]]
        auc_rows.append({"set": pref, "program": c, "method": "score_genes", "auc_tumor_malignant_vs_normal": roc_auc_score(y, x), "mean_normal": S.loc[nm, c].mean(), "mean_malignant": S.loc[mal, c].mean()})
    print("score_genes done", pref, flush=True)
# ---- rank-based (AUCell)
import decoupler as dc
for pref, progs in sets.items():
    net = pd.DataFrame([(k, g, 1.0) for k, v in progs.items() for g in v if g in e.var_names], columns=["source", "target", "weight"])
    dc.mt.aucell(e, net, tmin=5, verbose=False)
    R = e.obsm["score_aucell"].copy(); R = pd.DataFrame(np.asarray(R), index=e.obs_names, columns=list(e.obsm["score_aucell"].columns) if hasattr(e.obsm["score_aucell"], "columns") else None)
    percell[[f"{pref}_aucell_{c}" for c in R.columns]] = R.values; percell[f"{pref}_aucell_top"] = R.idxmax(1).values
    t = pd.crosstab(o["group"], percell[f"{pref}_aucell_top"], normalize="index"); t.insert(0, "set", pref); t.insert(1, "method", "aucell_top"); share_rows.append(t.reset_index())
    for c in R.columns:
        y = np.r_[np.zeros(nm.sum()), np.ones(mal.sum())]; x = np.r_[R.loc[nm, c], R.loc[mal, c]]
        auc_rows.append({"set": pref, "program": c, "method": "aucell", "auc_tumor_malignant_vs_normal": roc_auc_score(y, x), "mean_normal": R.loc[nm, c].mean(), "mean_malignant": R.loc[mal, c].mean()})
    m = mal & (percell[f"{pref}_assigned"] != "unresolved").values
    ag = (percell.loc[m, f"{pref}_assigned"].values == percell.loc[m, f"{pref}_aucell_top"].values).mean()
    print(f"{pref}: share of resolved malignant-like cells where score_genes winner = AUCell top program: {ag:.3f}", flush=True)
    pd.Series({"set": pref, "agreement_scoregenes_vs_aucell_top": ag}).to_csv(tab / f"program_rank_agreement_{pref}.tsv", sep="\t", header=False)
pd.DataFrame(out_rows).to_csv(tab / "program_baseline_mean_scores.tsv", sep="\t", index=False)
pd.concat(share_rows).to_csv(tab / "program_assignment_share_by_group.tsv", sep="\t", index=False)
pd.DataFrame(auc_rows).to_csv(tab / "program_auc_tumor_vs_normal.tsv", sep="\t", index=False)
percell.join(o[["sample_id", "condition", "dataset", "epi_class", "group"]]).to_parquet(P["processed"] / "program_scores_epithelium_per_cell.parquet")
print(pd.DataFrame(auc_rows).round(3).to_string(), flush=True); print("done", flush=True)
