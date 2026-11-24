"""Step 11 (CPU): independent checks of the tumour-cell calls (proposals 1 and 4 of the literature review).
 (a) normal-epithelium reference: half of the normal epithelium of a dataset is the reference, the other half is tested with the tumour cells;
     threshold = 95th percentile of the tested normal half;
 (b) arm-level cervical-cancer signature (gain 1q, 3q, 18; loss 3p, 5, 13; Li and Hua 2022, Wang 2025), threshold = 95th percentile of pooled normal epithelium;
 (c) per-sample purity, reference-cell counts and a tumour-to-reference imbalance flag; (d) agreement between methods and a consensus call."""
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
from sklearn.metrics import cohen_kappa_score, roc_auc_score

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from cervatlas import load_params, project_paths
from cervatlas.malignant import cnv_burden, cnv_signal, ensure_gtf

params = load_params(); P = project_paths(params); tab = P["results"] / "tables"
a = sc.read_h5ad(P["processed"] / "atlas_final.h5ad"); o = a.obs
NORMAL = ["normal_healthy", "normal_adjacent", "HPV_infected_normal"]
REF = ["T_NK", "B_plasma", "myeloid", "endothelial", "fibroblast", "smooth_muscle_pericyte", "mast"]
CEN = {"chr1": 123.4e6, "chr3": 91.0e6}
GAIN, LOSS = [("chr1", "q"), ("chr3", "q"), ("chr18", None)], [("chr3", "p"), ("chr5", None), ("chr13", None)]
gtf = ensure_gtf(P["interim"] / "gencode.v44.basic.annotation.gtf.gz")
epi_idx = o.index[o["lineage"] == "epithelial"]
cells = pd.DataFrame(index=epi_idx)
cells["immune_ref"] = (o.loc[epi_idx, "epi_class"] == "malignant_like").values
cells["normal_ref_score"] = np.nan; cells["normal_ref_call"] = np.nan; cells["sig_score"] = np.nan
rng = np.random.default_rng(0); rows = []


def arm(chrom, start, ch, arm_):
    m = chrom == ch
    if arm_ == "q": m &= start >= CEN[ch]
    if arm_ == "p": m &= start < CEN[ch]
    return m


# ---- (a) normal-epithelium reference
for ds in sorted(o["dataset"].unique()):
    sub = a[(a.obs["dataset"] == ds).values].copy()
    ep = sub.obs[sub.obs["lineage"] == "epithelial"]
    nor = ep[ep["condition"].isin(NORMAL)]
    if len(nor) < 400:
        print("normal-reference skipped (too few normal epithelial cells):", ds, len(nor), flush=True); continue
    perm = rng.permutation(nor.index.values); A = set(perm[: len(perm) // 2]); B = perm[len(perm) // 2:]
    lin2 = sub.obs["lineage"].astype(str).copy(); lin2[lin2.index.isin(A)] = "ref_epi"; sub.obs["lin2"] = lin2.values
    out = cnv_burden(sub, gtf, ["ref_epi"], lineage_key="lin2")
    if out is None: continue
    names, _, smooth = out
    s = pd.Series(smooth, index=names); thr = float(np.percentile(s.loc[B], 95))
    cells.loc[names, "normal_ref_score"] = s.values; cells.loc[names, "normal_ref_call"] = (s.values > thr).astype(float)
    t = cells.loc[names].join(o[["condition"]])
    for cond, g in t.groupby("condition", observed=True):
        rows.append({"dataset": ds, "condition": cond, "cells": len(g), "malignant_immune_ref": g["immune_ref"].mean(), "malignant_normal_ref": g["normal_ref_call"].mean(),
                     "agreement": (g["immune_ref"].astype(float) == g["normal_ref_call"]).mean(),
                     "kappa": cohen_kappa_score(g["immune_ref"], g["normal_ref_call"].astype(bool)) if g["immune_ref"].nunique() > 1 and g["normal_ref_call"].nunique() > 1 else np.nan,
                     "reference_cells": len(A), "threshold": thr})
    print("normal-reference done", ds, "reference", len(A), "threshold", round(thr, 5), flush=True)
pd.DataFrame(rows).to_csv(tab / "tumor_call_normal_reference.tsv", sep="\t", index=False)

# ---- (b) arm-level signature
for ds in sorted(o["dataset"].unique()):
    sub = a[(a.obs["dataset"] == ds).values]
    samples = list(sub.obs.loc[sub.obs["lineage"] == "epithelial", "sample_id"].unique())
    out = cnv_signal(sub, gtf, REF, samples, per_sample=500, return_pos=True)
    if out is None: continue
    S, names, chrom, nref, start = out; nepi = len(names) - nref
    g = np.zeros(nepi, dtype=np.float32)
    for ch, ar in GAIN:
        m = arm(chrom, start, ch, ar); g += S[:nepi, m].mean(1) if m.any() else 0
    for ch, ar in LOSS:
        m = arm(chrom, start, ch, ar); g -= S[:nepi, m].mean(1) if m.any() else 0
    cells.loc[names[:nepi], "sig_score"] = g
    print("signature done", ds, nepi, flush=True)
j = cells.join(o[["condition", "dataset", "sample_id", "author_cell_type"]])
nsig = j[j["condition"].isin(NORMAL) & j["sig_score"].notna()]
thr_sig = float(np.percentile(nsig["sig_score"], 95)); print("signature threshold", thr_sig, "from", len(nsig), "normal cells", flush=True)
cells["sig_call"] = np.where(cells["sig_score"].notna(), (cells["sig_score"] > thr_sig).astype(float), np.nan)
j = cells.join(o[["condition", "dataset", "sample_id", "author_cell_type"]])
val = []
for ds, g in j[j["sig_score"].notna()].groupby("dataset"):
    nor, mal = g[g["condition"].isin(NORMAL)], g[g["immune_ref"]]
    low = g[~g["immune_ref"] & ~g["condition"].isin(NORMAL)]
    r = {"dataset": ds, "n_normal": len(nor), "n_malignant_like": len(mal), "n_tumor_cnv_low": len(low)}
    if len(nor) and len(mal): r["auc_malignant_vs_normal"] = roc_auc_score(np.r_[np.zeros(len(nor)), np.ones(len(mal))], np.r_[nor["sig_score"], mal["sig_score"]])
    if len(low) and len(mal): r["auc_malignant_vs_tumor_cnvlow"] = roc_auc_score(np.r_[np.zeros(len(low)), np.ones(len(mal))], np.r_[low["sig_score"], mal["sig_score"]])
    r["share_called_by_signature_among_malignant_like"] = float(mal["sig_call"].mean()) if len(mal) else np.nan
    r["share_called_by_signature_among_normal"] = float(nor["sig_call"].mean()) if len(nor) else np.nan
    val.append(r)
pd.DataFrame(val).to_csv(tab / "cna_signature_validation.tsv", sep="\t", index=False)
sc_ = j[(j["dataset"] == "SCP1950") & j["sig_score"].notna()]
auth = (sc_["author_cell_type"] == "malignant cell")
res = {"n": len(sc_), "n_author_malignant": int(auth.sum()),
       "auc_signature_author_malignant_vs_other_epithelial": roc_auc_score(auth, sc_["sig_score"]),
       "auc_signature_immuneref_call": roc_auc_score(sc_["immune_ref"], sc_["sig_score"])}
pd.Series(res).to_csv(tab / "cna_signature_scp1950_authors.tsv", sep="\t", header=False); print(res, flush=True)

# ---- (c) purity and imbalance, (d) consensus
nonepi = o[o["lineage"] != "epithelial"].groupby("sample_id", observed=True).size()
pur = j.groupby("sample_id", observed=True).agg(dataset=("dataset", "first"), condition=("condition", "first"), epithelial=("immune_ref", "size"), malignant_like=("immune_ref", "sum"),
                                                sig_cells=("sig_score", "count"), sig_called=("sig_call", "sum"), normal_ref_called=("normal_ref_call", "mean"))
pur["purity_immune_ref"] = pur["malignant_like"] / pur["epithelial"]; pur["purity_signature"] = pur["sig_called"] / pur["sig_cells"].replace(0, np.nan)
pur["reference_nonepithelial_cells"] = nonepi.reindex(pur.index).fillna(0).astype(int)
pur["epithelial_to_reference_ratio"] = pur["epithelial"] / pur["reference_nonepithelial_cells"].replace(0, np.nan)
pur["imbalance_flag"] = (pur["reference_nonepithelial_cells"] < 100) | (pur["epithelial_to_reference_ratio"] > 10)
pur.to_csv(tab / "sample_purity_and_reference.tsv", sep="\t")
votes = cells[["immune_ref", "normal_ref_call", "sig_call"]].astype(float)
cells["n_methods"] = votes.notna().sum(1); cells["n_votes"] = votes.sum(1, skipna=True)
cells["consensus_call"] = np.where(cells["n_methods"] >= 2, cells["n_votes"] >= 2, cells["immune_ref"])
cells.to_parquet(P["interim"] / "tumor_calls_by_method.parquet")
c = cells.join(o[["condition"]]); cc = c.groupby("condition", observed=True).agg(cells=("immune_ref", "size"), immune_ref=("immune_ref", "mean"), consensus=("consensus_call", "mean"))
cc.to_csv(tab / "tumor_call_consensus_by_condition.tsv", sep="\t"); print(cc.round(3).to_string(), flush=True); print(pur[["epithelial", "purity_immune_ref", "purity_signature", "reference_nonepithelial_cells", "imbalance_flag"]].round(2).to_string(), flush=True)
print("done", flush=True)
