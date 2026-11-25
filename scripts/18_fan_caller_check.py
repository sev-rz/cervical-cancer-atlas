"""Step 18 (CPU): test our tumour-cell caller on Fan et al. 2023's public processed scRNA-seq (ScienceDB). Fan's 'tumor' flag (Y/N) comes from
copy-number inference against healthy-donor epithelium validated with WES, so it is the best available truth.
Two readings of OUR method on Fan's epithelial cells: (A) immune/stromal reference (our main call); (B) half of the healthy-donor epithelium as reference.
Cutoff = 95th percentile of the smoothed burden of normal (healthy-donor) epithelium. Fan's matrix is log-normalised, so no normalisation is repeated."""
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import anndata as ad
from sklearn.decomposition import PCA
from sklearn.metrics import cohen_kappa_score, roc_auc_score
from sklearn.neighbors import NearestNeighbors

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from cervatlas import load_params, project_paths
from cervatlas.malignant import _chrom_key, ensure_gtf, gene_positions, infer_cnv

params = load_params(); P = project_paths(params); tab = P["results"] / "tables"
f = P["raw"] / "FAN2023_sciencedb" / "all_scRNAseq.h5ad.new"
a = ad.read_h5ad(f)
o = a.obs
epi = np.flatnonzero((o["cell_type_l0"] == "epi").values)
rng = np.random.default_rng(0)
nonepi = np.flatnonzero((o["cell_type_l0"] != "epi").values)
print("epithelial", len(epi), "non-epithelial", len(nonepi), "tumour flag Y among epithelial", int((o.iloc[epi]["tumor"] == "Y").sum()), flush=True)
gtf = ensure_gtf(P["interim"] / "gencode.v44.basic.annotation.gtf.gz"); pos = gene_positions(gtf)


def burden(idx_test, idx_ref):
    idx = np.concatenate([idx_test, idx_ref]); b = a[idx]
    X = b.X.toarray().astype(np.float32) if hasattr(b.X, "toarray") else np.asarray(b.X, dtype=np.float32)
    ok = np.isin(b.var_names, pos.index) & ((X > 0).mean(0) >= max(0.01, 20 / len(idx)))
    X = X[:, ok]; names = b.var_names[ok]; p = pos.loc[names]
    order = np.lexsort((p["start"].values, np.array([_chrom_key(c) for c in p["chromosome"]])))
    chrom = np.asarray(p["chromosome"].values[order]).astype(str); X = X[:, order]
    keep = ~np.isin(chrom, ["chrX", "chrY"]); X, chrom = X[:, keep], chrom[keep]
    ref_mask = np.zeros(len(idx), bool); ref_mask[len(idx_test):] = True
    S = infer_cnv(X, chrom, ref_mask, window=250)
    bur = np.abs(S).mean(1)
    Z = PCA(n_components=30, svd_solver="randomized", random_state=0).fit_transform(S)
    nn = NearestNeighbors(n_neighbors=15).fit(Z).kneighbors(Z, return_distance=False)
    return bur[nn].mean(1)[: len(idx_test)]


hd = epi[(o.iloc[epi]["group"] == "HD").values]
rows, per = [], []
ref_a = rng.choice(nonepi, min(8000, len(nonepi)), replace=False)
res = {}
res["A_immune_stromal_reference"] = (epi, burden(epi, ref_a)); print("A done", flush=True)
perm = rng.permutation(hd); ref_b, hd_test = perm[: len(perm) // 2], perm[len(perm) // 2:]
test_b = np.concatenate([np.setdiff1d(epi, ref_b)])
res["B_healthy_epithelium_reference"] = (test_b, burden(test_b, ref_b)); print("B done", flush=True)
for name, (idx, bur) in res.items():
    d = o.iloc[idx][["sample", "group", "tumor", "cell_type_l1"]].copy(); d["burden"] = bur
    thr = float(np.percentile(d.loc[d["group"] == "HD", "burden"], 95)); d["call"] = d["burden"] > thr; normal = d[d["group"] == "HD"]
    d.to_parquet(P["interim"] / f"fan_caller_burden_{name}.parquet")
    y = (d["tumor"] == "Y").values
    r = {"method": name, "epithelial_cells": len(d), "fan_tumor_Y": int(y.sum()), "cutoff": thr, "auc_vs_fan_flag": roc_auc_score(y, d["burden"]),
         "recall_of_fan_tumor": float(d.loc[y, "call"].mean()), "precision": float(y[d["call"].values].mean()), "agreement": float((d["call"].values == y).mean()),
         "kappa": cohen_kappa_score(y, d["call"].values), "called_in_healthy_epithelium": float(normal["call"].mean())}
    rows.append(r); print(r, flush=True)
    t = d.groupby("sample").agg(cells=("call", "size"), fan_tumor=("tumor", lambda s: float((s == "Y").mean())), our_call=("call", "mean")); t["method"] = name; per.append(t.reset_index())
pd.DataFrame(rows).to_csv(tab / "fan_caller_check_summary.tsv", sep="\t", index=False)
pd.concat(per).to_csv(tab / "fan_caller_check_by_sample.tsv", sep="\t", index=False); print("done", flush=True)
