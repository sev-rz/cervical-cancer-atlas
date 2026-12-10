"""Step 4 (CPU): lineage per Louvain cluster, check against the GSE297041 authors' clusters, tumour-cell calls.
  python scripts/04_annotate_malignant.py --dataset ID   CNV signal and burden of one dataset -> data/interim/cnv/<ID>.{npy,tsv}
  python scripts/04_annotate_malignant.py --merge        threshold, Qu correlation, epi_class, tables, figures, atlas_annotated.h5ad
  python scripts/04_annotate_malignant.py                both, every dataset in one process
Tumour call: kNN-smoothed CNV burden > T (95th percentile in normal epithelium) AND Pearson r > 0.5 between the cell's CNV
signal and the mean signal of its sample's other cells above T (Qu 2023 Cancer Commun section 2.5)."""
import argparse
import sys
from pathlib import Path

import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from cervatlas import load_params, project_paths
from cervatlas.annotate import cluster_lineage, load_markers, lognorm_copy
from cervatlas.malignant import cnv_burden, cnv_correlation, ensure_gtf
from cervatlas.plots import umap_panel
from cervatlas.utils import safe_write_h5ad

NORMAL = ["normal_healthy", "normal_adjacent", "HPV_infected_normal"]
REF_LIN = ["T_NK", "B_plasma", "myeloid", "endothelial", "fibroblast", "smooth_muscle_pericyte", "mast"]
ap = argparse.ArgumentParser()
mode = ap.add_mutually_exclusive_group()
mode.add_argument("--dataset", help="compute the CNV signal and burden of this dataset only")
mode.add_argument("--merge", action="store_true", help="combine the per-dataset CNV results of earlier --dataset runs")
args = ap.parse_args()
params = load_params()
P = project_paths(params)
tc = params["tumor_call"]
fig_dir, tab_dir, cnv_dir = P["results"] / "figures", P["results"] / "tables", P["interim"] / "cnv"
for d in (fig_dir, tab_dir, cnv_dir):
    d.mkdir(parents=True, exist_ok=True)
src = P["processed"] / "atlas_integrated.h5ad"


def cnv_one(A, ds):
    """CNV signal of the epithelial cells of one dataset (reference: its non-epithelial cells). The .tsv is written last
    and marks a finished dataset; an empty .tsv marks a dataset with too few epithelial or reference cells."""
    view = A[(A.obs["dataset"] == ds).values]
    sub = view.to_memory() if A.isbacked else view
    out = cnv_burden(sub, ensure_gtf(P["gtf"]), REF_LIN, return_signal=True)
    if out is None:
        print("CNV skipped (fewer than 50 epithelial or 100 reference cells):", ds, flush=True)
        pd.DataFrame(columns=["cell", "sample_id", "burden", "burden_smooth"]).to_csv(cnv_dir / f"{ds}.tsv", sep="\t", index=False)
        return
    names, burden, smooth, S = out
    np.save(cnv_dir / f"{ds}.npy", S)
    pd.DataFrame({"cell": names, "sample_id": sub.obs.loc[names, "sample_id"].values, "burden": burden,
                  "burden_smooth": smooth}).to_csv(cnv_dir / f"{ds}.tsv", sep="\t", index=False)
    print("CNV done", ds, S.shape, flush=True)


if args.dataset:
    A = ad.read_h5ad(src, backed="r")
    if args.dataset not in set(A.obs["dataset"]):
        raise SystemExit(f"--dataset {args.dataset} is not in {src.name}")
    cluster_lineage(A)
    cnv_one(A, args.dataset)
    sys.exit(0)

a = sc.read_h5ad(src)
maj = cluster_lineage(a)
print("clusters per lineage:", pd.Series(maj).value_counts().to_dict(), flush=True)
datasets = sorted(a.obs["dataset"].unique())
if not args.merge:
    for ds in datasets:
        cnv_one(a, ds)

# --- lineage check against the only deposited author annotation: GSE297041's unnamed Seurat clusters
au = a.obs[a.obs["author_cluster"].astype(str) != ""]
if len(au):
    ct = pd.crosstab(au["author_cluster"], au["lineage"])
    ct = ct.loc[sorted(ct.index, key=lambda x: (len(x), x))]
    ct.to_csv(tab_dir / "author_cluster_vs_lineage.tsv", sep="\t")
    pur = pd.DataFrame({"cells": ct.sum(1), "majority_lineage": ct.idxmax(1), "purity": ct.max(1) / ct.sum(1)})
    pur.to_csv(tab_dir / "author_cluster_purity.tsv", sep="\t")
    print("GSE297041 author clusters: cell-weighted purity", round(float((pur["purity"] * pur["cells"]).sum() / pur["cells"].sum()), 3),
          "over", int(pur["cells"].sum()), "cells", flush=True)
else:
    print("no cells with an author cluster in this run (GSE297041 absent)", flush=True)

# --- marker dot plot per lineage
b = lognorm_copy(a[np.sort(np.random.default_rng(0).choice(a.n_obs, min(60000, a.n_obs), replace=False))])
mk = load_markers()
sc.pl.dotplot(b, {k: [g for g in v if g in b.var_names] for k, v in mk.items()}, groupby="lineage", show=False, save=None)
plt.savefig(fig_dir / "marker_dotplot_lineage.png", dpi=130, bbox_inches="tight")
plt.close("all")

# --- tumour-cell calls from the per-dataset CNV results
missing = [ds for ds in datasets if not (cnv_dir / f"{ds}.tsv").exists()]
if missing:
    raise SystemExit(f"CNV results missing for {missing}: run --dataset for each first")
tabs = {ds: pd.read_csv(cnv_dir / f"{ds}.tsv", sep="\t") for ds in datasets}
stale = [ds for ds in datasets if (cnv_dir / f"{ds}.tsv").stat().st_mtime < (P["processed"] / "atlas_integrated.h5ad").stat().st_mtime]
if stale:
    raise SystemExit(f"CNV results older than atlas_integrated.h5ad for {stale}: rerun --dataset for each")
cnv = pd.concat([t for t in tabs.values() if len(t)]).set_index("cell")
a.obs["cnv_burden"] = cnv["burden"].reindex(a.obs_names).values
a.obs["cnv_burden_smooth"] = cnv["burden_smooth"].reindex(a.obs_names).values
epi_mask = (a.obs["lineage"] == "epithelial").values
# Depth-matched threshold (user decision D-a, 2026-12-09): the burden of shallow cells is noisier, so T is the
# percentile of normal-epithelium burden within each UMI bin of normal epithelium, and each cell uses its bin's T.
nobs = a.obs.loc[epi_mask & a.obs["condition"].isin(NORMAL).values, ["cnv_burden_smooth", "total_counts", "dataset"]].dropna()
edges = np.quantile(nobs["total_counts"], np.linspace(0, 1, tc["depth_bins"] + 1)[1:-1])
nbin = np.searchsorted(edges, nobs["total_counts"].values, side="right")
T_bins = np.array([np.percentile(nobs["cnv_burden_smooth"].values[nbin == k], tc["normal_percentile"]) for k in range(tc["depth_bins"])])
a.obs["cnv_threshold"] = T_bins[np.searchsorted(edges, a.obs["total_counts"].values, side="right")]
lo = np.r_[nobs["total_counts"].min(), edges]; hi = np.r_[edges, nobs["total_counts"].max()]
pd.DataFrame({"depth_bin": range(tc["depth_bins"]), "umi_from": lo, "umi_to": hi, "threshold": T_bins,
              "normal_cells": np.bincount(nbin, minlength=tc["depth_bins"])}).to_csv(tab_dir / "cnv_threshold_by_depth.tsv", sep="\t", index=False)
nobs["above"] = nobs["cnv_burden_smooth"].values > T_bins[nbin]; nobs["depth_bin"] = nbin
chk = nobs.groupby(["dataset", "depth_bin"], observed=True)["above"].agg(["mean", "size"]).rename(columns={"mean": "share_above_threshold", "size": "cells"})
chk.to_csv(tab_dir / "cnv_normal_share_above_threshold.tsv", sep="\t")
print("depth-matched thresholds:", np.round(T_bins, 5).tolist(), "UMI edges:", np.round(edges).tolist(), f"from {len(nobs)} normal epithelial cells", flush=True)
print(chk.to_string(), flush=True)
T = float(np.percentile(nobs["cnv_burden_smooth"], tc["normal_percentile"]))   # pooled value, reported for reference only
a.obs["cnv_corr"] = np.nan
for ds, t in tabs.items():
    if not len(t):
        continue
    S = np.load(cnv_dir / f"{ds}.npy", mmap_mode="r")
    if S.shape[0] != len(t):
        raise SystemExit(f"{ds}: CNV signal has {S.shape[0]} rows, its table {len(t)}; rerun --dataset {ds}")
    a.obs.loc[t["cell"].values, "cnv_corr"] = cnv_correlation(S, t["sample_id"].values, t["burden_smooth"].values > a.obs["cnv_threshold"].reindex(t["cell"]).values)
high = (a.obs["cnv_burden_smooth"] > a.obs["cnv_threshold"]).values
corr_ok = (a.obs["cnv_corr"] > tc["min_cnv_corr"]).values
a.obs["epi_class"] = np.select([~epi_mask, a.obs["cnv_burden_smooth"].isna().values, high & corr_ok, high],
                               ["non_epithelial", "cnv_not_computed", "malignant_like", "cnv_high_uncorrelated"], default="cnv_low")
epi = a.obs[epi_mask]
counts = epi["epi_class"].value_counts()
pd.DataFrame([{"threshold_pooled": T, "depth_bins": tc["depth_bins"], "normal_percentile": tc["normal_percentile"], "normal_epithelial_cells": len(nobs),
               "min_cnv_corr": tc["min_cnv_corr"]} | {f"cells_{k}": int(v) for k, v in counts.items()}]) \
    .to_csv(tab_dir / "annotation_validation.tsv", sep="\t", index=False)
tab = pd.crosstab(epi["condition"], epi["epi_class"])
tab.to_csv(tab_dir / "epithelial_class_by_condition.tsv", sep="\t")
by_sample = pd.crosstab(epi["sample_id"], epi["epi_class"])
first = epi.groupby("sample_id", observed=True)[["dataset", "condition"]].first()
first.join(by_sample).to_csv(tab_dir / "epithelial_class_by_sample.tsv", sep="\t")
print(tab.to_string(), flush=True)

fig, ax = plt.subplots(1, 2, figsize=(14, 4.5))
order = ["normal_healthy", "normal_adjacent", "HPV_infected_normal", "HSIL", "CIN", "tumor", "tumor_treated", "LN_metastasis", "unknown"]
order = [c for c in order if c in set(epi["condition"])]
ax[0].boxplot([epi.loc[epi["condition"] == c, "cnv_burden_smooth"].dropna() for c in order], showfliers=False)
ax[0].axhline(T, color="red", ls="--", label="threshold T")
ax[0].set_xticks(range(1, len(order) + 1)); ax[0].set_xticklabels(order, rotation=40, ha="right"); ax[0].set_ylabel("smoothed CNV burden (epithelial cells)"); ax[0].legend()
above = epi[epi["cnv_burden_smooth"] > T]
for lab, conds in (("normal epithelium", NORMAL), ("tumor", ["tumor"])):
    v = above.loc[above["condition"].isin(conds), "cnv_corr"].dropna()
    if len(v):
        ax[1].hist(v, bins=50, range=(-1, 1), alpha=0.6, density=True, label=f"{lab} ({len(v)} cells)")
ax[1].axvline(tc["min_cnv_corr"], color="red", ls="--")
ax[1].set_xlabel("CNV correlation with the sample profile (cells above T)"); ax[1].set_ylabel("density"); ax[1].legend()
fig.tight_layout(); fig.savefig(fig_dir / "cnv_burden_validation.png", dpi=130, bbox_inches="tight"); plt.close(fig)
umap_panel(a, ["lineage", "epi_class"], fig_dir / "umap_lineage_malignant.png", ncols=2, point=0.3)
safe_write_h5ad(a, P["processed"] / "atlas_annotated.h5ad")
print("done", a.shape, flush=True)
