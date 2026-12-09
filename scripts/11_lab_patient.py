"""Step 11 (CPU): the lab's own patient sample (WNX_004_CTL_2, BD Rhapsody WTA) in the atlas. The patient went through steps 1-6
as its own batch (dataset LAB_WNX004), so its QC, lineages, CNV calls and epithelial sub-clusters come from the atlas object.
Here: summary, lineage composition against the whole-cell atlas samples, the 30 nearest cells of other samples in X_harmony,
the patient on the atlas UMAP, CNV burden against the atlas threshold, the patient's epithelial sub-clusters, SPP1 in myeloid cells.
Diagnosis, tissue and enrichment of the sample are unknown: the outputs describe what the sample resembles, they do not assert it.
Only aggregate tables and figures are written."""
import sys
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from sklearn.neighbors import NearestNeighbors

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from cervatlas import load_params, project_paths
from cervatlas.utils import main_subcluster_key

params = load_params(); P = project_paths(params); SUB = main_subcluster_key(params)
SID, DS = "LAB_WNX_004_CTL_2", "LAB_WNX004"
tab, fig = P["results"] / "tables", P["results"] / "figures"
pref = "patient_WNX004_"
NORMAL = ["normal_healthy", "normal_adjacent", "HPV_infected_normal"]
a = sc.read_h5ad(P["processed"] / "atlas_final.h5ad")
ao = a.obs
pm = (ao["dataset"] == DS).values
if not pm.any():
    raise SystemExit(f"no cells of {DS} in atlas_final.h5ad")
po, ro = ao[pm], ao[~pm]

# ---------- 1. summary and lineages
epi_p = po[po["lineage"] == "epithelial"]
summ = {"cells_after_qc": int(pm.sum()), "median_genes": float(po["n_genes_by_counts"].median()), "median_umi": float(po["total_counts"].median()),
        "median_pct_mito": float(po["pct_counts_mt"].median()), "cnv_threshold_median": float(po.loc[po["lineage"] == "epithelial", "cnv_threshold"].median()), "epithelial_cells": len(epi_p)} \
       | {f"epithelial_{k}": int(v) for k, v in epi_p["epi_class"].astype(str).value_counts().items()}
pd.Series(summ).to_csv(tab / f"{pref}summary.tsv", sep="\t", header=False)
po["lineage"].value_counts().to_csv(tab / f"{pref}lineage_counts.tsv", sep="\t")
pd.crosstab(po["coarse_label"], po["lineage"]).to_csv(tab / f"{pref}marker_vs_lineage.tsv", sep="\t")

# ---------- 2. nearest cells of other samples in the Harmony space
idx = NearestNeighbors(n_neighbors=30).fit(a.obsm["X_harmony"][~pm]).kneighbors(a.obsm["X_harmony"][pm], return_distance=False)
nbr = {}
for col in ("sample_id", "condition", "dataset"):
    v = pd.Series(ro[col].astype(str).values[idx.ravel()]).value_counts(normalize=True); nbr[col] = v
    v.to_csv(tab / f"{pref}neighbours_{col}.tsv", sep="\t")
for lin, g in po.groupby("lineage", observed=True):
    ii = idx[po.index.get_indexer(g.index)].ravel()
    pd.Series(ro["condition"].astype(str).values[ii]).value_counts(normalize=True).rename(lin).to_frame().T.to_csv(tab / f"{pref}neighbours_condition_{lin}.tsv", sep="\t")

# ---------- 3. composition against the whole-cell atlas samples (FACS-sorted samples left out)
whole = ro[ro["input"] == "whole_cell"]
lins = sorted(set(whole["lineage"].astype(str)) | set(po["lineage"].astype(str)))
atlas_comp = pd.crosstab(whole["sample_id"], whole["lineage"], normalize="index").reindex(columns=lins, fill_value=0)
pc = po["lineage"].value_counts(normalize=True).reindex(lins).fillna(0)
dist = np.abs(atlas_comp - pc.values).sum(1) / 2
cond_of = whole.groupby("sample_id", observed=True)["condition"].first().astype(str)
atlas_comp.assign(condition=cond_of, distance_to_patient=dist).sort_values("distance_to_patient").to_csv(tab / f"{pref}composition_vs_atlas_samples.tsv", sep="\t")
pd.DataFrame([pc.rename(SID)]).to_csv(tab / f"{pref}composition.tsv", sep="\t")

# ---------- 4. the patient's epithelial sub-clusters, with the condition mix of the atlas cells in each
if len(epi_p):
    atl = ro[ro["lineage"] == "epithelial"]
    pd.crosstab(epi_p[SUB], epi_p["epi_class"]).join(pd.crosstab(atl[SUB], atl["condition"], normalize="index").add_prefix("atlas_share_"), how="left") \
        .to_csv(tab / f"{pref}epithelial_subclusters.tsv", sep="\t")


# ---------- 5. SPP1 in myeloid cells per sample (fraction of myeloid cells with SPP1 > 0, mean log CP10k)
def spp1_by_sample(x, key):
    m = x[(x.obs["lineage"] == "myeloid").values]
    if m.n_obs == 0:
        return pd.DataFrame()
    v = m[:, "SPP1"].X; v = v.toarray().ravel() if hasattr(v, "toarray") else np.asarray(v).ravel()
    lib = np.asarray(m.X.sum(1)).ravel(); lv = np.log1p(v / lib * 1e4)
    return pd.DataFrame({"sample": m.obs[key].values, "pos": v > 0, "log": lv}).groupby("sample", observed=True).agg(
        myeloid_cells=("pos", "size"), frac_SPP1_pos=("pos", "mean"), mean_log_SPP1=("log", "mean"))


spp = spp1_by_sample(a, "sample_id")
spp["condition"] = spp.index.map(ao.drop_duplicates("sample_id").set_index("sample_id")["condition"].astype(str))
spp.to_csv(tab / f"{pref}spp1_myeloid_by_sample.tsv", sep="\t")

# ---------- 6. figures
rng = np.random.default_rng(0); bg = np.flatnonzero(~pm); bg = rng.choice(bg, min(120000, len(bg)), replace=False)
cmap = dict(zip(lins, plt.get_cmap("tab10").colors))
xy = a.obsm["X_umap"]
f, axs = plt.subplots(1, 2, figsize=(14, 6.5))
for lin in lins:
    m = ao["lineage"].astype(str).values[bg] == lin
    axs[0].scatter(*xy[bg][m].T, s=0.3, color=cmap[lin], alpha=0.25, rasterized=True)
    axs[0].scatter([], [], s=30, color=cmap[lin], label=lin)
axs[0].set_title(f"Atlas ({len(bg):,} cells), by lineage"); axs[0].legend(markerscale=1, fontsize=8, loc="best", frameon=False)
axs[1].scatter(*xy[bg].T, s=0.3, color="lightgrey", alpha=0.3, rasterized=True)
pxy = xy[pm]
for lin in lins:
    m = po["lineage"].astype(str).values == lin
    if m.any():
        axs[1].scatter(*pxy[m].T, s=2, color=cmap[lin], label=f"{lin} ({m.sum()})", rasterized=True)
axs[1].set_title(f"Patient cells ({int(pm.sum())}) on the atlas UMAP"); axs[1].legend(markerscale=4, fontsize=8, frameon=False)
for x in axs:
    x.set_xlabel("UMAP 1"); x.set_ylabel("UMAP 2"); x.set_xticks([]); x.set_yticks([])
f.tight_layout(); f.savefig(fig / f"{pref}umap.png", dpi=130, bbox_inches="tight"); plt.close(f)

order = ["normal_healthy", "normal_adjacent", "HPV_infected_normal", "CIN", "HSIL", "tumor", "tumor_treated", "LN_metastasis"]
c2 = pd.read_csv(tab / f"{pref}composition_vs_atlas_samples.tsv", sep="\t", index_col=0)
c2["o"] = c2["condition"].map({c: i for i, c in enumerate(order)}); c2 = c2.sort_values(["o", "distance_to_patient"])
M = pd.concat([pd.DataFrame([pc.rename("PATIENT")]), c2[lins]])
f, ax = plt.subplots(figsize=(16, 5.5)); bottom = np.zeros(len(M))
for lin in lins:
    ax.bar(range(len(M)), M[lin].values, bottom=bottom, color=cmap[lin], label=lin, width=0.85); bottom += M[lin].values
ax.set_xticks(range(len(M))); ax.set_xticklabels(M.index, rotation=90, fontsize=7); ax.set_ylabel("fraction of cells"); ax.set_xlim(-0.6, len(M) - 0.4)
for k, c in enumerate(["patient"] + c2["condition"].tolist()):
    ax.add_patch(plt.Rectangle((k - 0.45, -0.06), 0.9, 0.03, color=plt.get_cmap("Set2")((order.index(c) + 1) if c in order else 0), clip_on=False))
ax.legend(bbox_to_anchor=(1.01, 1), loc="upper left", fontsize=8, frameon=False); ax.set_title(f"Lineage composition: patient (left) and the {len(c2)} whole-cell atlas samples, grouped by condition")
f.tight_layout(); f.savefig(fig / f"{pref}composition.png", dpi=130, bbox_inches="tight"); plt.close(f)

f, axs = plt.subplots(1, 2, figsize=(15, 4.8))
nc = nbr["condition"].reindex(order).fillna(0)
axs[0].bar(range(len(nc)), nc.values, color="steelblue"); axs[0].set_xticks(range(len(nc))); axs[0].set_xticklabels(nc.index, rotation=35, ha="right")
axs[0].set_ylabel("share of the 30 nearest atlas cells"); axs[0].set_title("Condition of the nearest atlas cells (all patient cells)")
ns = nbr["sample_id"].head(12)
axs[1].barh(range(len(ns))[::-1], ns.values, color="grey"); axs[1].set_yticks(range(len(ns))[::-1]); axs[1].set_yticklabels(ns.index, fontsize=8)
axs[1].set_xlabel("share of the 30 nearest atlas cells"); axs[1].set_title("Top 12 atlas samples among the nearest cells")
f.tight_layout(); f.savefig(fig / f"{pref}neighbours.png", dpi=130, bbox_inches="tight"); plt.close(f)

f, axs = plt.subplots(1, 3, figsize=(20, 4.8))
for ax_, (c, lab) in zip(axs, [("n_genes_by_counts", "genes per cell"), ("total_counts", "UMIs per cell"), ("pct_counts_mt", "mitochondrial %")]):
    med = ro.groupby("sample_id", observed=True)[c].median()
    ax_.hist(med.values, bins=20, color="lightgrey", label="atlas samples (median per sample)")
    ax_.axvline(po[c].median(), color="red", lw=2, label="patient median"); ax_.set_xlabel(lab); ax_.set_ylabel("atlas samples"); ax_.legend(fontsize=8, frameon=False)
f.tight_layout(); f.savefig(fig / f"{pref}qc.png", dpi=130, bbox_inches="tight"); plt.close(f)

if len(epi_p):
    epi_a = ro[ro["lineage"] == "epithelial"]
    groups = [("atlas normal epithelium", (epi_a.loc[epi_a["condition"].isin(NORMAL), "cnv_burden_smooth"] / epi_a.loc[epi_a["condition"].isin(NORMAL), "cnv_threshold"])),
              ("atlas HSIL/CIN", (epi_a.loc[epi_a["condition"].isin(["HSIL", "CIN"]), "cnv_burden_smooth"] / epi_a.loc[epi_a["condition"].isin(["HSIL", "CIN"]), "cnv_threshold"])),
              ("atlas tumor", (epi_a.loc[epi_a["condition"] == "tumor", "cnv_burden_smooth"] / epi_a.loc[epi_a["condition"] == "tumor", "cnv_threshold"])),
              ("atlas lymph node", (epi_a.loc[epi_a["condition"] == "LN_metastasis", "cnv_burden_smooth"] / epi_a.loc[epi_a["condition"] == "LN_metastasis", "cnv_threshold"])),
              ("PATIENT", epi_p["cnv_burden_smooth"] / epi_p["cnv_threshold"])]
    f, ax = plt.subplots(figsize=(11, 4.5))
    ax.boxplot([g.dropna().values for _, g in groups], showfliers=False); ax.set_xticks(range(1, 6)); ax.set_xticklabels([n for n, _ in groups])
    ax.axhline(1, color="red", ls="--", label="depth-matched threshold (95th pct of atlas normal epithelium)"); ax.set_ylabel("CNV burden / own threshold (epithelial cells)"); ax.legend(frameon=False)
    f.tight_layout(); f.savefig(fig / f"{pref}cnv_burden.png", dpi=130, bbox_inches="tight"); plt.close(f)

sp = spp.sort_values("frac_SPP1_pos")
f, ax = plt.subplots(figsize=(15, 4.5))
ax.bar(range(len(sp)), sp["frac_SPP1_pos"], color=["red" if s == SID else "grey" for s in sp.index])
ax.set_xticks(range(len(sp))); ax.set_xticklabels(sp.index, rotation=90, fontsize=7); ax.set_ylabel("share of myeloid cells with SPP1 > 0")
ax.set_title("SPP1 detection in myeloid cells, per sample (patient in red; detection also depends on platform and depth)")
f.tight_layout(); f.savefig(fig / f"{pref}spp1.png", dpi=130, bbox_inches="tight"); plt.close(f)
print(pd.Series(summ).to_string(), flush=True); print(po["lineage"].value_counts().to_string(), flush=True); print(nbr["condition"].round(3).to_string(), flush=True)
print("done", flush=True)
