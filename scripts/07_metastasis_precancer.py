"""Step 7 (CPU): composition (whole-cell samples only), metastasis module (node FUD_L1 vs its primary FUD_T4, n = 1 patient,
descriptive: epithelial sub-cluster shares as in Li & Hua 2022 Front Immunol Fig 2D, nearest tumour cells in X_harmony, Wilcoxon on
malignant-like cells), precancer progression, malignant vs non-malignant epithelium within untreated tumours (Qu 2023 section 2.6),
scCODA. Every test uses explicit condition lists without tumor_treated or unknown (the lab patient)."""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from cervatlas import load_params, project_paths
from cervatlas.annotate import lognorm_copy
from cervatlas.metastasis import bootstrap_fraction, knn_context
from cervatlas.plots import style_umap
from cervatlas.stats import sccoda_test, wilcoxon_de
from cervatlas.utils import main_subcluster_key

params = load_params()
P = project_paths(params)
SUB = main_subcluster_key(params)
fig_dir, tab_dir = P["results"] / "figures", P["results"] / "tables"
a = sc.read_h5ad(P["processed"] / "atlas_final.h5ad")
cond_order = ["normal_healthy", "HPV_infected_normal", "normal_adjacent", "HSIL", "CIN", "tumor", "tumor_treated", "LN_metastasis", "unknown"]

# ---------- A. lineage composition per sample (FACS-sorted samples left out; step 10 draws the figure)
whole = (a.obs["input"] == "whole_cell").values
comp = pd.crosstab(a.obs.loc[whole, "sample_id"], a.obs.loc[whole, "lineage"], normalize="index")
comp.to_csv(tab_dir / "lineage_composition_by_sample.tsv", sep="\t")
print("composition: FACS-sorted samples left out:", sorted(a.obs.loc[~whole, "sample_id"].unique()), flush=True)

# ---------- B. metastasis module: L1 (metastatic node) vs T4 (primary tumour of the same patient)
obs = a.obs
L1, T4 = (obs["sample_id"] == "FUD_L1").values, (obs["sample_id"] == "FUD_T4").values
mal = (obs["epi_class"] == "malignant_like").values
epi_m = (obs["lineage"] == "epithelial").values
tumour_ref = mal & obs["condition"].isin(["tumor"]).values & ~L1
print("L1 cells", int(L1.sum()), "malignant-like", int((L1 & mal).sum()), "| T4 cells", int(T4.sum()), "malignant-like", int((T4 & mal).sum()), flush=True)
comp2 = pd.crosstab(obs.loc[L1 | T4, "sample_id"], obs.loc[L1 | T4, "lineage"], normalize="index")
comp2.to_csv(tab_dir / "L1_vs_T4_lineage_composition.tsv", sep="\t")
if (L1 & mal).sum() >= 20:
    ctx = knn_context(a, L1 & mal, tumour_ref, cols=("sample_id", "dataset", SUB))
    for c, s in ctx.items():
        s.to_csv(tab_dir / f"L1_neighbours_{c}.tsv", sep="\t", header=["fraction"])
    fig, axes = plt.subplots(1, 3, figsize=(16, 4.2))
    for ax_, c in zip(axes, ["sample_id", "dataset", SUB]):
        ctx[c].head(12).plot(kind="barh", ax=ax_, color="#c0392b", label="L1 (node) tumour cells"); ax_.invert_yaxis()
        ax_.set_title(f"nearest tumour cells by {c}"); ax_.set_xlabel("fraction of 30 nearest neighbours")
    plt.tight_layout(); plt.savefig(fig_dir / "metastasis_L1_neighbours.png", dpi=130, bbox_inches="tight"); plt.close()
cats = sorted(obs.loc[epi_m & (L1 | T4), SUB].unique(), key=int)
rows = {name: bootstrap_fraction(obs.loc[m, SUB].values, cats) for name, m in (("L1_node", L1 & epi_m), ("T4_primary", T4 & epi_m)) if m.sum() >= 20}
if rows:
    fig, ax_ = plt.subplots(figsize=(max(8, 0.5 * len(cats)), 4))
    w = 0.38
    for j, (name, df) in enumerate(rows.items()):
        ax_.bar(np.arange(len(cats)) + j * w, df["mean"], w, yerr=[df["mean"] - df["lo"], df["hi"] - df["mean"]], label=name, capsize=2)
        df.to_csv(tab_dir / f"subcluster_usage_{name}.tsv", sep="\t")
    ax_.set_xticks(np.arange(len(cats)) + w / 2); ax_.set_xticklabels(cats); ax_.set_xlabel(f"epithelial sub-cluster ({SUB})")
    ax_.set_ylabel("fraction of epithelial cells")
    ax_.set_title("Epithelial sub-cluster shares: node vs paired primary (cells resampled; n = 1 patient, descriptive)", fontsize=8); ax_.legend()
    plt.tight_layout(); plt.savefig(fig_dir / "metastasis_subcluster_usage.png", dpi=130, bbox_inches="tight"); plt.close()
# exploratory cell-level DE between the node's and the primary's malignant-like cells
if (L1 & mal).sum() >= 20 and (T4 & mal).sum() >= 20:
    b = lognorm_copy(a[(L1 | T4) & mal])
    de = wilcoxon_de(b, "sample_id", params["de"], groups=["FUD_L1"], reference="FUD_T4")
    de.to_csv(tab_dir / "L1_vs_T4_DE_exploratory.tsv", sep="\t", index=False)
    print("node vs primary: significant genes", int(de["significant"].sum()), "of", len(de), "| top up in node:", de.head(10)["names"].tolist(), flush=True)

# highlight UMAP
hl = np.where(L1, "node_L1", np.where(T4, "primary_T4", np.where(obs["condition"].eq("tumor"), "other_tumours", "rest")))
a.obs["highlight"] = hl
xy = a.obsm["X_umap"]
fig, ax = plt.subplots(figsize=(7.5, 6.5))
for lab, colr, s_ in (("rest", "#e5e5e5", 0.2), ("other_tumours", "#9ecae1", 0.3), ("primary_T4", "#2ca02c", 1.0), ("node_L1", "#d62728", 1.0)):
    m = hl == lab
    ax.scatter(xy[m, 0], xy[m, 1], s=s_, c=colr, label=f"{lab} ({int(m.sum())})", linewidths=0, rasterized=True)
ax.legend(markerscale=6, frameon=False); style_umap(ax); ax.set_title("All cells of the metastatic node (L1) and its paired primary (T4)", fontsize=10)
fig.savefig(fig_dir / "umap_metastasis_highlight.png", dpi=130, bbox_inches="tight"); plt.close(fig)

# ---------- C. precancer progression
epi = a[epi_m].copy()
frac = epi.obs.groupby("sample_id", observed=True).apply(lambda d: pd.Series({"condition": d["condition"].iloc[0], "dataset": d["dataset"].iloc[0],
        "n_epithelial": len(d), "frac_malignant_like": (d["epi_class"] == "malignant_like").mean(), "median_cnv_burden": d["cnv_burden_smooth"].median()}))
frac.to_csv(tab_dir / "epithelial_progression_by_sample.tsv", sep="\t")
frac["order"] = frac["condition"].map({c: i for i, c in enumerate(cond_order)})
frac = frac.sort_values(["order", "dataset"])
fig, ax = plt.subplots(1, 2, figsize=(15, 4.5))
for j, (col, lab) in enumerate([("median_cnv_burden", "median smoothed CNV burden"), ("frac_malignant_like", "fraction malignant-like")]):
    ax[j].bar(range(len(frac)), frac[col].astype(float), color=[plt.get_cmap("tab10")(int(o)) for o in frac["order"]])
    ax[j].set_xticks(range(len(frac))); ax[j].set_xticklabels(frac.index, rotation=90, fontsize=6); ax[j].set_ylabel(lab)
ax[0].legend(handles=[plt.Rectangle((0, 0), 1, 1, color=plt.get_cmap("tab10")(i)) for i in range(len(cond_order))], labels=cond_order, fontsize=7, frameon=False)
plt.tight_layout(); plt.savefig(fig_dir / "precancer_progression_epithelium.png", dpi=130, bbox_inches="tight"); plt.close()

# ---------- D. malignant-like vs non-malignant epithelium within untreated tumours (Qu 2023 section 2.6), cells pooled
# non-malignant = epithelial cells with a CNV call that is not malignant_like (cnv_low, cnv_high_uncorrelated)
tum = epi[(epi.obs["condition"] == "tumor").values & epi.obs["epi_class"].isin(["malignant_like", "cnv_low", "cnv_high_uncorrelated"]).values]
b = lognorm_copy(tum)
b.obs["call"] = np.where(b.obs["epi_class"] == "malignant_like", "malignant_like", "non_malignant")
print("within tumours:", b.obs["call"].value_counts().to_dict(), "cells from", b.obs["sample_id"].nunique(), "samples", flush=True)
res = wilcoxon_de(b, "call", params["de"], groups=["malignant_like"], reference="non_malignant")
res.to_csv(tab_dir / "epithelium_malignant_vs_nonmalignant_tumors_wilcoxon.tsv.gz", sep="\t", index=False)
sig = res[res["significant"]]
print("malignant vs non-malignant: significant", len(sig), "up", int((sig["logfoldchanges"] > 0).sum()), "down", int((sig["logfoldchanges"] < 0).sum()), flush=True)
fig, ax = plt.subplots(figsize=(6, 5))
ax.scatter(res["logfoldchanges"], -np.log10(res["pvals_adj"].clip(lower=1e-300)), s=4, c=np.where(res["significant"], "#c0392b", "#bbbbbb"), rasterized=True)
for _, r_ in sig.head(12).iterrows():
    ax.annotate(r_["names"], (r_["logfoldchanges"], -np.log10(max(r_["pvals_adj"], 1e-300))), fontsize=6)
ax.set_xlabel("log2 fold change (malignant-like vs non-malignant)"); ax.set_ylabel("-log10 BH-adjusted p")
ax.set_title("Epithelium of untreated tumours, Wilcoxon on cells", fontsize=9)
plt.tight_layout(); plt.savefig(fig_dir / "volcano_epithelium_malignant_vs_nonmalignant.png", dpi=130, bbox_inches="tight"); plt.close()

# ---------- E. composition test (scCODA): paired tumour vs adjacent; these patients have no FACS-sorted or treated sample
pair = a[a.obs["condition"].isin(["tumor", "normal_adjacent"]) & a.obs["patient_id"].isin(["FUD_P1", "FUD_P2", "FUD_P3", "G168652_P1"])].copy()
eff = sccoda_test(pair, "lineage", "sample_id", "condition")
eff.to_csv(tab_dir / "sccoda_lineage_tumor_vs_adjacent.tsv", sep="\t")
print(eff.to_string(), flush=True)
print("done", flush=True)
