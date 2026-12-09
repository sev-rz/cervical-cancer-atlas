"""Step 6 (CPU): composition, metastasis module (lymph node L1 vs its tumour T4, descriptive), precancer progression, statistics."""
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
from cervatlas.programs import score_programs
from cervatlas.plots import style_umap
from cervatlas.stats import paired_deseq, pseudobulk, sccoda_test

params = load_params()
P = project_paths(params)
fig_dir, tab_dir = P["results"] / "figures", P["results"] / "tables"
a = sc.read_h5ad(P["processed"] / "atlas_final.h5ad")
cond_order = ["normal_healthy", "HPV_infected_normal", "normal_adjacent", "HSIL", "CIN", "tumor", "tumor_treated", "LN_metastasis"]

# ---------- A. lineage composition per sample
comp = pd.crosstab(a.obs["sample_id"], a.obs["lineage"], normalize="index")
comp.to_csv(tab_dir / "lineage_composition_by_sample.tsv", sep="\t")
cond_of = a.obs.groupby("sample_id", observed=True)["condition"].first()
ordered = sorted(comp.index, key=lambda s: (cond_order.index(cond_of[s]) if cond_of[s] in cond_order else 99, s))
ax = comp.loc[ordered].plot(kind="bar", stacked=True, figsize=(15, 4.8), colormap="tab20", width=0.9)
ax.set_ylabel("fraction of cells"); ax.legend(bbox_to_anchor=(1.01, 1), frameon=False, fontsize=7)
plt.tight_layout(); plt.savefig(fig_dir / "lineage_composition_by_sample.png", dpi=130, bbox_inches="tight"); plt.close()

# ---------- B. metastasis module: L1 (metastatic node) vs T4 (primary tumour of the same patient)
obs = a.obs
L1, T4 = (obs["sample_id"] == "FUD_L1").values, (obs["sample_id"] == "FUD_T4").values
mal = (obs["epi_class"] == "malignant_like").values
tumour_ref = mal & obs["condition"].isin(["tumor"]).values & ~L1
print("L1 cells", int(L1.sum()), "malignant-like", int((L1 & mal).sum()), "| T4 cells", int(T4.sum()), "malignant-like", int((T4 & mal).sum()), flush=True)
comp2 = pd.crosstab(obs.loc[L1 | T4, "sample_id"], obs.loc[L1 | T4, "lineage"], normalize="index")
comp2.to_csv(tab_dir / "L1_vs_T4_lineage_composition.tsv", sep="\t")
if (L1 & mal).sum() >= 20:
    ctx = knn_context(a, L1 & mal, tumour_ref)
    ctx_t4 = knn_context(a, T4 & mal, tumour_ref & ~T4) if (T4 & mal).sum() >= 20 else None
    for c, s in ctx.items():
        s.to_csv(tab_dir / f"L1_neighbours_{c}.tsv", sep="\t", header=["fraction"])
    fig, axes = plt.subplots(1, 3, figsize=(16, 4.2))
    for ax_, c in zip(axes, ["sample_id", "dataset", "fan_program"]):
        ctx[c].head(12).plot(kind="barh", ax=ax_, color="#c0392b", label="L1 (node) tumour cells"); ax_.invert_yaxis()
        ax_.set_title(f"nearest tumour cells by {c}"); ax_.set_xlabel("fraction of 30 nearest neighbours")
    plt.tight_layout(); plt.savefig(fig_dir / "metastasis_L1_neighbours.png", dpi=130, bbox_inches="tight"); plt.close()
    cats = [c for c in sorted(obs.loc[mal, "fan_program"].unique()) if c not in ("not_malignant",)]
    rows = {}
    for name, m in (("L1_node", L1 & mal), ("T4_primary", T4 & mal)):
        if m.sum() >= 20:
            rows[name] = bootstrap_fraction(obs.loc[m, "fan_program"].values, cats)
    if rows:
        fig, ax_ = plt.subplots(figsize=(8, 4))
        w = 0.38
        for j, (name, df) in enumerate(rows.items()):
            ax_.bar(np.arange(len(cats)) + j * w, df["mean"], w, yerr=[df["mean"] - df["lo"], df["hi"] - df["mean"]], label=name, capsize=2)
            df.to_csv(tab_dir / f"program_usage_{name}.tsv", sep="\t")
        ax_.set_xticks(np.arange(len(cats)) + w / 2); ax_.set_xticklabels(cats, rotation=45); ax_.set_ylabel("fraction of malignant-like cells")
        ax_.set_title("Fan meta-program usage: node vs paired tumour (cells resampled; n = 1 patient, descriptive)", fontsize=8); ax_.legend()
        plt.tight_layout(); plt.savefig(fig_dir / "metastasis_program_usage.png", dpi=130, bbox_inches="tight"); plt.close()
    # exploratory cell-level DE between the node's and the primary's tumour cells
    if (T4 & mal).sum() >= 20:
        b = lognorm_copy(a[(L1 | T4) & mal])
        sc.tl.rank_genes_groups(b, "sample_id", groups=["FUD_L1"], reference="FUD_T4", method="wilcoxon")
        de = sc.get.rank_genes_groups_df(b, "FUD_L1")
        de.to_csv(tab_dir / "L1_vs_T4_DE_exploratory.tsv", sep="\t", index=False)
        print("top genes up in node tumour cells:", de.head(10)["names"].tolist(), flush=True)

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
epi = a[(a.obs["lineage"] == "epithelial").values].copy()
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
fan = pd.read_csv("config/reference_programs/fan2023_nmf_mp.csv", index_col=0)
e = lognorm_copy(epi)
score_programs(e, {c: fan[c].dropna().tolist() for c in fan.columns if c not in ("MP1",)}, "fanall")
cols = [c for c in e.obs.columns if c.startswith("fanall_")]
hm = e.obs.groupby("sample_id", observed=True)[cols].mean().loc[frac.index]
hm.to_csv(tab_dir / "fan_program_scores_epithelium_by_sample.tsv", sep="\t")
fig, ax = plt.subplots(figsize=(7, 11))
z = (hm - hm.mean()) / hm.std()
im = ax.imshow(z.values, aspect="auto", cmap="RdBu_r", vmin=-2.5, vmax=2.5)
ax.set_xticks(range(len(cols))); ax.set_xticklabels([c.replace("fanall_", "") for c in cols]); ax.set_yticks(range(len(hm))); ax.set_yticklabels([f"{i} ({frac.loc[i, 'condition']})" for i in hm.index], fontsize=6)
fig.colorbar(im, ax=ax, label="z-score of mean program score"); ax.set_title("Epithelial programs along progression")
plt.tight_layout(); plt.savefig(fig_dir / "precancer_program_heatmap.png", dpi=130, bbox_inches="tight"); plt.close()

# ---------- D. statistics (patient-level)
pair = a[a.obs["condition"].isin(["tumor", "normal_adjacent"]) & a.obs["patient_id"].isin(["FUD_P1", "FUD_P2", "FUD_P3", "G168652_P1"])].copy()
try:
    cnt, ncell = pseudobulk(pair[(pair.obs["lineage"] == "epithelial").values], "sample_id", min_cells=100)
    meta = pair.obs.groupby("sample_id", observed=True)[["patient_id", "condition"]].first().loc[cnt.index].astype(str)
    res = paired_deseq(cnt, meta, ["condition", "tumor", "normal_adjacent"])
    res.to_csv(tab_dir / "pseudobulk_epithelium_tumor_vs_adjacent.tsv", sep="\t")
    sig = res[res["padj"] < 0.05]
    print("pseudobulk DE (4 patients): significant genes", len(sig), "up", int((sig["log2FoldChange"] > 0).sum()), "down", int((sig["log2FoldChange"] < 0).sum()), flush=True)
    fig, ax = plt.subplots(figsize=(6, 5))
    ax.scatter(res["log2FoldChange"], -np.log10(res["padj"].clip(lower=1e-300)), s=4, c=np.where(res["padj"] < 0.05, "#c0392b", "#bbbbbb"), rasterized=True)
    for g in res.head(12).index:
        ax.annotate(g, (res.loc[g, "log2FoldChange"], -np.log10(max(res.loc[g, "padj"], 1e-300))), fontsize=6)
    ax.set_xlabel("log2 fold change (tumour vs adjacent)"); ax.set_ylabel("-log10 adjusted p"); ax.set_title("Epithelium, paired pseudobulk (4 patients)")
    plt.tight_layout(); plt.savefig(fig_dir / "pseudobulk_volcano_epithelium.png", dpi=130, bbox_inches="tight"); plt.close()
except Exception as ex:
    print("pseudobulk DE failed:", type(ex).__name__, str(ex)[:300], flush=True)
try:
    eff = sccoda_test(pair, "lineage", "sample_id", "condition")
    eff.to_csv(tab_dir / "sccoda_lineage_tumor_vs_adjacent.tsv", sep="\t")
    print(eff.to_string(), flush=True)
except Exception as ex:
    print("scCODA failed:", type(ex).__name__, str(ex)[:300], flush=True)
print("done", flush=True)
