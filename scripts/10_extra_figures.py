"""Step 10 (CPU): figures in the style of published atlas papers: overview schematic (counts from the atlas), UMAP before
(uncorrected PCA) and after Harmony on a 60,000-cell subsample, composition bars of whole-cell samples with a condition band,
patient-coloured UMAP, per-sample copy-number heatmaps, and a 2x2 overview of the epithelial map (main-resolution
sub-clusters, condition, copy-number class, the lab sample)."""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.patheffects as pe
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from matplotlib.patches import FancyBboxPatch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from cervatlas import load_params, project_paths
from cervatlas.integrate import pca_harmony, select_hvg
from cervatlas.malignant import cnv_signal, ensure_gtf
from cervatlas.plots import PAL, style_umap, umap_panel
from cervatlas.utils import main_subcluster_key

params = load_params()
SUB = main_subcluster_key(params)            # steps 07 onwards run only after the user picked the sub-cluster resolution
P = project_paths(params)
fig_dir, tab_dir = P["results"] / "figures", P["results"] / "tables"
a = sc.read_h5ad(P["processed"] / "atlas_final.h5ad")
obs = a.obs
bk = params["integration"]["batch_key"]
qc = params["qc"]

# ---------- 1. overview schematic
fig, ax = plt.subplots(figsize=(13, 3.6)); ax.set_xlim(0, 13); ax.set_ylim(0, 3.6); ax.axis("off")
steps = [("Data", f"{obs['dataset'].nunique()} datasets\n{obs['sample_id'].nunique()} samples\n(incl. the lab patient)"),
         ("QC", f"genes >= {qc['min_genes']}, UMI >= {qc['min_umi']}\nmito <= {qc['max_pct_mito']}%, Scrublet\n{a.n_obs:,} cells"),
         ("Integration", f"Harmony\nbatch = {bk}\nLouvain"), ("Annotation", "marker lineages\nper cluster"),
         ("Tumor cells", "CNV burden\n+ CNV correlation\n(Qu 2023)"), ("Sub-clusters", "all epithelial cells\nLouvain"),
         ("Analyses", "node vs primary,\nprecancer, Wilcoxon,\nscCODA")]
w, gap = 1.62, 0.28
for i, (t, d) in enumerate(steps):
    x = 0.2 + i * (w + gap)
    ax.add_patch(FancyBboxPatch((x, 0.6), w, 2.3, boxstyle="round,pad=0.03", fc="#e8eef7", ec="#4477aa", lw=1.2))
    ax.text(x + w / 2, 2.55, t, ha="center", va="center", weight="bold", fontsize=10)
    ax.text(x + w / 2, 1.45, d, ha="center", va="center", fontsize=8)
    if i < len(steps) - 1:
        ax.annotate("", xy=(x + w + gap - 0.02, 1.75), xytext=(x + w + 0.02, 1.75), arrowprops=dict(arrowstyle="->", lw=1.4, color="#4477aa"))
ax.text(6.5, 0.2, "Caveat: tumor-cell calls are provisional (see Limitations).", ha="center", fontsize=8, style="italic")
fig.savefig(fig_dir / "overview_schematic.png", dpi=170, bbox_inches="tight"); plt.close(fig)

# ---------- 2. UMAP before and after Harmony on the same random subsample
idx = np.sort(np.random.default_rng(params["seed"]).choice(a.n_obs, min(60000, a.n_obs), replace=False))
sub = sc.AnnData(obs=obs.iloc[idx].copy(), obsm={"X_pca": a.obsm["X_pca"][idx], "X_harmony": a.obsm["X_harmony"][idx]})
for name, rep in (("before_pca", "X_pca"), ("after_harmony", "X_harmony")):
    sc.pp.neighbors(sub, use_rep=rep, n_neighbors=params["integration"]["n_neighbors"], key_added=name, random_state=params["seed"])
    sc.tl.umap(sub, neighbors_key=name, random_state=params["seed"])
    sub.obsm[f"umap_{name}"] = sub.obsm["X_umap"].copy()
    umap_panel(sub, [bk, "condition"], fig_dir / f"umap_{name}.png", basis=f"umap_{name}", ncols=2, point=1.2)

# ---------- 3. patient-coloured UMAP (mixing)
umap_panel(a, ["patient_id"], fig_dir / "umap_by_patient.png", ncols=1, point=0.3, label_map=False, legend_max=60)

# ---------- 4. composition bars of whole-cell samples ordered by condition with a group band (FACS-sorted samples left out)
cond_order = ["normal_healthy", "HPV_infected_normal", "normal_adjacent", "HSIL", "CIN", "tumor", "tumor_treated", "LN_metastasis", "unknown"]
cond_col = dict(zip(cond_order, plt.get_cmap("Set2").colors + plt.get_cmap("Set3").colors))
whole = obs[obs["input"] == "whole_cell"]
comp = pd.crosstab(whole["sample_id"], whole["lineage"], normalize="index")
cond_of = whole.groupby("sample_id", observed=True)["condition"].first()
ordered = sorted(comp.index, key=lambda s_: (cond_order.index(cond_of[s_]) if cond_of[s_] in cond_order else 99, s_))
fig, (axb, axg) = plt.subplots(2, 1, figsize=(15, 5.4), gridspec_kw={"height_ratios": [20, 1], "hspace": 0.03}, sharex=True)
comp.loc[ordered].plot(kind="bar", stacked=True, ax=axb, colormap="tab20", width=0.92, legend=False)
axb.set_ylabel("fraction of cells"); axb.set_xlabel(""); axb.set_xticks([])
axg.imshow([[cond_order.index(cond_of[s_]) if cond_of[s_] in cond_order else 0 for s_ in ordered]], aspect="auto",
           cmap=matplotlib.colors.ListedColormap([cond_col[c] for c in cond_order]), vmin=-0.5, vmax=len(cond_order) - 0.5)
axg.set_yticks([]); axg.set_xticks(range(len(ordered))); axg.set_xticklabels(ordered, rotation=90, fontsize=6)
h_, l_ = axb.get_legend_handles_labels()
fig.legend(handles=h_, labels=l_, loc="upper left", bbox_to_anchor=(0.905, 0.88), frameon=False, fontsize=8, title="lineage")
fig.legend(handles=[plt.Rectangle((0, 0), 1, 1, color=cond_col[c]) for c in cond_order], labels=cond_order, loc="center left", bbox_to_anchor=(0.905, 0.3), frameon=False, fontsize=8, title="condition")
fig.savefig(fig_dir / "lineage_composition_by_sample.png", dpi=150, bbox_inches="tight"); plt.close(fig)

# ---------- 5. per-sample copy-number heatmaps (G208653_SCC_4 is Qu 2023's Fig 1D example)
gtf = ensure_gtf(P["gtf"])
ref_lin = ["T_NK", "B_plasma", "myeloid", "endothelial", "fibroblast", "smooth_muscle_pericyte", "mast"]
wanted = ["FUD_N2", "FUD_H2", "FUD_T3", "FUD_L1", "G168652_T", "G208653_SCC_4"]
panels = []
for ds in sorted(obs["dataset"].unique()):
    smp = [s_ for s_ in wanted if s_ in set(obs.loc[obs["dataset"] == ds, "sample_id"])]
    if not smp:
        continue
    sub = a[a.obs["dataset"] == ds]
    out = cnv_signal(sub, gtf, ref_lin, smp)
    if out is None:
        continue
    S, names_, chrom, nref = out
    nepi = len(names_) - nref
    for s_ in smp:
        idx = np.flatnonzero((sub.obs.loc[names_[:nepi], "sample_id"] == s_).values)
        if len(idx):
            panels.append((s_, S[idx], names_[:nepi][idx], S[nepi:nepi + 80], chrom))
    print("cnv signal", ds, smp, flush=True)
if not panels:
    raise SystemExit(f"none of the heatmap samples {wanted} has epithelial cells in this run")
lim = np.percentile(np.abs(np.concatenate([p_[1].ravel() for p_ in panels])), 99.5)
n = len(panels); ncol = 3; nrow = int(np.ceil(n / ncol))
fig = plt.figure(figsize=(6.2 * ncol, 4.4 * nrow))
gs = fig.add_gridspec(nrow, ncol, hspace=0.45, wspace=0.12)
cls_col = {"malignant_like": "#d62728", "cnv_high_uncorrelated": "#ff7f0e", "cnv_low": "#1f77b4", "reference": "#999999"}
for k, (s_, M, cells, R, chrom) in enumerate(panels):
    cl = obs.loc[cells, "epi_class"].astype(str).values
    burden = np.abs(M).mean(1)
    order = np.lexsort((burden, (cl != "malignant_like").astype(int)))
    Mo, clo = M[order], cl[order]
    stack = np.vstack([Mo, R]); lab = list(clo) + ["reference"] * len(R)
    g = gs[k // ncol, k % ncol].subgridspec(1, 2, width_ratios=[1, 40], wspace=0.01)
    axs = fig.add_subplot(g[0, 1]); axc = fig.add_subplot(g[0, 0])
    axs.imshow(stack, aspect="auto", cmap="RdBu_r", vmin=-lim, vmax=lim, interpolation="nearest")
    axc.imshow(np.array([[matplotlib.colors.to_rgb(cls_col.get(x, "#999999"))] for x in lab]), aspect="auto")
    axc.set_xticks([]); axc.set_yticks([]); axs.set_yticks([])
    edges = np.flatnonzero(chrom[1:] != chrom[:-1]) + 1
    for e in edges:
        axs.axvline(e, color="k", lw=0.4)
    mids = np.concatenate([[0], edges, [len(chrom)]]); mids = (mids[:-1] + mids[1:]) / 2
    axs.set_xticks(mids); axs.set_xticklabels([c.replace("chr", "") for c in pd.unique(chrom)], fontsize=6)
    axs.axhline(len(Mo) - 0.5, color="k", lw=0.8)
    axs.set_title(f"{s_}: {int((clo == 'malignant_like').sum())} malignant-like of {len(clo)} cells shown", fontsize=8)
    if k // ncol == nrow - 1:
        axs.set_xlabel("chromosome", fontsize=8)
sm = plt.cm.ScalarMappable(cmap="RdBu_r", norm=matplotlib.colors.Normalize(-lim, lim))
cax = fig.add_axes([0.92, 0.35, 0.01, 0.3]); fig.colorbar(sm, cax=cax, label="inferred copy-number signal")
fig.legend(handles=[plt.Rectangle((0, 0), 1, 1, color=c) for c in cls_col.values()],
           labels=["malignant-like", "CNV-high, uncorrelated", "CNV-low", "reference (non-epithelial)"], loc="lower center", ncol=4, frameon=False, fontsize=8)
fig.savefig(fig_dir / "cnv_heatmap_by_sample.png", dpi=150, bbox_inches="tight"); plt.close(fig)

# ---------- 6. epithelial map, 2x2: main-resolution sub-clusters (numbers at cluster medians), condition, copy-number class,
# the lab sample's epithelial cells over the atlas epithelium. Step 06 does not store its epithelial UMAP, so it is
# recomputed here with step 06's calls and settings (same counts, HVGs, regression, PCs, Harmony, neighbours, seed).
cfg, icfg, seed = params["subclusters"], params["integration"], params["seed"]
epi = a[(obs["lineage"] == "epithelial").values].copy()
epi.layers["counts"] = epi.X
select_hvg(epi, cfg["n_hvg"], icfg["hvg_flavor"], icfg["batch_key"])
del epi.layers["counts"]
pca_harmony(epi, cfg["n_pcs"], icfg["batch_key"], seed, regress_out=cfg["regress_out"])
sc.pp.neighbors(epi, use_rep="X_harmony", n_neighbors=cfg["n_neighbors"], random_state=seed)
sc.tl.umap(epi, random_state=seed)
xy, eo = epi.obsm["X_umap"], epi.obs
order = np.random.default_rng(seed).permutation(epi.n_obs)
cond_name = {"normal_healthy": "normal, healthy", "HPV_infected_normal": "normal, HPV-infected", "normal_adjacent": "normal, adjacent",
             "HSIL": "HSIL", "CIN": "CIN", "tumor": "tumor, untreated", "tumor_treated": "tumor, treated",
             "LN_metastasis": "lymph-node metastasis", "unknown": "lab sample"}
class_name = {"malignant_like": "malignant-like", "cnv_low": "CNV-low", "cnv_high_uncorrelated": "CNV-high, uncorrelated"}
clusters = sorted(eo[SUB].astype(str).unique(), key=int)
panels = [(f"(a) Sub-clusters, resolution {SUB.split('_r')[-1]}", eo[SUB].astype(str).values, dict(zip(clusters, PAL))),
          ("(b) Condition", eo["condition"].astype(str).map(cond_name).values, dict(zip(cond_name.values(), PAL[::2]))),
          ("(c) Copy-number class", eo["epi_class"].astype(str).map(class_name).values,
           {"malignant-like": "#d62728", "CNV-low": "#9ecae1", "CNV-high, uncorrelated": "#ff7f0e"})]
fig, axes = plt.subplots(2, 2, figsize=(13, 11.5))
for ax, (title, v, col) in zip(axes.ravel(), panels):
    ax.scatter(xy[order, 0], xy[order, 1], c=[col[x] for x in v[order]], s=0.3, linewidths=0, rasterized=True)
    ax.set_title(title, fontsize=12); style_umap(ax)
    if title.startswith("(a)"):
        for c in clusters:
            m = v == c
            ax.text(np.median(xy[m, 0]), np.median(xy[m, 1]), c, fontsize=10, ha="center", va="center", weight="bold",
                    path_effects=[pe.withStroke(linewidth=2.5, foreground="white")])
    else:
        present = [k for k in col if k in set(v)]
        ax.legend(handles=[plt.Line2D([], [], marker="o", ls="", color=col[k], label=k, markersize=6) for k in present],
                  loc="lower left", frameon=False, fontsize=8)
lab = (eo["dataset"] == "LAB_WNX004").values
ax = axes[1, 1]
ax.scatter(xy[~lab, 0], xy[~lab, 1], c="#d9d9d9", s=0.3, linewidths=0, rasterized=True)
ax.scatter(xy[lab, 0], xy[lab, 1], c="#d62728", s=8, linewidths=0, label=f"lab sample ({int(lab.sum())} epithelial cells)")
ax.set_title("(d) Lab sample on the epithelial map", fontsize=12); style_umap(ax); ax.legend(loc="lower left", frameon=False, fontsize=8)
fig.tight_layout(); fig.savefig(fig_dir / "epithelial_map_overview.png", dpi=150, bbox_inches="tight"); plt.close(fig)
print("figures done", flush=True)
