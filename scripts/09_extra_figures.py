"""Step 9 (CPU): figures in the style of published atlas papers: overview schematic, scIB score table, ordered composition
bars with a group band, patient-coloured UMAP and per-sample copy-number heatmaps."""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from matplotlib.patches import FancyBboxPatch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from cervatlas import load_params, project_paths
from cervatlas.malignant import cnv_signal, ensure_gtf
from cervatlas.plots import umap_panel

params = load_params()
P = project_paths(params)
fig_dir, tab_dir = P["results"] / "figures", P["results"] / "tables"

# ---------- 1. overview schematic
fig, ax = plt.subplots(figsize=(13, 3.6)); ax.set_xlim(0, 13); ax.set_ylim(0, 3.6); ax.axis("off")
steps = [("Public data", "7 datasets, 44 samples\\nnormal, HPV, CIN, HSIL,\\ntumor, 1 lymph node"), ("QC", "genes, UMI, mito %,\\nScrublet doublets\\n347,281 cells"),
         ("Integration", "scVI / scANVI\\nbatch = dataset\\nscIB benchmark"), ("Annotation", "marker lineages\\n+ authors' labels\\n(SCP1950)"),
         ("Tumor cells", "copy-number burden\\nvs. normal epithelium"), ("Programs", "per-tumor NMF\\nFan meta-programs"), ("Analyses", "node vs primary\\nprecancer, pseudobulk,\\nscCODA, mapping")]
w, gap = 1.62, 0.28
for i, (t, d) in enumerate(steps):
    x = 0.2 + i * (w + gap)
    ax.add_patch(FancyBboxPatch((x, 0.6), w, 2.3, boxstyle="round,pad=0.03", fc="#e8eef7", ec="#4477aa", lw=1.2))
    ax.text(x + w / 2, 2.55, t, ha="center", va="center", weight="bold", fontsize=10)
    ax.text(x + w / 2, 1.45, d.replace("\\n", "\n"), ha="center", va="center", fontsize=8)
    if i < len(steps) - 1:
        ax.annotate("", xy=(x + w + gap - 0.02, 1.75), xytext=(x + w + 0.02, 1.75), arrowprops=dict(arrowstyle="->", lw=1.4, color="#4477aa"))
ax.text(6.5, 0.2, "Caveat: tumor-cell calls and program assignment are provisional (see Limitations).", ha="center", fontsize=8, style="italic")
fig.savefig(fig_dir / "overview_schematic.png", dpi=170, bbox_inches="tight"); plt.close(fig)

# ---------- 2. scIB score table (batch correction vs biology conservation)
d = pd.read_csv(tab_dir / "scib_results.tsv", sep="\t", index_col=0).drop("Metric Type", errors="ignore").astype(float)
d = d.sort_values("Total", ascending=False)
names = {"X_pca": "PCA (uncorrected)", "X_harmony": "Harmony", "X_scanorama": "Scanorama", "X_scVI": "scVI", "X_scANVI": "scANVI"}
bio = ["Isolated labels", "KMeans NMI", "KMeans ARI", "Silhouette label", "cLISI"]
bat = ["iLISI", "KBET", "Graph connectivity", "PCR comparison", "BRAS"]
cols = bat + bio
fig, (ax, ax2) = plt.subplots(1, 2, figsize=(12, 3), gridspec_kw={"width_ratios": [3.2, 1]})
for r, (m, row) in enumerate(d.iterrows()):
    for c, k in enumerate(cols):
        ax.scatter(c, -r, s=40 + 520 * row[k], c=[plt.cm.viridis(row[k])], edgecolors="none")
ax.set_xticks(range(len(cols))); ax.set_xticklabels(cols, rotation=40, ha="right", fontsize=8)
ax.set_yticks([-i for i in range(len(d))]); ax.set_yticklabels([names.get(i, i) for i in d.index], fontsize=9)
ax.axvline(len(bat) - 0.5, color="grey", lw=0.8, ls="--"); ax.set_xlim(-0.7, len(cols) - 0.3); ax.set_ylim(-len(d) + 0.4, 0.6)
ax.text((len(bat) - 1) / 2, 0.75, "Batch correction", ha="center", weight="bold", fontsize=9); ax.text(len(bat) + (len(bio) - 1) / 2, 0.75, "Bio conservation", ha="center", weight="bold", fontsize=9)
y = np.arange(len(d))
for off, k, colr in ((-0.27, "Batch correction", "#ee7733"), (0, "Bio conservation", "#009988"), (0.27, "Total", "#333333")):
    ax2.barh(y + off, d[k].values, height=0.25, color=colr, label=k)
ax2.set_yticks(y); ax2.set_yticklabels([]); ax2.invert_yaxis(); ax2.set_xlim(0, 0.8); ax2.legend(fontsize=7, frameon=False, loc="lower right"); ax2.set_xlabel("aggregate score", fontsize=8)
for s_ in ("top", "right"): ax2.spines[s_].set_visible(False)
fig.tight_layout(); fig.savefig(fig_dir / "scib_table.png", dpi=170, bbox_inches="tight"); plt.close(fig)

# ---------- 3-5 need the atlas
a = sc.read_h5ad(P["processed"] / "atlas_final.h5ad")
obs = a.obs
# patient-coloured UMAP (mixing)
umap_panel(a, ["patient_id"], fig_dir / "umap_by_patient.png", ncols=1, point=0.3, label_map=False, legend_max=60)

# composition bars ordered by condition with a group band
cond_order = ["normal_healthy", "HPV_infected_normal", "normal_adjacent", "HSIL", "CIN", "tumor", "tumor_treated", "LN_metastasis"]
cond_col = dict(zip(cond_order, plt.get_cmap("Set2").colors))
comp = pd.crosstab(obs["sample_id"], obs["lineage"], normalize="index")
cond_of = obs.groupby("sample_id", observed=True)["condition"].first()
ordered = sorted(comp.index, key=lambda s_: (cond_order.index(cond_of[s_]) if cond_of[s_] in cond_order else 99, s_))
fig, (axb, axg) = plt.subplots(2, 1, figsize=(15, 5.4), gridspec_kw={"height_ratios": [20, 1], "hspace": 0.03}, sharex=True)
comp.loc[ordered].plot(kind="bar", stacked=True, ax=axb, colormap="tab20", width=0.92, legend=False)
axb.set_ylabel("fraction of cells"); axb.set_xlabel(""); axb.set_xticks([])
axg.imshow([[cond_order.index(cond_of[s_]) if cond_of[s_] in cond_order else 0 for s_ in ordered]], aspect="auto",
           cmap=matplotlib.colors.ListedColormap([cond_col[c] for c in cond_order]), vmin=-0.5, vmax=len(cond_order) - 0.5)
axg.set_yticks([]); axg.set_xticks(range(len(ordered))); axg.set_xticklabels(ordered, rotation=90, fontsize=6)
h_, l_ = axb.get_legend_handles_labels()
fig.legend(handles=[plt.Rectangle((0, 0), 1, 1, color=plt.get_cmap("tab20")(i / 20)) for i in range(len(l_))], labels=l_, loc="upper left", bbox_to_anchor=(0.905, 0.88), frameon=False, fontsize=8, title="lineage")
fig.legend(handles=[plt.Rectangle((0, 0), 1, 1, color=cond_col[c]) for c in cond_order], labels=cond_order, loc="center left", bbox_to_anchor=(0.905, 0.3), frameon=False, fontsize=8, title="condition")
fig.savefig(fig_dir / "lineage_composition_by_sample.png", dpi=150, bbox_inches="tight"); plt.close(fig)

# per-sample copy-number heatmaps
gtf = ensure_gtf(P["interim"] / "gencode.v44.basic.annotation.gtf.gz")
ref_lin = ["T_NK", "B_plasma", "myeloid", "endothelial", "fibroblast", "smooth_muscle_pericyte", "mast"]
wanted = ["FUD_N2", "FUD_H2", "FUD_T3", "FUD_L1", "G168652_T", "SCP1950_CCI_2"]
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
lim = np.percentile(np.abs(np.concatenate([p_[1].ravel() for p_ in panels])), 99.5)
n = len(panels); ncol = 3; nrow = int(np.ceil(n / ncol))
fig = plt.figure(figsize=(6.2 * ncol, 4.4 * nrow))
gs = fig.add_gridspec(nrow, ncol, hspace=0.45, wspace=0.12)
cls_col = {"malignant_like": "#d62728", "cnv_low": "#1f77b4", "reference": "#999999"}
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
fig.legend(handles=[plt.Rectangle((0, 0), 1, 1, color=c) for c in cls_col.values()], labels=["malignant-like", "CNV-low", "reference (non-epithelial)"], loc="lower center", ncol=3, frameon=False, fontsize=8)
fig.savefig(fig_dir / "cnv_heatmap_by_sample.png", dpi=150, bbox_inches="tight"); plt.close(fig)
print("figures done", flush=True)
