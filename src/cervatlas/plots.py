"""Figures: UMAP panels coloured by metadata."""
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

PAL = plt.get_cmap("tab20").colors + plt.get_cmap("Set3").colors


def style_umap(ax):
    """Labelled axes with a visible frame (UMAP units are arbitrary, so no tick numbers)."""
    ax.set_xlabel("UMAP 1"); ax.set_ylabel("UMAP 2")
    ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(True); s.set_linewidth(0.8)


def umap_panel(a, keys, path, basis="X_umap", point=0.6, ncols=2, titles=None):
    """Scatter of a precomputed UMAP, one panel per obs column; categorical columns get a legend."""
    n = len(keys)
    rows = int(np.ceil(n / ncols))
    fig, axes = plt.subplots(rows, ncols, figsize=(6.2 * ncols, 5.6 * rows), squeeze=False)
    xy = a.obsm[basis]
    rng = np.random.default_rng(0)
    order = rng.permutation(a.n_obs)
    for ax, k in zip(axes.ravel(), keys):
        v = a.obs[k].astype(str).values
        cats = sorted(set(v))
        col = {c: PAL[i % len(PAL)] for i, c in enumerate(cats)}
        ax.scatter(xy[order, 0], xy[order, 1], c=[col[x] for x in v[order]], s=point, linewidths=0, rasterized=True)
        ax.set_title((titles or {}).get(k, k))
        style_umap(ax)
        if len(cats) <= 24:
            ax.legend(handles=[plt.Line2D([], [], marker="o", ls="", color=col[c], label=c, markersize=5) for c in cats],
                      loc="center left", bbox_to_anchor=(1.0, 0.5), frameon=False, fontsize=7)
    for ax in axes.ravel()[n:]:
        ax.axis("off")
    fig.tight_layout()
    fig.savefig(path, dpi=130, bbox_inches="tight")
    plt.close(fig)
