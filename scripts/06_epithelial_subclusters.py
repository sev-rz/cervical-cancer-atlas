"""Step 6 (CPU): sub-clusters of all epithelial cells of all conditions, pooled (as 9 dataset papers do, e.g. Li & Hua 2022
Front Immunol p5, Liu 2023 Sci Adv p3). Treated samples and the lab patient are clustered too; downstream tests leave them out.
New HVGs on the subset, total_counts and pct_counts_mt regressed out, scaling, PCA, Harmony (batch = dataset), neighbours,
UMAP, and Louvain at each resolution of subclusters.resolutions (obs epi_louvain_r<res>; 'non_epithelial' for other cells).
Malignancy is read per cluster as its share of malignant_like cells. The tables written here are what the user reads to pick
subclusters.main_resolution: clusters per resolution, and per cluster the cells, patients, largest single-patient share,
malignant_like share and condition mix. Also Wilcoxon markers (BH) per resolution on the untreated, non-patient cells, mean
lineage scores per cluster, UMAPs."""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import scanpy as sc

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from cervatlas import load_params, project_paths
from cervatlas.annotate import lognorm_copy
from cervatlas.integrate import louvain, pca_harmony, select_hvg
from cervatlas.plots import umap_panel
from cervatlas.stats import wilcoxon_de
from cervatlas.utils import safe_write_h5ad

params = load_params()
P = project_paths(params)
cfg, icfg, seed = params["subclusters"], params["integration"], params["seed"]
fig_dir, tab_dir = P["results"] / "figures", P["results"] / "tables"
a = sc.read_h5ad(P["processed"] / "atlas_annotated.h5ad")
epi = a[(a.obs["lineage"] == "epithelial").values].copy()
print("epithelial cells:", epi.n_obs, "from", epi.obs["sample_id"].nunique(), "samples", flush=True)
epi.layers["counts"] = epi.X
select_hvg(epi, cfg["n_hvg"], icfg["hvg_flavor"], icfg["batch_key"])
del epi.layers["counts"]
pca_harmony(epi, cfg["n_pcs"], icfg["batch_key"], seed, regress_out=cfg["regress_out"])
sc.pp.neighbors(epi, use_rep="X_harmony", n_neighbors=cfg["n_neighbors"], random_state=seed)
sc.tl.umap(epi, random_state=seed)
keys = []
for r in cfg["resolutions"]:
    k = f"epi_louvain_r{r}"
    louvain(epi, r, key_added=k, seed=seed)
    keys.append(k)
    print(k, epi.obs[k].nunique(), "clusters", flush=True)

# --- resolution tables (descriptive; the user picks the main resolution from them)
o = epi.obs
score_cols = [c for c in o.columns if c.startswith("score_")]
summ, scores = [], []
for r, k in zip(cfg["resolutions"], keys):
    grp = o.groupby(k, observed=True)
    s = pd.DataFrame({"cells": grp.size(), "patients": grp["patient_id"].nunique(),
                      "top_patient": grp["patient_id"].agg(lambda x: x.value_counts().index[0]),
                      "top_patient_share": grp["patient_id"].agg(lambda x: x.value_counts().iloc[0] / len(x)),
                      "malignant_like_share": grp["epi_class"].agg(lambda x: (x == "malignant_like").mean())})
    s = s.join(pd.crosstab(o[k], o["condition"]).add_prefix("n_"))
    s.insert(0, "resolution", r)
    summ.append(s.rename_axis("cluster").reset_index())
    sc_ = grp[score_cols].mean()
    sc_.insert(0, "resolution", r)
    scores.append(sc_.rename_axis("cluster").reset_index())
summ = pd.concat(summ, ignore_index=True)
summ.to_csv(tab_dir / "epithelial_subclusters_summary.tsv", sep="\t", index=False)
pd.concat(scores, ignore_index=True).to_csv(tab_dir / "epithelial_subcluster_lineage_scores.tsv", sep="\t", index=False)
byres = summ.groupby("resolution").agg(clusters=("cluster", "size"), smallest=("cells", "min"), median_cells=("cells", "median"),
                                       largest=("cells", "max"))
byres.to_csv(tab_dir / "epithelial_subclusters_by_resolution.tsv", sep="\t")
print(byres.to_string(), flush=True)

# --- markers per resolution (Wilcoxon one-vs-rest on cells, BH; full tables). Treated samples and the lab patient are
# clustered but left out of the test; clusters with fewer than 2 tested cells are not tested.
t = epi[~epi.obs["condition"].isin(["tumor_treated", "unknown"]).values].copy()
print("marker tests use", t.n_obs, "of", epi.n_obs, "epithelial cells (tumor_treated and unknown left out)", flush=True)
tl = lognorm_copy(t)
for r, k in zip(cfg["resolutions"], keys):
    n = t.obs[k].value_counts()
    tested = sorted(n.index[n >= 2], key=int)
    if len(tested) < len(n[n > 0]):
        print(k, "clusters not tested (fewer than 2 cells):", sorted(set(n.index[n > 0]) - set(tested)), flush=True)
    de = wilcoxon_de(t, k, params["de"], groups=tested)
    de.to_csv(tab_dir / f"epithelial_subcluster_markers_r{r}.tsv.gz", sep="\t", index=False)
    print(k, "significant marker rows:", int(de["significant"].sum()), "of", len(de), flush=True)
    top = de[de["significant"] & (de["log2fc_seurat"] > 0)].sort_values("log2fc_seurat", ascending=False).groupby("group").head(3)
    genes = {g: top.loc[top["group"] == g, "names"].tolist() for g in tested if (top["group"] == g).any()}
    d = tl[tl.obs[k].isin(tested).values].copy()
    d.obs[k] = d.obs[k].cat.remove_unused_categories()
    sc.pl.dotplot(d, genes, groupby=k, show=False)
    plt.savefig(fig_dir / f"epithelial_subcluster_markers_dotplot_r{r}.png", dpi=130, bbox_inches="tight")
    plt.close("all")
umap_panel(epi, keys + ["epi_class", "condition", "dataset", "patient_id"], fig_dir / "umap_epithelial_subclusters.png", ncols=3,
           point=0.6, label_map=False)
for k in keys:
    a.obs[k] = epi.obs[k].astype(str).reindex(a.obs_names).fillna("non_epithelial").values
safe_write_h5ad(a, P["processed"] / "atlas_final.h5ad")
print("done", a.shape, flush=True)
