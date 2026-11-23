"""Step 8 (CPU): regenerate the UMAP figures with labelled axes (before/after integration on the benchmark subsample,
atlas overview, lineage/tumour-call panels). Uses saved objects only; the benchmark itself is not rerun."""
import sys
from pathlib import Path

import scanpy as sc

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from cervatlas import load_params, project_paths
from cervatlas.benchmark import baseline_embeddings, subsample
from cervatlas.plots import umap_panel

params = load_params()
P = project_paths(params)
fig_dir = P["results"] / "figures"
bk = params["integration"]["batch_key"]

a = sc.read_h5ad(P["processed"] / "atlas_final.h5ad")
umap_panel(a, [bk, "condition", "coarse_label", "scanvi_pred"], fig_dir / "umap_atlas_overview.png", ncols=2, point=0.3)
umap_panel(a, ["lineage", "epi_class"], fig_dir / "umap_lineage_malignant.png", ncols=2, point=0.3)
print("atlas panels done", flush=True)

b = sc.read_h5ad(P["processed"] / "atlas_integrated.h5ad")
sub = subsample(b[b.obs["coarse_label"] != "unknown"], params["integration"]["benchmark_cells"], bk, params["seed"])
baseline_embeddings(sub, bk)
for name, rep in [("before_pca", "X_pca"), ("after_scanvi", "X_scANVI")]:
    sc.pp.neighbors(sub, use_rep=rep, key_added=name)
    sc.tl.umap(sub, neighbors_key=name, random_state=0)
    sub.obsm[f"umap_{name}"] = sub.obsm["X_umap"].copy()
    umap_panel(sub, [bk, "condition"], fig_dir / f"umap_{name}.png", basis=f"umap_{name}", ncols=2, point=1.2)
print("before/after done", flush=True)
