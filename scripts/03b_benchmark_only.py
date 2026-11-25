"""Step 3b (benchmark only; rerun after the gene-space fix). Based on step 3 (CPU): UMAP + Leiden on the scANVI latent, integration benchmark on a subsample, before/after figures."""
import sys
from pathlib import Path

import pandas as pd
import scanpy as sc

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from cervatlas import load_params, project_paths
from cervatlas.utils import safe_write_h5ad
from cervatlas.benchmark import baseline_embeddings, run_scib, subsample
from cervatlas.plots import umap_panel

params = load_params()
P = project_paths(params)
fig_dir = P["results"] / "figures"
tab_dir = P["results"] / "tables"
fig_dir.mkdir(parents=True, exist_ok=True)
tab_dir.mkdir(parents=True, exist_ok=True)
a = sc.read_h5ad(P["processed"] / "atlas_integrated.h5ad")
bk = params["integration"]["batch_key"]

# benchmark only, unconditional (03 skipped it because scib_results.tsv already existed from the run before the gene-space fix)
sub = subsample(a[a.obs["coarse_label"] != "unknown"], params["integration"]["benchmark_cells"], bk, params["seed"])
baseline_embeddings(sub, bk)
keys = [k for k in ["X_pca", "X_harmony", "X_scanorama", "X_scVI", "X_scANVI"] if k in sub.obsm]
bm = run_scib(sub, keys, bk, "coarse_label")
res = bm.get_results(min_max_scale=False)
res.to_csv(tab_dir / "scib_results.tsv", sep="\t")
print(res.to_string(), flush=True)
try:
    bm.plot_results_table(min_max_scale=False, show=False, save_dir=str(fig_dir))
except Exception as e:
    print("scib plot failed:", e)

for name, rep in [("before_pca", "X_pca"), ("after_scanvi", "X_scANVI")]:
    sc.pp.neighbors(sub, use_rep=rep, key_added=name)
    sc.tl.umap(sub, neighbors_key=name, random_state=0)
    sub.obsm[f"umap_{name}"] = sub.obsm["X_umap"].copy()
    umap_panel(sub, [bk, "condition"], fig_dir / f"umap_{name}.png", basis=f"umap_{name}", ncols=2, point=1.2)


print('benchmark done', flush=True)
