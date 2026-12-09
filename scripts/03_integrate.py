"""Step 3 (CPU): merge the QC'd samples of metadata/samples.tsv, marker-based coarse labels, HVGs, PCA + Harmony
(batch = dataset), neighbours, UMAP and Louvain on X_harmony; writes data/processed/atlas_integrated.h5ad and
umap_atlas_overview.png."""
import sys
from pathlib import Path

import scanpy as sc

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from cervatlas import load_params, project_paths
from cervatlas.annotate import load_markers, score_lineages
from cervatlas.integrate import louvain, merge_samples, pca_harmony, select_hvg
from cervatlas.plots import umap_panel
from cervatlas.utils import included_samples, safe_write_h5ad

params = load_params()
P = project_paths(params)
icfg = params["integration"]
files = [P["interim"] / "qc" / f"{s}.h5ad" for s in included_samples(params)["sample_id"]]
missing = [f.name for f in files if not f.exists()]
if missing:
    raise SystemExit(f"QC'd samples missing (run step 1): {missing}")
print(len(files), "QC'd samples", flush=True)
a = merge_samples(files)
print("merged", a.shape, "genes in all samples", flush=True)
score_lineages(a, load_markers())
print(a.obs["coarse_label"].value_counts().to_dict(), flush=True)
select_hvg(a, icfg["n_hvg"], icfg["hvg_flavor"], icfg["batch_key"])
pca_harmony(a, icfg["n_pcs"], icfg["batch_key"], params["seed"])
print("Harmony done", flush=True)
sc.pp.neighbors(a, use_rep="X_harmony", n_neighbors=icfg["n_neighbors"], random_state=params["seed"])
sc.tl.umap(a, random_state=params["seed"])
louvain(a, params["annotation"]["louvain_resolution"], key_added="louvain", seed=params["seed"])
print(a.obs["louvain"].nunique(), "Louvain clusters", flush=True)
fig_dir = P["results"] / "figures"
fig_dir.mkdir(parents=True, exist_ok=True)
umap_panel(a, [icfg["batch_key"], "condition", "coarse_label", "louvain"], fig_dir / "umap_atlas_overview.png", ncols=2, point=0.3)
P["processed"].mkdir(parents=True, exist_ok=True)
del a.layers["counts"]          # X holds the same raw counts; halves the file size
safe_write_h5ad(a, P["processed"] / "atlas_integrated.h5ad")
print("done", a.shape, flush=True)
