"""Step 2 (GPU): merge QC'd samples, marker-based coarse labels, HVGs, train scVI + scANVI, write the atlas object."""
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from cervatlas import load_params, project_paths
from cervatlas.annotate import load_markers, score_lineages
from cervatlas.integrate import merge_samples, select_hvg, train_scanvi, train_scvi

params = load_params()
P = project_paths(params)
icfg = params["integration"]
files = sorted((P["interim"] / "qc").glob("*.h5ad"))
print(len(files), "QC'd samples", flush=True)
a = merge_samples(files)
print("merged", a.shape, "genes in all samples", flush=True)
score_lineages(a, load_markers())
print(a.obs["coarse_label"].value_counts().to_dict(), flush=True)
select_hvg(a, icfg["n_hvg"], icfg["hvg_flavor"], icfg["batch_key"])
hv = a[:, a.var["highly_variable"]].copy()
mdir = P["processed"] / "models"
vae = train_scvi(hv, icfg["scvi"], icfg["batch_key"], mdir / "scvi", params["seed"])
a.obsm["X_scVI"] = vae.get_latent_representation()
sca = train_scanvi(vae, hv, "coarse_label", icfg["scanvi"], mdir / "scanvi")
a.obsm["X_scANVI"] = sca.get_latent_representation()
a.obs["scanvi_pred"] = sca.predict()
P["processed"].mkdir(parents=True, exist_ok=True)
a.write_h5ad(P["processed"] / "atlas_integrated.h5ad")
print("done", a.shape, flush=True)
