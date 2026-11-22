"""Step 7 (GPU): leave-one-dataset-out test of reference mapping. Train a scANVI reference without GSE197461
(different chemistry: 10x 5'), map its cells with scArches, compare predicted lineages with marker-based labels."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from cervatlas import load_params, project_paths
from cervatlas.integrate import select_hvg, train_scanvi, train_scvi
from cervatlas.mapping import accuracy_table, map_query
from cervatlas.plots import umap_panel

params = load_params()
P = project_paths(params)
icfg = params["integration"]
HOLD = sys.argv[1] if len(sys.argv) > 1 else "GSE197461"
a = sc.read_h5ad(P["processed"] / "atlas_integrated.h5ad")
ref = a[a.obs["dataset"] != HOLD].copy()
qry = a[a.obs["dataset"] == HOLD].copy()
ref.layers["counts"] = ref.X.copy()
qry.layers["counts"] = qry.X.copy()
print("reference", ref.shape, "query", qry.shape, flush=True)
select_hvg(ref, icfg["n_hvg"], icfg["hvg_flavor"], icfg["batch_key"])
hv = ref[:, ref.var["highly_variable"]].copy()
mdir = P["processed"] / "models" / f"holdout_{HOLD}"
vae = train_scvi(hv, icfg["scvi"], icfg["batch_key"], mdir / "scvi", params["seed"])
sca = train_scanvi(vae, hv, "coarse_label", icfg["scanvi"], mdir / "scanvi")
ref.obsm["X_scANVI_holdout"] = sca.get_latent_representation()
qh = qry[:, hv.var_names].copy()
lat, pred, _ = map_query(qh, str(mdir / "scanvi"), icfg["batch_key"])
qry.obs["mapped_pred"] = pred
tab = accuracy_table(qry.obs["coarse_label"], qry.obs["mapped_pred"])
tab.to_csv(P["results"] / "tables" / f"mapping_test_{HOLD}.tsv", sep="\t")
print(tab.to_string(), flush=True)
conf = pd.crosstab(qry.obs["coarse_label"], qry.obs["mapped_pred"])
conf.to_csv(P["results"] / "tables" / f"mapping_confusion_{HOLD}.tsv", sep="\t")
# joint UMAP of the reference (subsample) and the mapped query
rs = ref[np.random.default_rng(0).choice(ref.n_obs, min(60000, ref.n_obs), replace=False)].copy()
joint = sc.AnnData(obs=pd.concat([rs.obs[["dataset", "coarse_label"]].assign(role="reference"), qry.obs[["dataset", "mapped_pred"]].rename(columns={"mapped_pred": "coarse_label"}).assign(role="mapped query")]))
joint.obsm["X_lat"] = np.vstack([rs.obsm["X_scANVI_holdout"], lat])
sc.pp.neighbors(joint, use_rep="X_lat"); sc.tl.umap(joint, random_state=0)
umap_panel(joint, ["role", "coarse_label"], P["results"] / "figures" / f"umap_mapping_test_{HOLD}.png", ncols=2, point=1.0)
print("done", flush=True)
