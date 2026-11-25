"""Step 21b (GPU): fair out-of-distribution test. Steps 15 and 21 only MASKED the B/plasma labels, so B cells stayed in the reference latent space (unlabelled).
Here every B/plasma cell is REMOVED from the reference (scVI and scANVI retrained), GSE197461 is mapped, and two scores are compared for the truly unseen
B/plasma query cells: low class probability and mean distance to the k nearest reference cells (cutoff = 95th percentile of the reference's own distances)."""
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
from sklearn.metrics import roc_auc_score
from sklearn.neighbors import NearestNeighbors

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from cervatlas import load_params, project_paths
from cervatlas.integrate import select_hvg, train_scanvi, train_scvi
from cervatlas.mapping import map_query

params = load_params(); P = project_paths(params); icfg = params["integration"]; tab = P["results"] / "tables"
HOLD, REMOVE, K = "GSE197461", "B_plasma", 15
a = sc.read_h5ad(P["processed"] / "atlas_integrated.h5ad")
ref = a[(a.obs["dataset"] != HOLD).values & (a.obs["coarse_label"] != REMOVE).values].copy(); qry = a[a.obs["dataset"] == HOLD].copy(); del a
print("reference", ref.shape, "query", qry.shape, flush=True)
ref.layers["counts"] = ref.X.copy(); qry.layers["counts"] = qry.X.copy()
select_hvg(ref, icfg["n_hvg"], icfg["hvg_flavor"], icfg["batch_key"]); hv = ref[:, ref.var["highly_variable"]].copy(); qh = qry[:, hv.var_names].copy()
md = P["processed"] / "models" / f"holdout_{HOLD}_removed_{REMOVE}"
vae = train_scvi(hv, icfg["scvi"], icfg["batch_key"], md / "scvi", params["seed"]); sca = train_scanvi(vae, hv, "coarse_label", icfg["scanvi"], md / "scanvi")
qh.obs["coarse_label"] = "unknown"   # query labels are not used; B_plasma is not a category of this reference
lat_ref = sca.get_latent_representation(); lat_q, pred, mq = map_query(qh, str(md / "scanvi"), icfg["batch_key"])
rs = np.random.default_rng(0).choice(len(lat_ref), min(80000, len(lat_ref)), replace=False); R = lat_ref[rs]
nn = NearestNeighbors(n_neighbors=K + 1).fit(R); dref = nn.kneighbors(R[:20000], return_distance=True)[0][:, 1:].mean(1); dq = nn.kneighbors(lat_q, return_distance=True)[0][:, :K].mean(1)
thr = float(np.percentile(dref, 95)); true = qry.obs["coarse_label"].values; unseen = true == REMOVE; known = true != "unknown"
pr = mq.predict(soft=True); pr = pr.values if hasattr(pr, "values") else np.asarray(pr); conf = pr.max(1)
row = {"model": f"reference_without_{REMOVE}_cells", "reference_cells": ref.n_obs, "unseen_query_cells": int(unseen.sum()), "threshold_95pct_reference": thr,
       "median_distance_unseen": float(np.median(dq[unseen])), "median_distance_other": float(np.median(dq[known & ~unseen])),
       "auc_distance": roc_auc_score(unseen[known], dq[known]), "auc_lowprob": roc_auc_score(unseen[known], -conf[known]),
       "unseen_flagged_by_distance": float((dq[unseen] > thr).mean()), "other_flagged_by_distance": float((dq[known & ~unseen] > thr).mean()),
       "unseen_below_0.9_prob": float((conf[unseen] < 0.9).mean()), "other_below_0.9_prob": float((conf[known & ~unseen] < 0.9).mean()),
       "unseen_predicted_as": str(pd.Series(np.asarray(pred)[unseen]).value_counts(normalize=True).round(3).head(4).to_dict())}
print(row, flush=True); pd.Series(row).to_csv(tab / "mapping_unseen_lineage_removed_v2.tsv", sep="\t", header=False); print("done", flush=True)
