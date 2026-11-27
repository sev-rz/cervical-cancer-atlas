"""Step 21 (GPU): distance-based out-of-distribution score for reference mapping. Class probabilities (step 15) did not flag an unseen lineage.
Here the mean distance of each mapped query cell to its k nearest reference cells in the scANVI latent space is the score. Test: the reference trained
WITHOUT the B/plasma labels, query GSE197461; are the B/plasma query cells (unseen) far from the reference? Cutoff = 95th percentile of the same distance
for reference cells (leave-one-out)."""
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
from cervatlas.integrate import select_hvg
from cervatlas.mapping import map_query

params = load_params(); P = project_paths(params); icfg = params["integration"]; tab = P["results"] / "tables"
HOLD, MASK = "GSE197461", "B_plasma"; K = 15
a = sc.read_h5ad(P["processed"] / "atlas_integrated.h5ad")
ref = a[a.obs["dataset"] != HOLD].copy(); qry = a[a.obs["dataset"] == HOLD].copy(); del a
ref.layers["counts"] = ref.X.copy(); qry.layers["counts"] = qry.X.copy()
select_hvg(ref, icfg["n_hvg"], icfg["hvg_flavor"], icfg["batch_key"]); hv = ref[:, ref.var["highly_variable"]].copy(); qh = qry[:, hv.var_names].copy()
ref.obs["label_masked"] = np.where(ref.obs["coarse_label"] == MASK, "unknown", ref.obs["coarse_label"].astype(str))
hv.obs["label_masked"] = ref.obs.loc[hv.obs_names, "label_masked"].values
import scvi
res = []
for tag, mdir in (("full_reference", P["processed"] / "models" / f"holdout_{HOLD}" / "scanvi"), (f"reference_without_{MASK}_labels", P["processed"] / "models" / f"holdout_{HOLD}_mask_{MASK}" / "scanvi")):
    m_ref = scvi.model.SCANVI.load(str(mdir), adata=hv); lat_ref = m_ref.get_latent_representation()
    lat_q, pred, mq = map_query(qh, str(mdir), icfg["batch_key"])
    rs = np.random.default_rng(0).choice(len(lat_ref), min(80000, len(lat_ref)), replace=False); R = lat_ref[rs]
    nn = NearestNeighbors(n_neighbors=K + 1).fit(R)
    dref = nn.kneighbors(R[:20000], return_distance=True)[0][:, 1:].mean(1); dq = nn.kneighbors(lat_q, return_distance=True)[0][:, :K].mean(1)
    thr = float(np.percentile(dref, 95)); true = qry.obs["coarse_label"].values; unseen = true == MASK
    pr = mq.predict(soft=True); pr = pr.values if hasattr(pr, "values") else np.asarray(pr); conf = pr.max(1)
    known = true != "unknown"
    row = {"model": tag, "threshold_95pct_reference": thr, "median_distance_reference": float(np.median(dref)), "median_distance_B_plasma_query": float(np.median(dq[unseen])), "median_distance_other_query": float(np.median(dq[known & ~unseen])),
           "auc_distance_unseenB_vs_others": roc_auc_score(unseen[known], dq[known]), "auc_lowprob_unseenB_vs_others": roc_auc_score(unseen[known], -conf[known]),
           "flagged_far_B_plasma": float((dq[unseen] > thr).mean()), "flagged_far_other_lineages": float((dq[known & ~unseen] > thr).mean())}
    res.append(row); print(row, flush=True)
    pd.DataFrame({"true": true, "distance": dq, "max_prob": conf}).groupby("true").agg(cells=("distance", "size"), median_distance=("distance", "median"), share_far=("distance", lambda x: float((x > thr).mean())), median_prob=("max_prob", "median")).round(3).to_csv(tab / f"mapping_ood_by_lineage_{tag}_v2.tsv", sep="\t")
pd.DataFrame(res).to_csv(tab / "mapping_ood_summary_v2.tsv", sep="\t", index=False); print("done", flush=True)
