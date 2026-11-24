"""Step 15 (GPU): mapping with uncertainty (proposal 5, scArches/HLCA practice). (a) soft scANVI predictions of the held-out GSE197461:
 coverage and accuracy when low-confidence cells are called unknown; (b) a reference trained WITHOUT the B/plasma lineage labels (set to unknown):
 are query B/plasma cells flagged as uncertain? (labels not used in training)"""
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from cervatlas import load_params, project_paths
from cervatlas.integrate import select_hvg, train_scanvi, train_scvi
from cervatlas.mapping import map_query

params = load_params(); P = project_paths(params); icfg = params["integration"]; tab = P["results"] / "tables"
HOLD, MASK = "GSE197461", "B_plasma"
a = sc.read_h5ad(P["processed"] / "atlas_integrated.h5ad")
ref = a[a.obs["dataset"] != HOLD].copy(); qry = a[a.obs["dataset"] == HOLD].copy(); del a
ref.layers["counts"] = ref.X.copy(); qry.layers["counts"] = qry.X.copy()
select_hvg(ref, icfg["n_hvg"], icfg["hvg_flavor"], icfg["batch_key"]); hv = ref[:, ref.var["highly_variable"]].copy(); qh = qry[:, hv.var_names].copy()


def soft(mdir):
    lat, pred, m = map_query(qh, str(mdir), icfg["batch_key"])
    pr = m.predict(soft=True); pr = pr if isinstance(pr, pd.DataFrame) else pd.DataFrame(pr, columns=m.adata.obs["_scvi_labels"].astype(str).unique())
    pr.index = qh.obs_names; return pr


def thresholds(pr, true, tag):
    maxp, top = pr.max(1), pr.idxmax(1); rows = []
    ok = (top.values == np.asarray(true)); known = np.asarray(true) != "unknown"
    for thr in (0.0, 0.5, 0.7, 0.9, 0.95):
        conf = maxp.values >= thr
        rows.append({"model": tag, "threshold": thr, "coverage": float((conf & known).sum() / known.sum()), "accuracy_among_confident": float(ok[conf & known].mean()), "flagged_unknown": float((~conf & known).mean())})
    d = pd.DataFrame({"true": np.asarray(true), "maxp": maxp.values}); d = d[d["true"] != "unknown"]
    per = d.groupby("true")["maxp"].agg(["size", "median", lambda x: (x < 0.9).mean()]); per.columns = ["cells", "median_max_probability", "share_below_0.9"]; per.insert(0, "model", tag)
    return pd.DataFrame(rows), per


mdir = P["processed"] / "models" / f"holdout_{HOLD}" / "scanvi"
pr = soft(mdir); t1, p1 = thresholds(pr, qry.obs["coarse_label"].values, "full_reference")
print(t1.round(3).to_string(), "\n", p1.round(3).to_string(), flush=True)
# (b) reference without B/plasma labels
ref.obs["label_masked"] = np.where(ref.obs["coarse_label"] == MASK, "unknown", ref.obs["coarse_label"].astype(str))
hv.obs["label_masked"] = ref.obs.loc[hv.obs_names, "label_masked"].values
md2 = P["processed"] / "models" / f"holdout_{HOLD}_mask_{MASK}"
vae = train_scvi(hv, icfg["scvi"], icfg["batch_key"], md2 / "scvi", params["seed"]); train_scanvi(vae, hv, "label_masked", icfg["scanvi"], md2 / "scanvi")
pr2 = soft(md2 / "scanvi"); t2, p2 = thresholds(pr2, qry.obs["coarse_label"].values, f"reference_without_{MASK}_labels")
b = qry.obs["coarse_label"].values == MASK
top2 = pr2.idxmax(1)[b].value_counts(normalize=True).round(3).to_dict()
print(t2.round(3).to_string(), "\n", p2.round(3).to_string(), "\nquery B/plasma predicted as:", top2, flush=True)
pd.concat([t1, t2]).to_csv(tab / "mapping_uncertainty_thresholds.tsv", sep="\t", index=False); pd.concat([p1, p2]).to_csv(tab / "mapping_uncertainty_per_lineage.tsv", sep="\t")
pd.Series(top2).to_csv(tab / "mapping_unseen_lineage_Bplasma_predicted_as.tsv", sep="\t", header=False); print("done", flush=True)
