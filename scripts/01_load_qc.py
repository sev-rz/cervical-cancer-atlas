"""Step 1: load every sample, run QC, write data/interim/qc/<sample>.h5ad, qc_metrics.parquet, qc_summary.tsv."""
import os
import sys
import time
from pathlib import Path

import pandas as pd
from joblib import Parallel, delayed

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from cervatlas import load_params, project_paths
from cervatlas.io import load_sample, restrict_to_author_nuclei
from cervatlas.qc import run_qc

params = load_params()
P = project_paths(params)
samples = pd.read_csv("metadata/samples.tsv", sep="\t", dtype=str, keep_default_na=False)
samples = samples[samples["include"] == "yes"]
if os.environ.get("ONLY"):
    samples = samples[samples["sample_id"].isin(os.environ["ONLY"].split(","))]
(P["interim"] / "qc").mkdir(parents=True, exist_ok=True)
(P["results"] / "tables").mkdir(parents=True, exist_ok=True)


def one(row, tries=3):
    for i in range(tries):
        metrics, stats = _one(row)
        if metrics is not None or i == tries - 1:
            return metrics, stats
        time.sleep(5)


def _one(row):
    out_path = P["interim"] / "qc" / f"{row['sample_id']}.h5ad"
    try:
        a = load_sample(row, P["raw"], P["interim"])
        if row["dataset"] == "SCP1950":
            a = restrict_to_author_nuclei(a, P["raw"])
        out, metrics, stats = run_qc(a, params)
        out.write_h5ad(out_path)
        return metrics, stats
    except Exception as e:
        return None, {"sample_id": row["sample_id"], "error": f"{type(e).__name__}: {str(e)[:200]}"}


res = Parallel(n_jobs=int(sys.argv[1]) if len(sys.argv) > 1 else 8, verbose=5)(delayed(one)(r) for _, r in samples.iterrows())
stats = pd.DataFrame([s for _, s in res])
metrics = pd.concat([m for m, _ in res if m is not None])
tag = "_rerun" if os.environ.get("ONLY") else ""
stats.to_csv(P["results"] / "tables" / f"qc_summary{tag}.tsv", sep="\t", index=False)
metrics.to_parquet(P["interim"] / f"qc_metrics{tag}.parquet")
print(stats.to_string())
