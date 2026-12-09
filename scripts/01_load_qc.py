"""Step 1 (CPU): load every included sample of one dataset (--dataset) or of all datasets, run QC, write
data/interim/qc/<sample>.h5ad and the per-dataset tables data/interim/qc_tables/<dataset>_{summary.tsv,metrics.parquet}
(step 2 merges them). A twin run keeps `twin.cells_per_sample` random QC-passing cells per sample.
The step exits with an error when any sample failed; the samples that worked are written all the same."""
import argparse
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from joblib import Parallel, delayed

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from cervatlas import load_params, project_paths
from cervatlas.io import load_sample
from cervatlas.qc import run_qc
from cervatlas.utils import included_samples

ap = argparse.ArgumentParser()
ap.add_argument("--dataset", help="one dataset id of metadata/samples.tsv (default: all included datasets)")
ap.add_argument("--jobs", type=int, default=4, help="samples loaded in parallel")
args = ap.parse_args()
params = load_params()
P = project_paths(params)
samples = included_samples(params)
if args.dataset:
    if args.dataset not in set(samples["dataset"]):
        raise SystemExit(f"--dataset {args.dataset}: no included sample in metadata/samples.tsv for this run")
    samples = samples[samples["dataset"] == args.dataset]
(P["interim"] / "qc").mkdir(parents=True, exist_ok=True)
(P["interim"] / "qc_tables").mkdir(parents=True, exist_ok=True)
n_keep = params["twin"]["cells_per_sample"]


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
        out, metrics, stats = run_qc(a, params)
        if n_keep and out.n_obs > n_keep:
            out = out[np.sort(np.random.default_rng(params["seed"]).choice(out.n_obs, n_keep, replace=False))].copy()
            stats["cells_twin"] = out.n_obs
        out.write_h5ad(out_path)
        return metrics, stats
    except Exception as e:
        return None, {"sample_id": row["sample_id"], "error": f"{type(e).__name__}: {str(e)[:200]}"}


failed = []
for ds, rows in samples.groupby("dataset"):
    res = Parallel(n_jobs=args.jobs, verbose=5)(delayed(one)(r) for _, r in rows.iterrows())
    stats = pd.DataFrame([s for _, s in res])
    stats.to_csv(P["interim"] / "qc_tables" / f"{ds}_summary.tsv", sep="\t", index=False)
    ok = [m for m, _ in res if m is not None]
    if ok:
        pd.concat(ok).to_parquet(P["interim"] / "qc_tables" / f"{ds}_metrics.parquet")
    print(stats.to_string(), flush=True)
    if "error" in stats:
        failed += stats.loc[stats["error"].notna(), "sample_id"].tolist()
if failed:
    raise SystemExit(f"QC failed for {len(failed)} samples: {failed}")
print("done", flush=True)
