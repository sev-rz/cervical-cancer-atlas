"""Step 17 (CPU): inspect Fan et al. 2023 processed scRNA-seq (ScienceDB all_scRNAseq.h5ad): matrix type, counts or normalised, labels, genes, samples.
Controlled raw data (HRA004971) is NOT involved; this is the public processed file."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import anndata as ad

root = Path(__file__).resolve().parents[2]
f = root / "data/raw/FAN2023_sciencedb/all_scRNAseq.h5ad.new"
out = root / "results/tables"; lines = []
def say(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); lines.append(s)
a = ad.read_h5ad(f, backed="r")
say("shape", a.shape, "file bytes", f.stat().st_size)
say("layers", list(a.layers.keys()), "raw present", a.raw is not None, "obsm", list(a.obsm.keys()))
say("obs columns", list(a.obs.columns))
say("var columns", list(a.var.columns), "first genes", list(a.var_names[:8]))
mt = [g for g in a.var_names if str(g).startswith("MT-")]; say("MT genes", len(mt), "of", a.n_vars)
X = a.X; sub = X[:2000] if hasattr(X, "shape") else None
sub = sub.toarray() if hasattr(sub, "toarray") else np.asarray(sub)
say("X sample: min", float(sub.min()), "max", float(sub.max()), "all integer", bool(np.allclose(sub, np.round(sub))), "nonzero frac", float((sub > 0).mean()))
for c in a.obs.columns:
    s = a.obs[c]
    if s.dtype.name == "category" or s.dtype == object or s.nunique() < 60:
        say("--", c, s.nunique(), "levels:", dict(s.value_counts().head(25)))
pd.Series(lines).to_csv(out / "fan_file_inspection.txt", index=False, header=False)
say("done")
