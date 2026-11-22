"""Descriptive analysis of the metastatic lymph-node sample (n = 1 patient): where do its tumour cells sit in the atlas?"""
import numpy as np
import pandas as pd
from sklearn.neighbors import NearestNeighbors


def knn_context(a, query_mask, ref_mask, rep="X_scANVI", k=30, cols=("sample_id", "dataset", "fan_program", "our_program")):
    """For every query cell, find its k nearest reference cells in the latent space; return neighbour composition per column."""
    Q, R = a.obsm[rep][query_mask], a.obsm[rep][ref_mask]
    idx = NearestNeighbors(n_neighbors=k).fit(R).kneighbors(Q, return_distance=False)
    ref_obs = a.obs.loc[ref_mask]
    out = {}
    for c in cols:
        v = ref_obs[c].astype(str).values[idx.ravel()]
        out[c] = pd.Series(v).value_counts(normalize=True)
    return out


def bootstrap_fraction(labels, categories, n=1000, seed=0):
    """Fraction of cells per category with a 95% bootstrap interval (resampling cells; descriptive only)."""
    rng = np.random.default_rng(seed)
    labels = np.asarray(labels)
    res = {c: [] for c in categories}
    for _ in range(n):
        s = rng.choice(labels, len(labels))
        for c in categories:
            res[c].append((s == c).mean())
    return pd.DataFrame({c: [np.mean(v), np.percentile(v, 2.5), np.percentile(v, 97.5)] for c, v in res.items()}, index=["mean", "lo", "hi"]).T
