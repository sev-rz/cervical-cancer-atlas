"""Merge samples into one gene space, select batch-aware HVGs, PCA + Harmony, Louvain clustering."""
import random

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp


def merge_samples(files, min_frac=1.0):
    """Concatenate QC'd samples on the genes present in at least `min_frac` of samples (1.0 = all)."""
    parts = [ad.read_h5ad(f) for f in files]
    from collections import Counter
    cnt = Counter(g for p in parts for g in p.var_names)
    keep = sorted(g for g, c in cnt.items() if c >= min_frac * len(parts))
    parts = [p[:, [g for g in keep if g in p.var_names]].copy() for p in parts]
    for p in parts:
        missing = [g for g in keep if g not in p.var_names]
        assert not missing, "min_frac<1 needs zero-filling"
    a = ad.concat(parts, join="inner", merge="same")
    a.obs_names_make_unique()
    a.layers["counts"] = a.X.copy()
    return a


def select_hvg(a, n_top, flavor, batch_key):
    sc.pp.highly_variable_genes(a, n_top_genes=n_top, flavor=flavor, batch_key=batch_key, layer="counts", subset=False)
    return a


def pca_harmony(a, n_pcs, batch_key, seed=0, regress_out=()):
    """PCA of the highly variable genes and Harmony on the PCs (batch = obs[batch_key]); writes obsm X_pca and X_harmony.
    a.X holds raw counts and stays unchanged. The HVG counts are log-normalised with library sizes from all genes,
    the obs columns in `regress_out` are regressed out, then genes are scaled (max 10)."""
    import harmonypy as hp
    lib = np.asarray(a.X.sum(1)).ravel()
    hv = a[:, a.var["highly_variable"].values].copy()
    hv.X = sp.csr_matrix(sp.diags(1e4 / np.maximum(lib, 1)) @ hv.X)
    sc.pp.log1p(hv)
    if regress_out:
        sc.pp.regress_out(hv, list(regress_out))
    sc.pp.scale(hv, max_value=10)
    sc.tl.pca(hv, n_comps=n_pcs, random_state=seed)
    a.obsm["X_pca"] = hv.obsm["X_pca"]
    Z = np.asarray(hp.run_harmony(a.obsm["X_pca"], a.obs, [batch_key], random_state=seed, max_iter_harmony=20).Z_corr)  # default 10 stopped before convergence at full size
    a.obsm["X_harmony"] = Z if Z.shape[0] == a.n_obs else Z.T
    return a


def louvain(a, resolution, key_added="louvain", seed=0):
    """Louvain communities on the scanpy neighbour graph (obsp['connectivities'], edge weights used), with python-igraph's
    multilevel algorithm at the given resolution. Writes obs[key_added]: cluster ids as strings, '0' = largest cluster.
    igraph draws its random numbers from Python's `random` module, which is seeded here."""
    import igraph as ig
    C = sp.triu(a.obsp["connectivities"], k=1).tocoo()
    g = ig.Graph(n=a.n_obs, edges=list(zip(C.row.tolist(), C.col.tolist())), edge_attrs={"weight": C.data.tolist()})
    random.seed(seed)
    labels = np.asarray(g.community_multilevel(weights="weight", resolution=resolution).membership)
    by_size = np.argsort(-np.bincount(labels), kind="stable")
    rank = np.empty_like(by_size)
    rank[by_size] = np.arange(len(by_size))
    a.obs[key_added] = pd.Categorical(rank[labels].astype(str), categories=[str(i) for i in range(len(by_size))])
    return a
