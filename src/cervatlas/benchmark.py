"""Compare integration methods with scIB metrics (scib-metrics): batch removal vs biology conservation."""
import numpy as np
import scanpy as sc


def subsample(a, n, key, seed=0):
    """Random subsample of n cells, drawn proportionally within each level of `key`."""
    rng = np.random.default_rng(seed)
    frac = min(1.0, n / a.n_obs)
    idx = np.concatenate([rng.choice(g, max(1, int(len(g) * frac)), replace=False)
                          for g in (np.flatnonzero((a.obs[key] == k).values) for k in a.obs[key].unique())])
    return a[np.sort(idx)].copy()


def baseline_embeddings(sub, batch_key):
    """PCA (no correction), Harmony and Scanorama on the same highly variable genes."""
    sc.pp.normalize_total(sub, target_sum=1e4)
    sc.pp.log1p(sub)
    hv = sub[:, sub.var["highly_variable"]].copy()
    sc.pp.scale(hv, max_value=10)
    sc.tl.pca(hv, n_comps=50, random_state=0)
    sub.obsm["X_pca"] = hv.obsm["X_pca"]
    import harmonypy as hp
    Z = np.asarray(hp.run_harmony(sub.obsm["X_pca"], sub.obs, [batch_key], random_state=0).Z_corr)
    sub.obsm["X_harmony"] = Z if Z.shape[0] == sub.n_obs else Z.T
    try:
        order = np.argsort(sub.obs[batch_key].astype(str).values, kind="stable")
        tmp = sub[order].copy()
        sc.external.pp.scanorama_integrate(tmp, key=batch_key, basis="X_pca", adjusted_basis="X_scanorama")
        sub.obsm["X_scanorama"] = tmp.obsm["X_scanorama"][np.argsort(order)]
    except Exception as e:                      # keep the benchmark going without this baseline
        print("Scanorama failed, skipped:", type(e).__name__, str(e)[:150], flush=True)
    return sub


def run_scib(sub, emb_keys, batch_key, label_key, n_jobs=8):
    from scib_metrics.benchmark import BatchCorrection, Benchmarker, BioConservation
    bm = Benchmarker(sub, batch_key=batch_key, label_key=label_key, embedding_obsm_keys=emb_keys,
                     pre_integrated_embedding_obsm_key="X_pca", bio_conservation_metrics=BioConservation(),
                     batch_correction_metrics=BatchCorrection(), n_jobs=n_jobs)
    bm.benchmark()
    return bm
