"""Per-sample quality control: metrics, doublets, filtering. Same rules for every sample (config/params.yaml)."""
import numpy as np
import scanpy as sc


def add_metrics(a):
    a.var["mt"] = a.var_names.str.startswith("MT-")
    a.var["hb"] = a.var_names.str.match(r"^HB[AB]")
    sc.pp.calculate_qc_metrics(a, qc_vars=["mt", "hb"], percent_top=None, log1p=False, inplace=True)
    return a


def call_doublets(a, expected_rate, threshold, seed=0):
    """Scrublet on raw counts of one sample (doublets are only meaningful within a sample); one fixed score threshold for all samples."""
    import scrublet as scr
    a.obs["doublet_score"] = np.nan
    a.obs["predicted_doublet"] = False
    if a.n_obs < 500:
        return a
    try:
        s = scr.Scrublet(a.X, expected_doublet_rate=expected_rate, random_state=seed)
        score, _ = s.scrub_doublets(min_counts=2, min_cells=3, n_prin_comps=30, verbose=False)
        pred = s.call_doublets(threshold=threshold, verbose=False)
        a.obs["doublet_score"], a.obs["predicted_doublet"] = score, pred
    except Exception as e:                       # tiny or degenerate sample
        a.uns["doublet_error"] = str(e)[:200]
    return a


def effective_qc(a, params):
    """Global QC thresholds, replaced by the dataset-specific rule (params['qc_overrides']) when the sample's dataset has one."""
    qc = dict(params["qc"])
    ds = str(a.obs["dataset"].iloc[0]) if "dataset" in a.obs else ""
    qc.update((params.get("qc_overrides") or {}).get(ds, {}))
    return qc


def filter_cells(a, qc):
    """Keep cells within the QC bounds. A missing or null max_umi / max_genes means no upper bound
    (pandas 3: Series.between(200, None) is False for every cell, which once would have dropped all cells)."""
    o = a.obs
    keep = (
        (o["n_genes_by_counts"] >= qc["min_genes"])
        & (o["total_counts"] >= qc["min_umi"])
        & (o["pct_counts_mt"] <= qc["max_pct_mito"])
        & (~o["predicted_doublet"].astype(bool))
    )
    if qc.get("max_umi") is not None:
        keep &= o["total_counts"] <= qc["max_umi"]
    if qc.get("max_genes") is not None:
        keep &= o["n_genes_by_counts"] <= qc["max_genes"]
    a.obs["qc_pass"] = keep.values
    return a[keep.values].copy()


def run_qc(a, params):
    qc = effective_qc(a, params)
    add_metrics(a)
    n0 = a.n_obs
    call_doublets(a, qc["doublet_expected_rate"], qc["doublet_score_threshold"], params["seed"])
    metrics = a.obs[["sample_id", "total_counts", "n_genes_by_counts", "pct_counts_mt", "pct_counts_hb", "doublet_score", "predicted_doublet"]].copy()
    out = filter_cells(a, qc)
    # genes are NOT filtered per sample: dropping zero-count genes here made the shared gene space (intersection over samples) lose
    # KRT5, AGR2, POSTN, SERPINB3/4 and others (bug found 2026-11-24); later steps filter genes on the combined data
    stats = {"sample_id": a.obs["sample_id"].iloc[0], "cells_raw": n0, "doublets": int(a.obs["predicted_doublet"].sum()),
             "cells_qc": out.n_obs, "median_genes": float(out.obs["n_genes_by_counts"].median()),
             "median_umi": float(out.obs["total_counts"].median()), "median_mito": float(out.obs["pct_counts_mt"].median())}
    return out, metrics, stats
