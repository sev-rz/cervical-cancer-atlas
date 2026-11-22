"""Tumour-cell calling from inferred copy-number burden (infercnvpy), calibrated on normal epithelium."""
import urllib.request
from pathlib import Path

import numpy as np
import scanpy as sc

GTF_URL = "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/gencode.v44.basic.annotation.gtf.gz"


def ensure_gtf(dest):
    dest = Path(dest)
    if not dest.exists():
        dest.parent.mkdir(parents=True, exist_ok=True)
        urllib.request.urlretrieve(GTF_URL, dest)
    return dest


def cnv_burden(a_ds, gtf, ref_lineages, lineage_key="lineage", window=250, step=10, max_ref=8000, n_jobs=12, seed=0):
    """Per-dataset inferCNV: reference = non-epithelial cells of the same dataset. Returns a Series of per-cell burden
    (mean |inferred CNV|) and its kNN-smoothed version for the epithelial cells."""
    import infercnvpy as cnv
    rng = np.random.default_rng(seed)
    epi = np.flatnonzero((a_ds.obs[lineage_key] == "epithelial").values)
    ref = np.flatnonzero(a_ds.obs[lineage_key].isin(ref_lineages).values)
    if len(epi) < 50 or len(ref) < 100:
        return None
    ref = rng.choice(ref, min(max_ref, len(ref)), replace=False)
    b = a_ds[np.concatenate([epi, ref])].copy()
    sc.pp.normalize_total(b, target_sum=1e4)
    sc.pp.log1p(b)
    cnv.io.genomic_position_from_gtf(str(gtf), b)
    b = b[:, b.var["chromosome"].notna()].copy()
    cnv.tl.infercnv(b, reference_key=lineage_key, reference_cat=list(ref_lineages), window_size=window, step=step, n_jobs=n_jobs)
    cnv.tl.pca(b)
    cnv.pp.neighbors(b)
    burden = np.asarray(np.abs(b.obsm["X_cnv"]).mean(axis=1)).ravel()
    W = b.obsp["connectivities"]
    smooth = np.asarray(W @ burden).ravel() / np.maximum(np.asarray(W.sum(1)).ravel(), 1e-9)
    is_epi = (b.obs[lineage_key] == "epithelial").values
    return b.obs_names[is_epi], burden[is_epi], smooth[is_epi]
