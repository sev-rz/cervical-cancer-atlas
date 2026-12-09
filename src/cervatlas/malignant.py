"""Tumour-cell calling from inferred copy-number signal: burden calibrated on normal epithelium, plus the correlation of each
cell's signal with its sample's copy-number profile (Qu 2023). The inferCNV idea (Patel 2014, Tirosh 2016) is implemented here."""
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
from scipy.ndimage import uniform_filter1d
from sklearn.decomposition import PCA
from sklearn.neighbors import NearestNeighbors

GTF_URL = "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/gencode.v44.basic.annotation.gtf.gz"


def ensure_gtf(dest):
    dest = Path(dest)
    if not dest.exists():
        dest.parent.mkdir(parents=True, exist_ok=True)
        urllib.request.urlretrieve(GTF_URL, dest)
    return dest


def gene_positions(gtf):
    """Gene symbol -> chromosome/start/end from a GENCODE GTF (gene records on the main chromosomes)."""
    cols = ["chromosome", "source", "feature", "start", "end", "score", "strand", "frame", "attributes"]
    df = pd.read_csv(gtf, sep="\t", comment="#", header=None, names=cols, usecols=["chromosome", "feature", "start", "end", "attributes"])
    df = df[(df["feature"] == "gene") & df["chromosome"].str.match(r"^chr([0-9]+|X|Y)$")].copy()
    df["gene_name"] = df["attributes"].str.extract(r'gene_name "([^"]+)"')[0]
    return df.dropna(subset=["gene_name"]).drop_duplicates("gene_name").set_index("gene_name")[["chromosome", "start", "end"]]


def _chrom_key(c):
    c = c.replace("chr", "")
    return 100 + ord(c) if c in ("X", "Y") else int(c)


def infer_cnv(X, chrom, ref_mask, window=250, clip=3.0, dyn=1.5):
    """X: cells x genes (log-normalised, dense), genes already ordered by genomic position; chrom: chromosome per gene.
    Returns the denoised copy-number-like signal (cells x genes).
    The moving average is taken per chromosome over the genes that exist inside the window (no edge replication), so the
    first and last genes of a chromosome are not dominated by a single gene."""
    chrom = np.asarray(chrom).astype(str)
    R = np.clip(X - X[ref_mask].mean(0, keepdims=True), -clip, clip)
    S = np.empty_like(R)
    for c in list(dict.fromkeys(chrom.tolist())):
        idx = np.flatnonzero(chrom == c)
        size = int(min(window, len(idx)))
        num = uniform_filter1d(R[:, idx], size=size, axis=1, mode="constant", cval=0.0)
        den = uniform_filter1d(np.ones(len(idx), dtype=np.float32), size=size, mode="constant", cval=0.0)
        S[:, idx] = num / den
    S -= np.median(S, axis=1, keepdims=True)
    S -= S[ref_mask].mean(0, keepdims=True)
    S[np.abs(S) < dyn * S[ref_mask].std()] = 0
    return S


def cnv_burden(a_ds, gtf, ref_lineages, lineage_key="lineage", window=250, max_ref=8000, seed=0, k=15, return_signal=False):
    """Per-dataset copy-number burden of epithelial cells. Reference = non-epithelial cells of the same dataset.
    Returns (cell names, burden = mean |signal|, kNN-smoothed burden) for the epithelial cells, None when the dataset has
    fewer than 50 epithelial or 100 reference cells. With return_signal, also the signal of the epithelial cells
    (cells x genes of chr1-22 in genome order, float32)."""
    rng = np.random.default_rng(seed)
    epi = np.flatnonzero((a_ds.obs[lineage_key] == "epithelial").values)
    ref = np.flatnonzero(a_ds.obs[lineage_key].isin(ref_lineages).values)
    if len(epi) < 50 or len(ref) < 100:
        return None
    ref = rng.choice(ref, min(max_ref, len(ref)), replace=False)
    b = a_ds[np.concatenate([epi, ref])].copy()
    sc.pp.normalize_total(b, target_sum=1e4)
    sc.pp.log1p(b)
    pos = gene_positions(gtf)
    b = b[:, b.var_names.isin(pos.index)].copy()
    sc.pp.filter_genes(b, min_cells=max(20, int(0.01 * b.n_obs)))
    p = pos.loc[b.var_names]
    order = np.lexsort((p["start"].values, np.array([_chrom_key(c) for c in p["chromosome"]])))
    b = b[:, order].copy()
    chrom = np.asarray(p["chromosome"].values[order]).astype(str)
    keep = ~np.isin(chrom, ["chrX", "chrY"])
    b, chrom = b[:, keep].copy(), chrom[keep]
    X = b.X.toarray().astype(np.float32) if hasattr(b.X, "toarray") else np.asarray(b.X, dtype=np.float32)
    ref_mask = np.zeros(b.n_obs, bool)
    ref_mask[len(epi):] = True
    S = infer_cnv(X, chrom, ref_mask, window=window)
    burden = np.abs(S).mean(1)
    Z = PCA(n_components=30, svd_solver="randomized", random_state=seed).fit_transform(S)
    nn = NearestNeighbors(n_neighbors=k).fit(Z).kneighbors(Z, return_distance=False)
    smooth = burden[nn].mean(1)
    n = len(epi)
    if return_signal:
        return b.obs_names[:n], burden[:n], smooth[:n], S[:n].astype(np.float32)
    return b.obs_names[:n], burden[:n], smooth[:n]


def cnv_correlation(S, groups, in_profile):
    """Qu 2023 'CNV correlation': Pearson r of each cell's copy-number signal with the mean signal of the profile cells of its
    group (a sample), the cell itself left out of that mean. S: (cells, genes) signal; groups: (cells,) group label;
    in_profile: (cells,) bool, the cells that form their group's profile. Returns r: (cells,), NaN where the profile has no
    cell other than the cell itself, or where the cell's signal or its profile is constant."""
    groups, in_profile = np.asarray(groups), np.asarray(in_profile, dtype=bool)
    r = np.full(len(groups), np.nan)
    for g in pd.unique(groups):
        idx = np.flatnonzero(groups == g)
        prof = in_profile[idx]
        n = int(prof.sum())
        if n == 0:
            continue
        X = np.asarray(S[idx], dtype=np.float64)
        constant = X.max(1) == X.min(1)
        X -= X.mean(1, keepdims=True)
        t = X[prof].sum(0)                       # centred sum of the profile; centring commutes with the sum
        xx, xt, tt = np.einsum("ij,ij->i", X, X), X @ t, t @ t
        with np.errstate(divide="ignore", invalid="ignore"):
            # outside the profile: corr(x, t); inside: corr(x, t - x), the profile without the cell (scale does not change r)
            out = xt / np.sqrt(xx * tt)
            loo = (xt - xx) / np.sqrt(xx * (tt - 2 * xt + xx))
        rr = np.where(prof, loo, out)
        if n == 1:
            rr[prof] = np.nan
        rr[constant | ~np.isfinite(rr)] = np.nan
        r[idx] = rr
    return r


def cnv_signal(a_ds, gtf, ref_lineages, samples, lineage_key="lineage", window=250, max_ref=8000, per_sample=400, seed=0, return_pos=False):
    """Inferred copy-number signal (cells x genes in genome order) for epithelial cells of the given samples of one dataset.
    Same algorithm and reference as cnv_burden; returns (signal, cell names, chromosome per gene, number of reference cells)."""
    rng = np.random.default_rng(seed)
    obs = a_ds.obs
    epi_all = (obs[lineage_key] == "epithelial").values
    epi = []
    for sname in samples:
        idx = np.flatnonzero(epi_all & (obs["sample_id"] == sname).values)
        if len(idx):
            epi.append(rng.choice(idx, min(per_sample, len(idx)), replace=False))
    if not epi:
        return None
    epi = np.concatenate(epi)
    ref = np.flatnonzero(obs[lineage_key].isin(ref_lineages).values)
    ref = rng.choice(ref, min(max_ref, len(ref)), replace=False)
    b = a_ds[np.concatenate([epi, ref])].copy()
    sc.pp.normalize_total(b, target_sum=1e4)
    sc.pp.log1p(b)
    pos = gene_positions(gtf)
    b = b[:, b.var_names.isin(pos.index)].copy()
    sc.pp.filter_genes(b, min_cells=max(20, int(0.01 * b.n_obs)))
    p = pos.loc[b.var_names]
    order = np.lexsort((p["start"].values, np.array([_chrom_key(c) for c in p["chromosome"]])))
    b = b[:, order].copy()
    chrom = np.asarray(p["chromosome"].values[order]).astype(str)
    keep = ~np.isin(chrom, ["chrX", "chrY"])
    b, chrom = b[:, keep].copy(), chrom[keep]
    X = b.X.toarray().astype(np.float32) if hasattr(b.X, "toarray") else np.asarray(b.X, dtype=np.float32)
    ref_mask = np.zeros(b.n_obs, bool)
    ref_mask[len(epi):] = True
    S = infer_cnv(X, chrom, ref_mask, window=window)
    if return_pos:
        return S, b.obs_names, chrom, len(ref), p["start"].values[order][keep]
    return S, b.obs_names, chrom, len(ref)
