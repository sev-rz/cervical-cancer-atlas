"""Readers for every raw format in the atlas. Output is always an AnnData with raw counts (cells x genes),
gene symbols as var_names (duplicates summed), the sample-table row copied into obs, and obs['author_cluster']
(the authors' cluster of the cell where a deposit has one, GSE297041; '' elsewhere)."""
import glob
import tarfile
import zipfile
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.io as sio
import scipy.sparse as sp

META_COLS = ["sample_id", "dataset", "patient_id", "condition", "histology", "stage", "hpv", "chemistry", "input",
             "site", "treatment", "naive", "is_metastatic_tissue", "patient_nodal_or_distant_status"]


def _collapse(X, names, ids):
    """Sum columns that share a gene symbol."""
    names = pd.Index(names)
    if names.is_unique:
        return X, names, np.asarray(ids)
    codes, uniq = pd.factorize(names)
    M = sp.csr_matrix((np.ones(len(codes), dtype=np.float32), (np.arange(len(codes)), codes)), shape=(len(codes), len(uniq)))
    first = pd.Series(np.asarray(ids)).groupby(codes).first().values
    return (X @ M).tocsr(), pd.Index(uniq), first


def _build(X, symbols, ids, barcodes, row):
    X = sp.csr_matrix(X, dtype=np.float32)
    X, symbols, ids = _collapse(X, symbols, ids)
    a = ad.AnnData(X)
    a.var_names = symbols.astype(str)
    a.var["gene_id"] = ids
    a.obs_names = [f"{row['sample_id']}:{b}" for b in barcodes]
    a.obs["barcode"] = list(barcodes)
    for c in META_COLS:
        a.obs[c] = row[c]
    a.obs["author_cluster"] = ""        # every sample needs the column: the atlas merge keeps only columns all samples share
    return a


def _mtx(mtx, barcodes, features, row, features_have_header=False):
    X = sio.mmread(mtx).T.tocsr()                       # file is genes x cells
    feat = pd.read_csv(features, sep="\t", header=None)
    if feat.shape[1] > 2 and "Gene Expression" in set(feat[2]):
        keep = (feat[2] == "Gene Expression").values
        X, feat = X[:, np.flatnonzero(keep)], feat[keep]
    ids, sym = feat[0].values, (feat[1] if feat.shape[1] > 1 else feat[0]).values
    bc = pd.read_csv(barcodes, sep="\t", header=None, dtype=str)[0].values   # BD Rhapsody barcodes are integers
    return _build(X, sym, ids, bc, row)


def _dense(path, row, sep="\t"):
    df = pd.read_csv(path, sep=sep, comment="#", index_col=0)
    if df.index.astype(str).str.contains(r"[ACGT]{14,}").mean() > 0.5:   # some tables store cells in rows
        df = df.T
    return _build(sp.csr_matrix(df.values.T), df.index.values, df.index.values, df.columns.values, row)


def _extract(tar_path, out):
    """Extract an archive and check every file against its size in the archive. An interrupted extraction (for example a
    Lustre I/O error) used to leave a truncated file that later runs reused as complete; now it is detected and redone."""
    out.mkdir(parents=True, exist_ok=True)
    with tarfile.open(tar_path) as t:
        members = [m for m in t.getmembers() if m.isfile()]

        def complete():
            return all((out / m.name).exists() and (out / m.name).stat().st_size == m.size for m in members)

        if not complete():
            t.extractall(out)
        if not complete():
            raise OSError(f"extraction of {tar_path} is incomplete")
    return out


def _extract_zip(zip_path, out):
    """Same as _extract for a zip archive (lab patient BD Rhapsody MEX files)."""
    out.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(zip_path) as z:
        members = [m for m in z.infolist() if not m.is_dir()]

        def complete():
            return all((out / m.filename).exists() and (out / m.filename).stat().st_size == m.file_size for m in members)

        if not complete():
            z.extractall(out)
        if not complete():
            raise OSError(f"extraction of {zip_path} is incomplete")
    return out


def load_sample(row, raw, interim):
    """Dispatch on row['loader']; `raw` and `interim` are Paths."""
    ds, rel, kind = row["dataset"], row["path"], row["loader"]
    if kind == "mtx_prefix":
        p = raw / rel
        return _mtx(f"{p}matrix.mtx.gz", f"{p}barcodes.tsv.gz", f"{p}features.tsv.gz", row)
    if kind == "csv_dense":
        return _dense(raw / rel, row, sep=",")
    ext = interim / "extracted" / ds
    if kind in ("mtx_gsm", "mtx_gsm_dot"):
        d = _extract(raw / ds / f"{ds}_RAW.tar", ext)
        p = d / Path(rel).name
        return _mtx(f"{p}matrix.mtx.gz", f"{p}barcodes.tsv.gz", f"{p}features.tsv.gz", row)
    if kind == "tar_mtx":
        d = _extract(raw / ds / f"{ds}_RAW.tar", ext)
        sub = ext / Path(rel).name
        if not sub.exists():
            for t in d.glob("*.tar.gz"):
                with tarfile.open(t) as tt:
                    tt.extractall(ext)
        return _mtx(sub / "matrix.mtx.gz", sub / "barcodes.tsv.gz", sub / "features.tsv.gz", row)
    if kind == "dense_txt":
        d = _extract(raw / ds / f"{ds}_RAW.tar", ext)
        return _dense(d / Path(rel).name, row)
    if kind == "count_tar":
        name = Path(rel).name
        tarf = glob.glob(str(raw / ds / f"{name}_*.tar.gz"))[0]
        d = _extract(Path(tarf), ext / name)
        return _dense(next(d.glob("*.count.txt")), row)
    if kind == "h5ad_subset":
        return _h5ad_subset(raw / ds / f"{ds}.h5ad", Path(rel).name, row)
    if kind == "mex_zip":
        d = _extract_zip(raw / rel, ext / row["sample_id"])
        return _mtx(d / "matrix.mtx.gz", d / "barcodes.tsv.gz", d / "features.tsv.gz", row)
    raise ValueError(kind)


def _h5ad_subset(path, sample, row, key="sampleID_v2"):
    """One sample from a combined per-study h5ad with raw counts in X (GSE297041: Seurat object converted by sc-hub).
    The authors' Seurat cluster of each cell ('seurat_clusters', unnamed) goes to obs['author_cluster']."""
    full = ad.read_h5ad(path, backed="r")
    sub = full[(full.obs[key] == sample).values].to_memory()
    a = _build(sub.X, sub.var_names.values, sub.var_names.values, sub.obs_names.values, row)
    a.obs["author_cluster"] = sub.obs["seurat_clusters"].astype(str).values
    return a
