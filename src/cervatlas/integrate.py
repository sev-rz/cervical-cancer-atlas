"""Merge samples into one gene space, select batch-aware HVGs, train scVI and scANVI."""
from pathlib import Path

import anndata as ad
import scanpy as sc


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


def train_scvi(a_hvg, cfg, batch_key, model_dir, seed=0):
    import scvi
    scvi.settings.seed = seed
    scvi.model.SCVI.setup_anndata(a_hvg, layer="counts", batch_key=batch_key)
    m = scvi.model.SCVI(a_hvg, n_latent=cfg["n_latent"], n_layers=cfg["n_layers"], gene_likelihood="nb")
    m.train(max_epochs=cfg["max_epochs"], batch_size=1024, accelerator="gpu", early_stopping=True, early_stopping_patience=8)
    m.save(model_dir, overwrite=True, save_anndata=False)
    return m


def train_scanvi(vae, a_hvg, labels_key, cfg, model_dir):
    import scvi
    m = scvi.model.SCANVI.from_scvi_model(vae, labels_key=labels_key, unlabeled_category="unknown")
    m.train(max_epochs=cfg["max_epochs"], batch_size=1024, accelerator="gpu", n_samples_per_label=100)
    m.save(model_dir, overwrite=True, save_anndata=False)
    return m
