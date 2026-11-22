"""Step 2 (GPU): merge QC'd samples, marker-based coarse labels, HVGs, train scVI + scANVI, write the atlas object."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from cervatlas import load_params, project_paths
from cervatlas.utils import safe_write_h5ad
from cervatlas.annotate import author_lineage_labels, load_markers, map_author_label, score_lineages
from cervatlas.integrate import merge_samples, select_hvg, train_scanvi, train_scvi

params = load_params()
P = project_paths(params)
icfg = params["integration"]
files = sorted((P["interim"] / "qc").glob("*.h5ad"))
print(len(files), "QC'd samples", flush=True)
a = merge_samples(files)
print("merged", a.shape, "genes in all samples", flush=True)
score_lineages(a, load_markers())
# SCP1950 is single-nucleus data: marker genes label it poorly, so its cells use the authors' own cell types
a.obs["coarse_label_marker"] = a.obs["coarse_label"].values
auth = author_lineage_labels(a, P["raw"])
a.obs["author_cell_type"] = auth
al = np.array([map_author_label(x) if x else "" for x in auth], dtype=object)
use = np.isin(al, ["B_plasma", "T_NK", "endothelial", "epithelial", "fibroblast", "myeloid", "smooth_muscle_pericyte", "mast"])
mk_agree = float((a.obs["coarse_label_marker"].values[use] == al[use]).mean())
print(f"SCP1950: marker labels agree with the authors' labels on {mk_agree:.3f} of {int(use.sum())} cells; authors' labels used for these cells", flush=True)
pd.DataFrame({"cells_compared": [int(use.sum())], "marker_vs_author_agreement": [mk_agree]}).to_csv(P["results"] / "tables" / "marker_vs_author_scp1950.tsv", sep="\t", index=False)
lab = np.array(a.obs["coarse_label"].astype(object).values, dtype=object, copy=True)
lab[use] = al[use]
a.obs["coarse_label"] = lab
a.obs["label_source"] = np.where(use, "author", "marker")
print(a.obs["coarse_label"].value_counts().to_dict(), flush=True)
select_hvg(a, icfg["n_hvg"], icfg["hvg_flavor"], icfg["batch_key"])
hv = a[:, a.var["highly_variable"]].copy()
mdir = P["processed"] / "models"
if (mdir / "scvi").exists() and (mdir / "scanvi" / "model.pt").exists():      # reuse trained models (rerun after a failed write)
    import scvi
    vae = scvi.model.SCVI.load(str(mdir / "scvi"), adata=hv)
    sca = scvi.model.SCANVI.load(str(mdir / "scanvi"), adata=hv)
    print("loaded saved models", flush=True)
else:
    vae = train_scvi(hv, icfg["scvi"], icfg["batch_key"], mdir / "scvi", params["seed"])
    sca = train_scanvi(vae, hv, "coarse_label", icfg["scanvi"], mdir / "scanvi")
a.obsm["X_scVI"] = vae.get_latent_representation()
a.obsm["X_scANVI"] = sca.get_latent_representation()
a.obs["scanvi_pred"] = sca.predict()
P["processed"].mkdir(parents=True, exist_ok=True)
del a.layers["counts"]          # X holds the same raw counts; halves the file size
safe_write_h5ad(a, P["processed"] / "atlas_integrated.h5ad")
print("done", a.shape, flush=True)
