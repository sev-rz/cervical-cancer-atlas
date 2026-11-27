"""Step 4 (CPU): cluster-level lineage annotation, check against SCP1950 author labels, tumour-cell calling (inferCNV)."""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from sklearn.metrics import roc_auc_score

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from cervatlas import load_params, project_paths
from cervatlas.utils import safe_write_h5ad
from cervatlas.annotate import cluster_lineage, lognorm_copy, load_markers, map_author_label
from cervatlas.malignant import cnv_burden, ensure_gtf
from cervatlas.plots import umap_panel

params = load_params()
P = project_paths(params)
fig_dir, tab_dir = P["results"] / "figures", P["results"] / "tables"
a = sc.read_h5ad(P["processed"] / "atlas_integrated.h5ad")
maj = cluster_lineage(a)
print("clusters per lineage:", pd.Series(maj).value_counts().to_dict(), flush=True)

# --- validation of lineages against the SCP1950 authors' labels
scp = a.obs[a.obs["dataset"] == "SCP1950"].copy()
scp["author_lineage"] = scp["author_cell_type"].map(map_author_label)
ct = pd.crosstab(scp["author_lineage"], scp["lineage"])
ct.to_csv(tab_dir / "lineage_vs_scp1950_authors.tsv", sep="\t")
valid = scp[scp["author_lineage"] != "other"]
acc = float((valid["author_lineage"] == valid["lineage"]).mean())
print(f"lineage agreement with SCP1950 author labels: {acc:.3f} on {len(valid)} cells", flush=True)

# --- marker dot plot per lineage
b = lognorm_copy(a[np.random.default_rng(0).choice(a.n_obs, 60000, replace=False)])
mk = load_markers()
sc.pl.dotplot(b, {k: [g for g in v if g in b.var_names] for k, v in mk.items()}, groupby="lineage", show=False, save=None)
plt.savefig(fig_dir / "marker_dotplot_lineage.png", dpi=130, bbox_inches="tight")
plt.close("all")

# --- tumour-cell calling
gtf = ensure_gtf(P["interim"] / "gencode.v44.basic.annotation.gtf.gz")
ref_lin = ["T_NK", "B_plasma", "myeloid", "endothelial", "fibroblast", "smooth_muscle_pericyte", "mast"]
parts = []
for ds in sorted(a.obs["dataset"].unique()):
    sub = a[a.obs["dataset"] == ds]
    out = cnv_burden(sub, gtf, ref_lin, n_jobs=12)
    if out is None:
        print("skipped", ds, flush=True)
        continue
    parts.append(pd.DataFrame({"burden": out[1], "burden_smooth": out[2]}, index=out[0]))
    print("inferCNV done", ds, len(out[0]), "epithelial cells", flush=True)
cnv = pd.concat(parts)
a.obs["cnv_burden"] = cnv["burden"].reindex(a.obs_names).values
a.obs["cnv_burden_smooth"] = cnv["burden_smooth"].reindex(a.obs_names).values
epi = a.obs[a.obs["lineage"] == "epithelial"].copy()
normals = epi[epi["condition"].isin(["normal_healthy", "normal_adjacent", "HPV_infected_normal"])]
T = float(np.nanpercentile(normals["cnv_burden_smooth"], 95))
print("threshold (95th percentile of normal epithelium):", round(T, 5), "from", len(normals), "cells", flush=True)
a.obs["epi_class"] = "non_epithelial"
mask = a.obs["lineage"] == "epithelial"
a.obs.loc[mask, "epi_class"] = np.where(a.obs.loc[mask, "cnv_burden_smooth"] > T, "malignant_like", "cnv_low")
# validation on SCP1950 authors' malignant labels
s = a.obs[(a.obs["dataset"] == "SCP1950") & mask].copy()
s["is_malignant_author"] = s["author_cell_type"].astype(str).str.contains("malignant")
auc = float(roc_auc_score(s["is_malignant_author"], s["cnv_burden_smooth"]))
agree = float(((s["cnv_burden_smooth"] > T) == s["is_malignant_author"]).mean())
print(f"SCP1950 validation: AUC={auc:.3f}, agreement at threshold={agree:.3f}, author malignant={int(s['is_malignant_author'].sum())}/{len(s)}", flush=True)
pd.DataFrame({"threshold": [T], "scp1950_auc": [auc], "scp1950_agreement": [agree], "lineage_agreement": [acc]}).to_csv(tab_dir / "annotation_validation.tsv", sep="\t", index=False)
tab = pd.crosstab(epi["condition"], a.obs.loc[epi.index, "epi_class"])
tab.to_csv(tab_dir / "epithelial_class_by_condition.tsv", sep="\t")
print(tab.to_string(), flush=True)

fig, ax = plt.subplots(1, 2, figsize=(14, 4.5))
order = ["normal_healthy", "normal_adjacent", "HPV_infected_normal", "HSIL", "CIN", "tumor", "tumor_treated", "LN_metastasis"]
data = [epi.loc[epi["condition"] == c, "cnv_burden_smooth"].dropna() for c in order]
ax[0].boxplot(data, showfliers=False)
ax[0].axhline(T, color="red", ls="--", label="threshold")
ax[0].set_xticks(range(1, len(order) + 1)); ax[0].set_xticklabels(order, rotation=40, ha="right"); ax[0].set_ylabel("smoothed CNV burden (epithelial cells)"); ax[0].legend()
for lab, d in s.groupby("is_malignant_author"):
    ax[1].hist(d["cnv_burden_smooth"].dropna(), bins=60, alpha=0.6, density=True, label="author: malignant" if lab else "author: other epithelial")
ax[1].axvline(T, color="red", ls="--"); ax[1].set_xlabel("smoothed CNV burden (SCP1950)"); ax[1].legend()
fig.tight_layout(); fig.savefig(fig_dir / "cnv_burden_validation.png", dpi=130, bbox_inches="tight")
umap_panel(a, ["lineage", "epi_class"], fig_dir / "umap_lineage_malignant.png", ncols=2, point=0.3)
safe_write_h5ad(a, P["processed"] / "atlas_annotated.h5ad")
print("done", a.shape, flush=True)
