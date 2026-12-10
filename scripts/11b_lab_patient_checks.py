"""Step 11b (CPU): follow-up checks of the lab patient (step 11); the patient's cells are read from the atlas (dataset LAB_WNX004).
(a) atlas base rates of each condition per lineage (to read the neighbour shares of step 11); (b) marker genes of the patient's epithelium and
the histology of its 30 nearest cells of other samples in X_harmony; (c) copy-number calibration: atlas epithelium scored with a myeloid-only reference (the patient's
reference is almost all myeloid) and a matched threshold; (d) arm-level copy-number calls of the patient's epithelium; (e) SPP1 in myeloid
and T/NK cells, depth-matched detection and CP10k levels per atlas sample; (f) copy-number heatmap and arm figure; (g) mixing: share of
each cell's 30 nearest cells from its own sample, the patient against whole-cell samples of similar size."""
import sys
from pathlib import Path

import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from sklearn.neighbors import NearestNeighbors

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from cervatlas import load_params, project_paths
from cervatlas.malignant import cnv_burden, cnv_signal, ensure_gtf
from cervatlas.utils import main_subcluster_key

params = load_params(); main_subcluster_key(params)   # steps 07 onwards run only after the user picked the sub-cluster resolution
P = project_paths(params); tab = P["results"] / "tables"; fig = P["results"] / "figures"; pref = "patient_WNX004_"
gtf = ensure_gtf(P["gtf"])
NONEPI = ["T_NK", "B_plasma", "myeloid", "endothelial", "fibroblast", "smooth_muscle_pericyte", "mast"]
A = ad.read_h5ad(P["processed"] / "atlas_final.h5ad", backed="r"); obs = A.obs
pm = (obs["dataset"] == "LAB_WNX004").values
p = A[pm].to_memory()

# (a) base rates: share of each condition among atlas cells (other samples) of a lineage
pd.crosstab(obs.loc[~pm, "lineage"], obs.loc[~pm, "condition"], normalize="index").round(4).to_csv(tab / f"{pref}atlas_base_rates.tsv", sep="\t")

# (b) epithelial markers and histology of the nearest atlas cells
epi = p[p.obs["lineage"] == "epithelial"].copy(); sc.pp.normalize_total(epi, target_sum=1e4); sc.pp.log1p(epi)
genes = [g for g in ["KRT5", "TP63", "KRT6A", "KRT17", "SFN", "CDKN2A", "MKI67", "TOP2A", "KRT7", "KRT8", "KRT18", "CEACAM5", "MUC5AC", "MUC5B",
                     "EPCAM", "PTPRC", "LYZ", "CD68", "SPP1", "COL1A1"] if g in epi.var_names]
X = epi[:, genes].X.toarray()
pd.DataFrame({"frac_pos": (X > 0).mean(0), "mean_log": X.mean(0)}, index=genes).round(3).to_csv(tab / f"{pref}epithelial_markers.tsv", sep="\t")
idx = NearestNeighbors(n_neighbors=30).fit(np.asarray(A.obsm["X_harmony"])[~pm]).kneighbors(epi.obsm["X_harmony"], return_distance=False)
pd.concat({c: pd.Series(obs.loc[~pm, c].astype(str).values[idx.ravel()]).value_counts(normalize=True).head(8).round(4) for c in ["histology", "epi_class", "condition"]}) \
    .to_csv(tab / f"{pref}epithelial_neighbour_histology.tsv", sep="\t", header=["share"])
print("epithelial cells", epi.n_obs, flush=True)

# (c) myeloid-reference calibration and matched threshold
T = float(np.nanpercentile(obs.loc[(obs["lineage"] == "epithelial") & obs["condition"].isin(["normal_healthy", "normal_adjacent", "HPV_infected_normal"]),
                                   "cnv_burden_smooth"], 95))
rows, vals = [], []
for ds, conds in [("GSE208653", ["normal_healthy", "HPV_infected_normal"]), ("PRJCA008573", ["normal_healthy"]), ("E-MTAB-12305", ["normal_adjacent"]),
                  ("GSE168652", ["normal_adjacent"]), ("GSE208653", ["tumor"]), ("E-MTAB-12305", ["tumor"])]:
    sub = A[((obs["dataset"] == ds) & obs["condition"].isin(conds)).values].to_memory()
    for tag, ref in [("myeloid_only", ["myeloid"]), ("all_non_epithelial", NONEPI)]:
        out = cnv_burden(sub, gtf, ref)
        if out is None:
            rows.append({"dataset": ds, "conditions": "+".join(conds), "reference": tag, "note": "too few cells"}); continue
        rows.append({"dataset": ds, "conditions": "+".join(conds), "reference": tag, "epithelial_cells": len(out[0]), "share_above_atlas_T": float((out[2] > T).mean()),
                     "median_burden": float(np.median(out[2]))})
        if tag == "myeloid_only" and "tumor" not in conds: vals.append(out[2])
pd.DataFrame(rows).to_csv(tab / f"{pref}cnv_calibration.tsv", sep="\t", index=False)
v = np.concatenate(vals); T2 = float(np.percentile(v, 95)); b = p.obs["cnv_burden_smooth"].dropna().values
pd.Series({"atlas_threshold": T, "threshold_myeloid_ref_normals_95pct": T2, "normal_cells": len(v), "patient_epithelial": len(b),
           "patient_share_above_atlas_T": float((b > T).mean()), "patient_share_above_T2": float((b > T2).mean()), "patient_median": float(np.median(b))}) \
    .to_csv(tab / f"{pref}cnv_matched_threshold.tsv", sep="\t", header=False)
print("thresholds", T, T2, flush=True)

# (d) arm-level calls of the patient's epithelium, with a baseline: the same calls on PRJCA008573 normal epithelium scored with a
# myeloid-only reference (the patient's reference is almost all myeloid), columns baseline_*
S, names, chrom, nref, pos = cnv_signal(p, gtf, NONEPI, [p.obs["sample_id"].iloc[0]], per_sample=400, return_pos=True)
cen = {"chr1": 123.4, "chr2": 93.9, "chr3": 90.9, "chr4": 50.0, "chr5": 48.8, "chr6": 59.8, "chr7": 60.1, "chr8": 45.2, "chr9": 43.0, "chr10": 39.8, "chr11": 53.4,
       "chr12": 35.5, "chr13": 17.7, "chr14": 17.2, "chr15": 19.0, "chr16": 36.8, "chr17": 25.1, "chr18": 18.5, "chr19": 26.2, "chr20": 28.1, "chr21": 12.0, "chr22": 15.0}


def arm_table(S, ne, chrom, pos):
    """Per chromosome arm: mean signal and share of gain-like / loss-like values of the first ne rows (epithelial cells), mean of
    the reference rows, number of genes."""
    arm = np.array([c.replace("chr", "") + ("p" if x / 1e6 < cen[c] else "q") for c, x in zip(chrom, pos)])
    t = pd.DataFrame({"arm": arm, "epi_mean": S[:ne].mean(0), "epi_frac_gain": (S[:ne] > 0).mean(0), "epi_frac_loss": (S[:ne] < 0).mean(0),
                      "ref_mean": S[ne:].mean(0)}).groupby("arm").mean()
    t["genes"] = pd.Series(arm).value_counts()
    return t


ne = int((p.obs.loc[names, "lineage"] == "epithelial").sum())
arms = arm_table(S, ne, chrom, pos)
nb = A[((obs["dataset"] == "PRJCA008573") & (obs["condition"] == "normal_healthy")).values].to_memory()
Sb, names_b, chrom_b, nref_b, pos_b = cnv_signal(nb, gtf, ["myeloid"], sorted(nb.obs["sample_id"].unique()), per_sample=400, return_pos=True)
arms = arms.join(arm_table(Sb, len(names_b) - nref_b, chrom_b, pos_b).add_prefix("baseline_"))
arms = arms[arms["genes"] >= 30]; arms.round(4).to_csv(tab / f"{pref}cnv_arms.tsv", sep="\t")
print("arm baseline: PRJCA008573 normal epithelium,", len(names_b) - nref_b, "cells,", nref_b, "myeloid reference cells", flush=True)

# (e) SPP1: depth-matched detection (binomial thinning to 5,000 UMIs) and CP10k levels per sample
rng = np.random.default_rng(0)
m = np.flatnonzero(obs["lineage"].isin(["myeloid", "T_NK"]).values & ~pm); sub = A[m]
sv = np.asarray(sub[:, "SPP1"].X.todense()).ravel(); pv = np.asarray(p[:, "SPP1"].X.todense()).ravel()
d = pd.concat([pd.DataFrame({"s": "PATIENT", "l": p.obs["lineage"].astype(str).values, "x": pv, "tot": p.obs["total_counts"].values}),
               pd.DataFrame({"s": sub.obs["sample_id"].astype(str).values, "l": sub.obs["lineage"].astype(str).values, "x": sv, "tot": sub.obs["total_counts"].values})])
d = d[d["l"].isin(["myeloid", "T_NK"])]
d["cp10k"] = d["x"] / np.maximum(d["tot"], 1) * 1e4
deep = d[d["tot"] >= 5000].copy(); deep["pos_ds"] = rng.binomial(deep["x"].astype(int), np.minimum(1.0, 5000 / deep["tot"])) > 0
g = deep.groupby(["s", "l"]).agg(cells=("pos_ds", "size"), frac=("pos_ds", "mean")).reset_index(); g = g[g["cells"] >= 30]
g.pivot(index="s", columns="l", values="frac").sort_values("myeloid", ascending=False).round(3).to_csv(tab / f"{pref}spp1_depth_matched.tsv", sep="\t")
lv = d.groupby(["s", "l"])["cp10k"].agg(["mean", "size"]).reset_index(); lv = lv[lv["size"] >= 30].pivot(index="s", columns="l", values="mean").dropna()
lv["ratio_myeloid_over_T"] = lv["myeloid"] / lv["T_NK"]; lv["ratio_T_NK_over_myeloid"] = lv["T_NK"] / lv["myeloid"]
lv = lv.sort_values("myeloid", ascending=False)
lv.round(3).to_csv(tab / f"{pref}spp1_levels.tsv", sep="\t")
r_atlas = lv.drop("PATIENT")["ratio_T_NK_over_myeloid"]
spp1 = {"patient_myeloid_cp10k": lv.loc["PATIENT", "myeloid"], "patient_T_NK_cp10k": lv.loc["PATIENT", "T_NK"],
        "patient_ratio_T_NK_over_myeloid": lv.loc["PATIENT", "ratio_T_NK_over_myeloid"], "patient_rank_myeloid_level": list(lv.index).index("PATIENT") + 1,
        "atlas_samples": len(r_atlas), "atlas_ratio_min": r_atlas.min(), "atlas_ratio_median": r_atlas.median(), "atlas_ratio_max": r_atlas.max()}
pd.Series(spp1).to_csv(tab / f"{pref}spp1_summary.tsv", sep="\t", header=False)
print("SPP1:", {k: round(float(v), 3) for k, v in spp1.items()}, flush=True)

# (f) figures
E = S[:ne][np.argsort(-np.abs(S[:ne]).mean(1))]; ref = ne + rng.choice(S.shape[0] - ne, min(150, S.shape[0] - ne), replace=False); M = np.vstack([E, S[ref]])
f, ax = plt.subplots(figsize=(14, 5.5)); vmax = np.percentile(np.abs(M), 99)
ax.imshow(M, aspect="auto", cmap="RdBu_r", vmin=-vmax, vmax=vmax, interpolation="nearest")
bnd = np.flatnonzero(chrom[1:] != chrom[:-1]) + 1
for x in bnd: ax.axvline(x - 0.5, color="k", lw=0.5)
ax.set_xticks((np.r_[0, bnd] + np.r_[bnd, len(chrom)]) / 2); ax.set_xticklabels([c.replace("chr", "") for c in chrom[np.r_[0, bnd]]], fontsize=7)
ax.axhline(ne - 0.5, color="k", lw=1.5); ax.set_yticks([ne / 2, ne + len(ref) / 2]); ax.set_yticklabels([f"epithelial\n({ne})", f"reference\n({len(ref)} shown)"])
ax.set_xlabel("genes in genome order (chromosomes 1-22)"); ax.set_title("Inferred copy-number signal of the patient (red: gain-like, blue: loss-like)")
f.tight_layout(); f.savefig(fig / f"{pref}cnv_heatmap.png", dpi=130, bbox_inches="tight"); plt.close(f)
a = arms.loc[sorted(arms.index, key=lambda s_: (int(s_[:-1]), s_[-1]))]
f, ax = plt.subplots(figsize=(14, 3.8)); x = np.arange(len(a))
ax.bar(x, a["epi_frac_gain"], color="firebrick", label="share of epithelial cells with gain-like signal")
ax.bar(x, -a["epi_frac_loss"], color="steelblue", label="share with loss-like signal")
ax.set_xticks(x); ax.set_xticklabels(a.index, fontsize=8, rotation=90); ax.axhline(0, color="k", lw=0.6); ax.set_ylabel("share of cells"); ax.legend(frameon=False, fontsize=8, loc="lower left")
ax.set_title("Chromosome-arm copy-number calls of the patient's epithelial cells (arms with at least 30 genes)")
f.tight_layout(); f.savefig(fig / f"{pref}cnv_arms.png", dpi=130, bbox_inches="tight"); plt.close(f)

# (g) mixing: the neighbour shares of step 11 exclude the patient's own cells, so they cannot show whether the patient (BD Rhapsody) forms an
# island in X_harmony; peers = whole-cell samples with 0.5-2x the patient's cells (own-share grows with sample size), up to 1,000 cells each
sid = obs["sample_id"].astype(str).to_numpy(); psid = sid[pm][0]; size = pd.Series(sid).value_counts()
whole = set(obs.loc[(obs["input"] == "whole_cell").values, "sample_id"].astype(str))
peers = [s for s in size.index if s != psid and s in whole and 0.5 * pm.sum() <= size[s] <= 2 * pm.sum()]
rng = np.random.default_rng(params["seed"])
q = np.concatenate([np.flatnonzero(pm)] + [rng.choice(np.flatnonzero(sid == s), min(1000, size[s]), replace=False) for s in peers])
H = np.asarray(A.obsm["X_harmony"])
nn = NearestNeighbors(n_neighbors=31, n_jobs=-1).fit(H).kneighbors(H[q], return_distance=False)[:, 1:]   # column 0 is the cell itself
mix = pd.DataFrame({"sample_id": sid[q], "lineage": obs["lineage"].astype(str).to_numpy()[q], "own_share": (sid[nn] == sid[q][:, None]).mean(1)})
mt = mix.groupby(["sample_id", "lineage"])["own_share"].median().unstack()
mt.insert(0, "all_lineages", mix.groupby("sample_id")["own_share"].median()); mt.insert(0, "cells_in_sample", size.reindex(mt.index))
mt.insert(0, "is_patient", mt.index == psid)
mt.sort_values("all_lineages", ascending=False).round(3).to_csv(tab / f"{pref}mixing.tsv", sep="\t")
print("mixing: patient median own-share", round(float(mt.loc[psid, "all_lineages"]), 3), "| peers", len(peers),
      "median", round(float(mt.loc[mt.index != psid, "all_lineages"].median()), 3), flush=True)
print("done", flush=True)
