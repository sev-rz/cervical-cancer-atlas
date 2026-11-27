"""Step 23 (GPU): place the lab's own patient sample (BD Rhapsody WTA, WNX_004_CTL_2) on the atlas.
Same QC rules as the atlas, scArches mapping onto the saved scANVI reference, distance-based out-of-distribution score (step 21 method),
nearest atlas cells, lineage composition, inferCNV burden against the atlas threshold, meta-program scores, SPP1 in myeloid cells.
Diagnosis, tissue and enrichment of the sample are unknown: the outputs describe what the sample resembles, they do not assert it.
Cell-level outputs stay in data/processed/lab_patient/; results/ only gets aggregates."""
import sys
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from sklearn.neighbors import NearestNeighbors

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from cervatlas import load_params, project_paths
from cervatlas.annotate import load_markers, lognorm_copy, score_lineages
from cervatlas.io import _mtx
from cervatlas.malignant import cnv_burden, cnv_signal, ensure_gtf
from cervatlas.mapping import map_query
from cervatlas.programs import assign_program, score_programs
from cervatlas.qc import run_qc

params = load_params(); P = project_paths(params); icfg = params["integration"]
SID = "LAB_WNX_004_CTL_2"; DS = "LAB_BD_Rhapsody"
raw = P["raw"] / "lab_patient" / "WNX_004_CTL_2"; out = P["processed"] / "lab_patient"; out.mkdir(parents=True, exist_ok=True)
tab, fig = P["results"] / "tables", P["results"] / "figures"
pref = "patient_WNX004_"
REF_LIN = ["T_NK", "B_plasma", "myeloid", "endothelial", "fibroblast", "smooth_muscle_pericyte", "mast"]

# ---------- 1. load and QC with the atlas rules
mex = out / "mex"
if not (mex / "matrix.mtx.gz").exists():
    import zipfile
    zipfile.ZipFile(raw / "WNX_004_CTL_2_RSEC_MolsPerCell_MEX.zip").extractall(mex)
row = {"sample_id": SID, "dataset": DS, "patient_id": "LAB_WNX_004", "condition": "unknown", "histology": "", "stage": "", "hpv": "",
       "chemistry": "BD_Rhapsody_WTA", "input": "whole_cell", "site": "unknown", "treatment": "unknown", "naive": "unknown",
       "is_metastatic_tissue": "unknown", "patient_nodal_or_distant_status": "unknown"}
pat = _mtx(mex / "matrix.mtx.gz", mex / "barcodes.tsv.gz", mex / "features.tsv.gz", row)
print("patient raw", pat.shape, flush=True)
pat, _, qstats = run_qc(pat, params)
pd.DataFrame([qstats]).to_csv(tab / f"{pref}qc.tsv", sep="\t", index=False)
print("QC", qstats, flush=True)

# ---------- 2. atlas and gene overlap
a = sc.read_h5ad(P["processed"] / "atlas_final.h5ad")
shared = pat.var_names.intersection(a.var_names)
print("atlas genes present in patient:", len(shared), "of", a.n_vars, flush=True)
pat = pat[:, a.var_names.intersection(pat.var_names)].copy()

# ---------- 3. scArches mapping onto the saved reference
import scvi
mdir = str(P["processed"] / "models" / "scanvi")
q = pat.copy(); q.layers["counts"] = q.X.copy(); q.obs["coarse_label"] = "unknown"
scvi.model.SCANVI.prepare_query_anndata(q, mdir)          # reorders to the reference genes, pads absent genes with zeros
hv_genes = q.var_names
missing_hvg = int((~hv_genes.isin(pat.var_names)).sum())
print("reference HVGs:", len(hv_genes), "absent in patient:", missing_hvg, flush=True)
# sanity check: does the saved model reproduce the atlas latent stored in X_scANVI?
chk = a[np.random.default_rng(1).choice(a.n_obs, 3000, replace=False)][:, hv_genes].copy(); chk.layers["counts"] = chk.X.copy()
m_ref = scvi.model.SCANVI.load(mdir, adata=chk)
r = np.corrcoef(m_ref.get_latent_representation().ravel(), chk.obsm["X_scANVI"].ravel())[0, 1]
print("saved model vs stored atlas latent, correlation:", round(float(r), 4), flush=True)
lat, pred, mq = map_query(q, mdir, icfg["batch_key"])
prob = mq.predict(soft=True); prob = prob if isinstance(prob, pd.DataFrame) else pd.DataFrame(prob)
pat.obsm["X_scANVI"] = lat; pat.obs["scanvi_pred"] = np.asarray(pred); pat.obs["max_prob"] = prob.max(1).values

# ---------- 4. distance to the atlas (out-of-distribution score, step 21) and nearest atlas cells
R = a.obsm["X_scANVI"]; rs = np.random.default_rng(0).choice(len(R), min(80000, len(R)), replace=False)
K = 15
nn = NearestNeighbors(n_neighbors=K + 1).fit(R[rs])
dref = nn.kneighbors(R[rs][:20000])[0][:, 1:].mean(1); dq = nn.kneighbors(lat)[0][:, :K].mean(1)
thr = float(np.percentile(dref, 95)); pat.obs["knn_distance"] = dq; pat.obs["far_from_atlas"] = dq > thr
nn30 = NearestNeighbors(n_neighbors=30).fit(R); idx = nn30.kneighbors(lat, return_distance=False)
ao = a.obs
for col in ("sample_id", "condition", "dataset", "lineage", "epi_class"):
    pat.obs[f"nn_major_{col}"] = [pd.Series(ao[col].astype(str).values[i]).value_counts().idxmax() for i in idx]
umap_pos = a.obsm["X_umap"][idx].mean(1); pat.obsm["X_umap_atlas"] = umap_pos

# ---------- 5. patient lineages: majority scANVI prediction per patient cluster (as cluster_lineage does for the atlas), marker labels as a check
sc.pp.neighbors(pat, use_rep="X_scANVI"); sc.tl.leiden(pat, resolution=params["annotation"]["leiden_resolution"], key_added="leiden", random_state=0)
maj = pat.obs.groupby("leiden", observed=True)["scanvi_pred"].agg(lambda s: s.value_counts().idxmax())
pat.obs["lineage"] = pat.obs["leiden"].map(maj).astype(str).values
score_lineages(pat, load_markers())
pat.obs.rename(columns={"coarse_label": "coarse_label_marker"}, inplace=True)

# ---------- 6. inferCNV burden with the patient's own non-epithelial reference, atlas threshold (step 4)
gtf = ensure_gtf(P["interim"] / "gencode.v44.basic.annotation.gtf.gz")
epi_atlas = ao[ao["lineage"] == "epithelial"]
T = float(np.nanpercentile(epi_atlas.loc[epi_atlas["condition"].isin(["normal_healthy", "normal_adjacent", "HPV_infected_normal"]), "cnv_burden_smooth"], 95))
pat.obs["epi_class"] = "non_epithelial"
cnv = cnv_burden(pat, gtf, REF_LIN)
n_epi = int((pat.obs["lineage"] == "epithelial").sum())
if cnv is not None:
    pat.obs.loc[cnv[0], "cnv_burden_smooth"] = cnv[2]
    pat.obs.loc[cnv[0], "epi_class"] = np.where(cnv[2] > T, "malignant_like", "cnv_low")
print("epithelial cells:", n_epi, "threshold", round(T, 5), pat.obs["epi_class"].value_counts().to_dict(), flush=True)

# ---------- 7. programs on malignant-like cells, scored together with atlas malignant-like cells so the scores share one scale
mal_p = pat[pat.obs["epi_class"] == "malignant_like"]
prog_rows = []
if mal_p.n_obs >= 50:
    am = a[a.obs["epi_class"] == "malignant_like"]
    am = am[np.random.default_rng(0).choice(am.n_obs, min(30000, am.n_obs), replace=False)]
    j = sc.concat([am[:, pat.var_names].copy(), mal_p.copy()], join="inner", label="src", keys=["atlas", "patient"])
    j = lognorm_copy(j)
    ours = pd.read_csv(tab / "meta_programs_ours.tsv", sep="\t"); ours = {c: ours[c].dropna().tolist() for c in ours.columns}
    fan = pd.read_csv("config/reference_programs/fan2023_nmf_mp.csv", index_col=0); fan = {c: fan[c].dropna().tolist() for c in fan.columns}
    score_programs(j, ours, "ours"); score_programs(j, fan, "fan")
    for p_ in ("ours", "fan"):
        cols = [c for c in j.obs.columns if c.startswith(p_ + "_")]
        j.obs[f"{p_}_assigned"] = assign_program(j.obs[cols], params["programs"]["assign_runner_up_ratio"]).values
        prog_rows.append(pd.crosstab(j.obs["src"], j.obs[f"{p_}_assigned"], normalize="index").assign(set=p_))
    pd.concat(prog_rows).to_csv(tab / f"{pref}program_usage.tsv", sep="\t")
    sig = cnv_signal(pat, gtf, REF_LIN, [SID], per_sample=400)
    np.save(out / "cnv_signal.npy", sig[0]); pd.Series(sig[2]).to_csv(out / "cnv_chrom.tsv", sep="\t", index=False)
    pat.uns["cnv_cells"] = list(sig[1])

# ---------- 8. SPP1 in myeloid cells: patient vs every atlas sample (fraction of myeloid cells with SPP1 > 0, and mean log-expression)
def spp1_by_sample(x, key):
    m = x[x.obs["lineage"] == "myeloid"]
    if m.n_obs == 0:
        return pd.DataFrame()
    v = m[:, "SPP1"].X; v = v.toarray().ravel() if hasattr(v, "toarray") else np.asarray(v).ravel()
    lib = np.asarray(m.X.sum(1)).ravel(); lv = np.log1p(v / lib * 1e4)
    return pd.DataFrame({"sample": m.obs[key].values, "pos": v > 0, "log": lv}).groupby("sample").agg(myeloid_cells=("pos", "size"), frac_SPP1_pos=("pos", "mean"), mean_log_SPP1=("log", "mean"))
spp = pd.concat([spp1_by_sample(a, "sample_id"), spp1_by_sample(pat, "sample_id")])
spp["condition"] = spp.index.map(ao.drop_duplicates("sample_id").set_index("sample_id")["condition"].astype(str)).fillna("patient")
spp.to_csv(tab / f"{pref}spp1_myeloid_by_sample.tsv", sep="\t")

# ---------- 9. aggregate tables
summ = {"cells_after_qc": pat.n_obs, "atlas_genes_present": len(shared), "reference_hvgs_absent": missing_hvg, "model_latent_check_r": float(r),
        "ood_threshold": thr, "median_knn_distance_patient": float(np.median(dq)), "median_knn_distance_atlas": float(np.median(dref)),
        "share_far_from_atlas": float((dq > thr).mean()), "cnv_threshold": T, "epithelial_cells": n_epi,
        "malignant_like_cells": int((pat.obs["epi_class"] == "malignant_like").sum())}
pd.Series(summ).to_csv(tab / f"{pref}summary.tsv", sep="\t", header=False)
comp = pd.concat({"scanvi_cluster_lineage": pat.obs["lineage"].value_counts(), "scanvi_cell": pat.obs["scanvi_pred"].value_counts(),
                  "marker": pat.obs["coarse_label_marker"].value_counts()}, axis=1).fillna(0).astype(int)
comp.to_csv(tab / f"{pref}lineage_counts.tsv", sep="\t")
pd.crosstab(pat.obs["coarse_label_marker"], pat.obs["lineage"]).to_csv(tab / f"{pref}marker_vs_scanvi.tsv", sep="\t")
pat.obs.groupby("lineage")[["max_prob", "knn_distance"]].median().assign(share_far=pat.obs.groupby("lineage")["far_from_atlas"].mean(), share_prob_below_09=pat.obs.groupby("lineage")["max_prob"].apply(lambda x: (x < 0.9).mean())).to_csv(tab / f"{pref}uncertainty_by_lineage.tsv", sep="\t")
nbr = {}
for col in ("sample_id", "condition", "dataset"):
    v = pd.Series(ao[col].astype(str).values[idx.ravel()]).value_counts(normalize=True); nbr[col] = v
    v.to_csv(tab / f"{pref}neighbours_{col}.tsv", sep="\t")
for lin, g in pat.obs.groupby("lineage"):
    ii = idx[pat.obs_names.get_indexer(g.index)].ravel()
    pd.Series(ao["condition"].astype(str).values[ii]).value_counts(normalize=True).rename(lin).to_frame().T.to_csv(tab / f"{pref}neighbours_condition_{lin}.tsv", sep="\t")
atlas_comp = pd.crosstab(ao["sample_id"], ao["lineage"], normalize="index")
pc = pat.obs["lineage"].value_counts(normalize=True).reindex(atlas_comp.columns).fillna(0)
dist = np.abs(atlas_comp - pc.values).sum(1) / 2
atlas_comp.assign(condition=atlas_comp.index.map(ao.drop_duplicates("sample_id").set_index("sample_id")["condition"].astype(str)), distance_to_patient=dist).sort_values("distance_to_patient").to_csv(tab / f"{pref}composition_vs_atlas_samples.tsv", sep="\t")
pd.DataFrame([pc.rename(SID)]).to_csv(tab / f"{pref}composition.tsv", sep="\t")

# ---------- 10. figures
pat.write_h5ad(out / "patient_mapped.h5ad")
rng = np.random.default_rng(0); bg = rng.choice(a.n_obs, 120000, replace=False)
lins = sorted(set(ao["lineage"].astype(str)) | set(pat.obs["lineage"]))
cmap = dict(zip(lins, plt.get_cmap("tab10").colors))
f, axs = plt.subplots(1, 3, figsize=(21, 6.5))
ax = axs[0]
for lin in lins:
    m = ao["lineage"].astype(str).values[bg] == lin
    ax.scatter(*a.obsm["X_umap"][bg][m].T, s=0.3, color=cmap[lin], alpha=0.25, rasterized=True)
    ax.scatter([], [], s=30, color=cmap[lin], label=lin)
ax.set_title("Atlas (120,000 cells), by lineage"); ax.legend(markerscale=1, fontsize=8, loc="best", frameon=False)
ax = axs[1]
ax.scatter(*a.obsm["X_umap"][bg].T, s=0.3, color="lightgrey", alpha=0.3, rasterized=True)
for lin in lins:
    m = pat.obs["lineage"].values == lin
    if m.any():
        ax.scatter(*umap_pos[m].T, s=2, color=cmap[lin], label=f"{lin} ({m.sum()})", rasterized=True)
ax.set_title(f"Patient cells ({pat.n_obs}) placed at their 30 nearest atlas cells"); ax.legend(markerscale=4, fontsize=8, frameon=False)
ax = axs[2]
ax.scatter(*a.obsm["X_umap"][bg].T, s=0.3, color="lightgrey", alpha=0.3, rasterized=True)
s_ = ax.scatter(*umap_pos.T, s=2, c=dq, cmap="viridis", vmax=np.percentile(dq, 99), rasterized=True)
plt.colorbar(s_, ax=ax, label=f"mean distance to 15 nearest atlas cells (95th pct of atlas = {thr:.2f})"); ax.set_title("Distance to the atlas")
for x in axs:
    x.set_xlabel("UMAP 1"); x.set_ylabel("UMAP 2"); x.set_xticks([]); x.set_yticks([])
f.tight_layout(); f.savefig(fig / f"{pref}umap.png", dpi=130, bbox_inches="tight"); plt.close(f)

order = ["normal_healthy", "normal_adjacent", "HPV_infected_normal", "CIN", "HSIL", "tumor", "tumor_treated", "LN_metastasis"]
c2 = pd.read_csv(tab / f"{pref}composition_vs_atlas_samples.tsv", sep="\t", index_col=0)
c2["o"] = c2["condition"].map({c: i for i, c in enumerate(order)}); c2 = c2.sort_values(["o", "distance_to_patient"])
M = pd.concat([pd.DataFrame([pc.rename("PATIENT")]), c2[atlas_comp.columns]])
f, ax = plt.subplots(figsize=(16, 5.5)); bottom = np.zeros(len(M))
for lin in atlas_comp.columns:
    ax.bar(range(len(M)), M[lin].values, bottom=bottom, color=cmap[lin], label=lin, width=0.85); bottom += M[lin].values
ax.set_xticks(range(len(M))); ax.set_xticklabels(M.index, rotation=90, fontsize=7); ax.set_ylabel("fraction of cells"); ax.set_xlim(-0.6, len(M) - 0.4)
for k, c in enumerate(["patient"] + c2["condition"].tolist()):
    ax.add_patch(plt.Rectangle((k - 0.45, -0.06), 0.9, 0.03, color=plt.get_cmap("Set2")((order.index(c) + 1) if c in order else 0), clip_on=False))
ax.legend(bbox_to_anchor=(1.01, 1), loc="upper left", fontsize=8, frameon=False); ax.set_title(f"Lineage composition: patient (left) and the {len(c2)} atlas samples, grouped by condition")
f.tight_layout(); f.savefig(fig / f"{pref}composition.png", dpi=130, bbox_inches="tight"); plt.close(f)

f, axs = plt.subplots(1, 2, figsize=(15, 4.8))
nc = nbr["condition"].reindex(order).fillna(0)
axs[0].bar(range(len(nc)), nc.values, color="steelblue"); axs[0].set_xticks(range(len(nc))); axs[0].set_xticklabels(nc.index, rotation=35, ha="right")
axs[0].set_ylabel("share of the 30 nearest atlas cells"); axs[0].set_title("Condition of the nearest atlas cells (all patient cells)")
ns = nbr["sample_id"].head(12)
axs[1].barh(range(len(ns))[::-1], ns.values, color="grey"); axs[1].set_yticks(range(len(ns))[::-1]); axs[1].set_yticklabels(ns.index, fontsize=8)
axs[1].set_xlabel("share of the 30 nearest atlas cells"); axs[1].set_title("Top 12 atlas samples among the nearest cells")
f.tight_layout(); f.savefig(fig / f"{pref}neighbours.png", dpi=130, bbox_inches="tight"); plt.close(f)

f, axs = plt.subplots(1, 3, figsize=(20, 4.8))
for ax_, (c, lab) in zip(axs, [("n_genes_by_counts", "genes per cell"), ("total_counts", "UMIs per cell"), ("pct_counts_mt", "mitochondrial %")]):
    med = ao.groupby("sample_id", observed=True)[c].median()
    ax_.hist(med.values, bins=20, color="lightgrey", label="atlas samples (median per sample)")
    ax_.axvline(pat.obs[c].median(), color="red", lw=2, label="patient median"); ax_.set_xlabel(lab); ax_.set_ylabel("atlas samples"); ax_.legend(fontsize=8, frameon=False)
f.tight_layout(); f.savefig(fig / f"{pref}qc.png", dpi=130, bbox_inches="tight"); plt.close(f)

if cnv is not None:
    f, ax = plt.subplots(figsize=(11, 4.5))
    groups = [("atlas normal epithelium", epi_atlas.loc[epi_atlas["condition"].isin(["normal_healthy", "normal_adjacent", "HPV_infected_normal"]), "cnv_burden_smooth"]),
              ("atlas HSIL/CIN", epi_atlas.loc[epi_atlas["condition"].isin(["HSIL", "CIN"]), "cnv_burden_smooth"]),
              ("atlas tumor", epi_atlas.loc[epi_atlas["condition"] == "tumor", "cnv_burden_smooth"]),
              ("atlas lymph node", epi_atlas.loc[epi_atlas["condition"] == "LN_metastasis", "cnv_burden_smooth"]),
              ("PATIENT", pat.obs["cnv_burden_smooth"].dropna())]
    ax.boxplot([g.dropna().values for _, g in groups], showfliers=False); ax.set_xticks(range(1, 6)); ax.set_xticklabels([n for n, _ in groups])
    ax.axhline(T, color="red", ls="--", label="threshold (95th pct of atlas normal epithelium)"); ax.set_ylabel("smoothed CNV burden (epithelial cells)"); ax.legend(frameon=False)
    f.tight_layout(); f.savefig(fig / f"{pref}cnv_burden.png", dpi=130, bbox_inches="tight"); plt.close(f)

sp = spp.sort_values("frac_SPP1_pos")
f, ax = plt.subplots(figsize=(15, 4.5))
ax.bar(range(len(sp)), sp["frac_SPP1_pos"], color=["red" if s == SID else "grey" for s in sp.index])
ax.set_xticks(range(len(sp))); ax.set_xticklabels(sp.index, rotation=90, fontsize=7); ax.set_ylabel("share of myeloid cells with SPP1 > 0")
ax.set_title("SPP1 detection in myeloid cells, per sample (patient in red; detection also depends on platform and depth)")
f.tight_layout(); f.savefig(fig / f"{pref}spp1.png", dpi=130, bbox_inches="tight"); plt.close(f)
print(pd.Series(summ).to_string(), flush=True); print(comp.to_string(), flush=True); print(nbr["condition"].round(3).to_string(), flush=True)
print("done", flush=True)
