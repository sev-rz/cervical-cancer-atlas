"""Step 10 (CPU): robustness of the patient-level statistics.
A. leave-one-patient-out repeats of the paired pseudobulk test (pyDESeq2) and of scCODA;
B. a linear mixed model with a random intercept per patient on single cells (Zimmerman et al. 2021), compared with pseudobulk;
C. node (L1) versus primary (T4) with pseudo-replicates instead of cell-level tests (Squair 2021): the malignant-like cells of
   each sample are split at random into three pseudo-replicates, pseudobulked and tested, repeated for 20 random splits."""
import sys
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.stats as st
from joblib import Parallel, delayed

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from cervatlas import load_params, project_paths
from cervatlas.stats import paired_deseq, pseudobulk, sccoda_test

warnings.filterwarnings("ignore")
params = load_params()
P = project_paths(params)
tab, fig_dir = P["results"] / "tables", P["results"] / "figures"
a = sc.read_h5ad(P["processed"] / "atlas_final.h5ad")
PAIR = ["FUD_P1", "FUD_P2", "FUD_P3", "G168652_P1"]
pair = a[a.obs["condition"].isin(["tumor", "normal_adjacent"]) & a.obs["patient_id"].isin(PAIR)].copy()
epi = pair[(pair.obs["lineage"] == "epithelial").values]
cnt, ncell = pseudobulk(epi, "sample_id", min_cells=100)
meta = pair.obs.groupby("sample_id", observed=True)[["patient_id", "condition"]].first().loc[cnt.index].astype(str)
print("pseudobulk samples:", meta.to_dict("index"), flush=True)
full = paired_deseq(cnt, meta, ["condition", "tumor", "normal_adjacent"])
patients = sorted(meta["patient_id"].unique())

# ---------- A1. leave-one-patient-out, pseudobulk
lopo = {}
for p in patients:
    keep = meta.index[meta["patient_id"] != p]
    try:
        lopo[p] = paired_deseq(cnt.loc[keep], meta.loc[keep], ["condition", "tumor", "normal_adjacent"])
    except Exception as e:
        print("LOPO failed for", p, type(e).__name__, str(e)[:120], flush=True)
sig = full.index[full["padj"] < 0.05]
rows = []
for p, r in lopo.items():
    common = full.index.intersection(r.index)
    rho = st.spearmanr(full.loc[common, "log2FoldChange"], r.loc[common, "log2FoldChange"])[0]
    same = (np.sign(full.loc[sig.intersection(r.index), "log2FoldChange"]) == np.sign(r.loc[sig.intersection(r.index), "log2FoldChange"])).mean()
    still = (r.reindex(sig)["padj"] < 0.05).mean()
    rows.append({"left_out_patient": p, "samples_left": int(len(cnt) - (meta["patient_id"] == p).sum()), "spearman_lfc_vs_full": rho,
                 "full_significant_genes": int(len(sig)), "still_significant_pct": 100 * still, "same_direction_pct": 100 * same})
summ = pd.DataFrame(rows)
summ.to_csv(tab / "pseudobulk_lopo_summary.tsv", sep="\t", index=False)
allsig = pd.concat([r.reindex(sig)["padj"].lt(0.05).rename(p) for p, r in lopo.items()], axis=1)
robust = allsig.all(axis=1)
print(summ.round(3).to_string(), "\nsignificant in full AND in all leave-one-out runs:", int(robust.sum()), "of", len(sig), flush=True)
out = full[["log2FoldChange", "padj"]].copy()
for p, r in lopo.items():
    out[f"lfc_without_{p}"] = r["log2FoldChange"]; out[f"padj_without_{p}"] = r["padj"]
out["robust_all_lopo"] = robust.reindex(out.index).fillna(False)
out.sort_values("padj").to_csv(tab / "pseudobulk_lopo_genes.tsv.gz", sep="\t")

# ---------- A2. leave-one-patient-out, scCODA
rows = []
for p in [None] + patients:
    sub = pair if p is None else pair[pair.obs["patient_id"] != p]
    try:
        eff = sccoda_test(sub, "lineage", "sample_id", "condition")
        ip = eff["Inclusion probability"] if "Inclusion probability" in eff.columns else eff.iloc[:, 3]
        rows.append(ip.rename("all patients" if p is None else f"without {p}"))
    except Exception as e:
        print("scCODA failed", p, type(e).__name__, str(e)[:120], flush=True)
if rows:
    sc_tab = pd.concat(rows, axis=1); sc_tab.to_csv(tab / "sccoda_lopo_inclusion_probability.tsv", sep="\t"); print(sc_tab.round(2).to_string(), flush=True)

# ---------- B. mixed model with a random intercept per patient (cells; 500 cells per sample at most)
rng = np.random.default_rng(0)
idx = np.concatenate([rng.choice(g, min(500, len(g)), replace=False) for g in
                      (np.flatnonzero((epi.obs["sample_id"] == s).values) for s in epi.obs["sample_id"].unique())])
cells = epi[idx].copy()
sc.pp.normalize_total(cells, target_sum=1e4); sc.pp.log1p(cells)
genes = full.sort_values("baseMean", ascending=False).index[:2000]
genes = [g for g in genes if g in cells.var_names]
Xd = np.asarray(cells[:, genes].X.todense()) if hasattr(cells.X, "todense") else np.asarray(cells[:, genes].X)
dfm = pd.DataFrame({"tumor": (cells.obs["condition"] == "tumor").astype(float).values, "patient": cells.obs["patient_id"].astype(str).values})
import statsmodels.formula.api as smf


def fit(j):
    d = dfm.assign(y=Xd[:, j])
    try:
        r = smf.mixedlm("y ~ tumor", d, groups=d["patient"]).fit(reml=True, method="lbfgs")
        return genes[j], float(r.params["tumor"]), float(r.pvalues["tumor"])
    except Exception:
        return genes[j], np.nan, np.nan


res = pd.DataFrame(Parallel(n_jobs=15)(delayed(fit)(j) for j in range(len(genes))), columns=["gene", "coef", "p"]).set_index("gene")
from statsmodels.stats.multitest import multipletests
ok = res["p"].notna()
res.loc[ok, "padj"] = multipletests(res.loc[ok, "p"], method="fdr_bh")[1]
res["pseudobulk_lfc"] = full["log2FoldChange"].reindex(res.index); res["pseudobulk_padj"] = full["padj"].reindex(res.index)
res.to_csv(tab / "mixed_model_epithelium_tumor_vs_adjacent.tsv", sep="\t")
both = res.dropna(subset=["coef", "pseudobulk_lfc"])
rho = st.spearmanr(both["coef"], both["pseudobulk_lfc"])[0]
ms, ps = set(res.index[res["padj"] < 0.05]), set(res.index[res["pseudobulk_padj"] < 0.05])
mm = pd.DataFrame([{"genes_tested": int(ok.sum()), "mixed_model_significant": len(ms), "pseudobulk_significant_among_tested": len(ps),
                    "both": len(ms & ps), "spearman_coef_vs_pseudobulk_lfc": rho}])
mm.to_csv(tab / "mixed_model_vs_pseudobulk_summary.tsv", sep="\t", index=False); print(mm.round(3).to_string(), flush=True)

# ---------- C. node (L1) vs primary (T4) with pseudo-replicates
mal = a[(a.obs["epi_class"] == "malignant_like").values & a.obs["sample_id"].isin(["FUD_L1", "FUD_T4"]).values]
X = mal.X
runs = []
for seed in range(20):
    r_ = np.random.default_rng(seed); rowsX, names = [], []
    for s_ in ["FUD_L1", "FUD_T4"]:
        ii = np.flatnonzero((mal.obs["sample_id"] == s_).values); r_.shuffle(ii)
        for k, part in enumerate(np.array_split(ii, 3)):
            rowsX.append(np.asarray(X[part].sum(0)).ravel()); names.append(f"{s_}_pr{k}")
    cn = pd.DataFrame(np.vstack(rowsX), index=names, columns=mal.var_names).round().astype(int)
    mt = pd.DataFrame({"condition": [n.split("_pr")[0] for n in names]}, index=names)
    try:
        r = paired_deseq(cn, mt, ["condition", "FUD_L1", "FUD_T4"], design="~ condition")
        runs.append(r[["log2FoldChange", "padj"]].assign(seed=seed))
    except Exception as e:
        print("pseudo-replicate run failed", seed, type(e).__name__, str(e)[:100], flush=True)
if runs:
    L = pd.concat(runs).reset_index().rename(columns={"index": "gene"})
    agg = L.groupby("gene").agg(median_lfc=("log2FoldChange", "median"), seeds=("seed", "nunique"),
                                frac_significant=("padj", lambda x: float((x < 0.05).mean())),
                                sign_consistent=("log2FoldChange", lambda x: float((np.sign(x) == np.sign(x.median())).mean())))
    agg = agg.sort_values("frac_significant", ascending=False); agg.to_csv(tab / "L1_vs_T4_pseudoreplicate_DE.tsv", sep="\t")
    stable = agg[(agg["frac_significant"] >= 0.9) & (agg["sign_consistent"] >= 0.9)]
    old = pd.read_csv(tab / "L1_vs_T4_DE_exploratory.tsv", sep="\t")
    top_old = set(old["names"].head(200))
    print("pseudo-replicate DE:", len(agg), "genes tested; significant in >=90% of splits with consistent sign:", len(stable),
          "| overlap with top-200 cell-level Wilcoxon genes:", len(top_old & set(stable.index)), flush=True)
    print(stable.head(15).round(2).to_string(), flush=True)
    fig, ax = plt.subplots(figsize=(6, 4.6))
    ax.scatter(agg["median_lfc"], agg["frac_significant"], s=4, c=np.where(agg.index.isin(stable.index), "#c0392b", "#bbbbbb"), rasterized=True)
    ax.set_xlabel("median log2 fold change, node vs primary (20 random splits)"); ax.set_ylabel("fraction of splits with FDR < 0.05")
    ax.set_title("Node vs primary, pseudo-replicates (one patient; descriptive)", fontsize=9)
    plt.tight_layout(); plt.savefig(fig_dir / "L1_vs_T4_pseudoreplicate_DE.png", dpi=130, bbox_inches="tight"); plt.close()
print("done", flush=True)
