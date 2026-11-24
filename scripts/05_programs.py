"""Step 5 (CPU): per-tumour NMF programs on malignant-like epithelial cells, robust selection, meta-programs,
scoring with our programs and Fan 2023's published meta-programs, program usage by sample/condition."""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from joblib import Parallel, delayed

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from cervatlas import load_params, project_paths
from cervatlas.utils import safe_write_h5ad
from cervatlas.annotate import lognorm_copy
from cervatlas.programs import assign_program, meta_programs, robust_programs, sample_programs, score_programs

params = load_params()
P = project_paths(params)
pc = params["programs"]
fig_dir, tab_dir = P["results"] / "figures", P["results"] / "tables"
a = sc.read_h5ad(P["processed"] / "atlas_annotated.h5ad")
mal = a[(a.obs["epi_class"] == "malignant_like") & a.obs["condition"].isin(["tumor", "LN_metastasis"])].copy()
counts = mal.obs["sample_id"].value_counts()
keep = counts[counts >= pc["min_malignant_cells"]].index.tolist()
print(len(keep), "tumours with >=", pc["min_malignant_cells"], "malignant-like cells (of", len(counts), ")", flush=True)
counts.to_csv(tab_dir / "malignant_cells_per_sample.tsv", sep="\t")
mal = lognorm_copy(mal)


def one(s):
    b = mal[mal.obs["sample_id"] == s].copy()
    sc.pp.highly_variable_genes(b, n_top_genes=2000, flavor="seurat")
    b = b[:, b.var["highly_variable"]]
    X = b.X.toarray() if hasattr(b.X, "toarray") else np.asarray(b.X)
    return s, sample_programs(X.astype(np.float64), b.var_names.values, pc["k_range"], pc["top_genes"], params["seed"])


res = Parallel(n_jobs=12, verbose=3)(delayed(one)(s) for s in keep)
progs = dict(res)
chosen = robust_programs(progs, pc, pc["top_genes"])
print(sum(len(v) for v in progs.values()), "programs ->", len(chosen), "robust", flush=True)
mps, members, D, lab = meta_programs(chosen, top=pc["top_genes"])
print(len(mps), "meta-programs:", {k: len(v) for k, v in members.items()}, flush=True)
pd.DataFrame({k: pd.Series(v) for k, v in mps.items()}).to_csv(tab_dir / "meta_programs_ours.tsv", sep="\t", index=False)
pd.DataFrame([(k, s, kk) for k, v in members.items() for s, kk in v], columns=["meta_program", "sample_id", "K"]).to_csv(tab_dir / "meta_program_members.tsv", sep="\t", index=False)

fan = pd.read_csv("config/reference_programs/fan2023_nmf_mp.csv", index_col=0)
fan_mp = {c: fan[c].dropna().tolist() for c in fan.columns}
score_programs(mal, mps, "ours")
score_programs(mal, fan_mp, "fan")
for pref in ("ours", "fan"):
    cols = [c for c in mal.obs.columns if c.startswith(pref + "_")]
    mal.obs[f"{pref}_assigned"] = assign_program(mal.obs[cols], pc["assign_runner_up_ratio"]).str.replace(pref + "_", "")
mal.obs.to_csv(P["processed"] / "malignant_program_scores.tsv.gz", sep="\t")

# figures: Jaccard heatmap, usage by condition and sample
order = np.argsort(lab)
fig, ax = plt.subplots(figsize=(6, 5.4))
im = ax.imshow(1 - D[np.ix_(order, order)], cmap="viridis", vmin=0, vmax=0.6)
ax.set_title("Robust NMF programs: gene overlap (Jaccard)", fontsize=10); ax.set_xlabel("programs (grouped by similarity)"); ax.set_ylabel("programs (grouped by similarity)"); ax.set_xticks([]); ax.set_yticks([]); fig.colorbar(im, ax=ax, label="Jaccard similarity", fraction=0.046, pad=0.04)
fig.savefig(fig_dir / "program_jaccard_heatmap.png", dpi=130, bbox_inches="tight"); plt.close(fig)
for pref, title in (("fan", "Fan 2023 meta-programs"), ("ours", "Our meta-programs")):
    t = pd.crosstab(mal.obs["sample_id"], mal.obs[f"{pref}_assigned"], normalize="index")
    t.to_csv(tab_dir / f"program_usage_by_sample_{pref}.tsv", sep="\t")
    t = t.loc[sorted(t.index, key=lambda s: (mal.obs.loc[mal.obs["sample_id"] == s, "dataset"].iloc[0], s))]
    ax = t.plot(kind="bar", stacked=True, figsize=(13, 4.5), colormap="tab20", width=0.9)
    ax.set_ylabel("fraction of malignant-like cells"); ax.set_title(title); ax.legend(bbox_to_anchor=(1.01, 1), frameon=False, fontsize=7)
    plt.tight_layout(); plt.savefig(fig_dir / f"program_usage_{pref}.png", dpi=130, bbox_inches="tight"); plt.close()
a.obs["fan_program"] = mal.obs["fan_assigned"].reindex(a.obs_names).fillna("not_malignant").values
a.obs["our_program"] = mal.obs["ours_assigned"].reindex(a.obs_names).fillna("not_malignant").values
for c in [c for c in mal.obs.columns if c.startswith(("ours_", "fan_")) and "assigned" not in c]:
    a.obs[c] = mal.obs[c].reindex(a.obs_names).values
safe_write_h5ad(a, P["processed"] / "atlas_final.h5ad")
print("done", flush=True)
