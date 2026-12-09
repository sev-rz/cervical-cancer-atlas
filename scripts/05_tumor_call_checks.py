"""Step 5 (CPU): checks of the tumour-cell calls of step 4.
 (a) arm-level cervical-cancer copy-number signature: gains 3q and 18, losses 3p, 5 and 13 (Li 2022 Commun Biol PDF p2), scored on
     up to 500 epithelial cells per sample; threshold = 95th percentile in pooled normal epithelium; AUCs per dataset use untreated
     tumour cells (condition == tumor) only; per-sample medians;
 (b) per-sample purity and reference-cell counts (descriptive)."""
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
from sklearn.metrics import roc_auc_score

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from cervatlas import load_params, project_paths
from cervatlas.malignant import cnv_signal, ensure_gtf

params = load_params(); P = project_paths(params); tab = P["results"] / "tables"
a = sc.read_h5ad(P["processed"] / "atlas_annotated.h5ad"); o = a.obs
NORMAL = ["normal_healthy", "normal_adjacent", "HPV_infected_normal"]
REF = ["T_NK", "B_plasma", "myeloid", "endothelial", "fibroblast", "smooth_muscle_pericyte", "mast"]
CEN = {"chr3": 91.0e6}                 # approximate hg38 centromere; the other signature arms are whole chromosomes
GAIN, LOSS = [("chr3", "q"), ("chr18", None)], [("chr3", "p"), ("chr5", None), ("chr13", None)]
gtf = ensure_gtf(P["gtf"])
cells = pd.DataFrame(index=o.index[o["lineage"] == "epithelial"])
cells["sig_score"] = np.nan


def arm(chrom, start, ch, arm_):
    m = chrom == ch
    if arm_ == "q": m &= start >= CEN[ch]
    if arm_ == "p": m &= start < CEN[ch]
    return m


# ---- (a) arm-level signature
for ds in sorted(o["dataset"].unique()):
    sub = a[(a.obs["dataset"] == ds).values]
    samples = list(sub.obs.loc[sub.obs["lineage"] == "epithelial", "sample_id"].unique())
    out = cnv_signal(sub, gtf, REF, samples, per_sample=500, return_pos=True)
    if out is None: continue
    S, names, chrom, nref, start = out; nepi = len(names) - nref
    g = np.zeros(nepi, dtype=np.float32)
    for ch, ar in GAIN:
        m = arm(chrom, start, ch, ar); g += S[:nepi, m].mean(1) if m.any() else 0
    for ch, ar in LOSS:
        m = arm(chrom, start, ch, ar); g -= S[:nepi, m].mean(1) if m.any() else 0
    cells.loc[names[:nepi], "sig_score"] = g
    print("signature done", ds, nepi, flush=True)
j = cells.join(o[["condition", "dataset", "sample_id", "epi_class"]])
nsig = j[j["condition"].isin(NORMAL) & j["sig_score"].notna()]
thr_sig = float(np.percentile(nsig["sig_score"], 95)); print("signature threshold", thr_sig, "from", len(nsig), "normal cells", flush=True)
j["sig_call"] = np.where(j["sig_score"].notna(), (j["sig_score"] > thr_sig).astype(float), np.nan)
val = []
for ds, g in j[j["sig_score"].notna()].groupby("dataset", observed=True):
    nor = g[g["condition"].isin(NORMAL)]
    tum = g[g["condition"] == "tumor"]
    mal, low = tum[tum["epi_class"] == "malignant_like"], tum[tum["epi_class"] == "cnv_low"]
    r = {"dataset": ds, "n_normal": len(nor), "n_tumor_malignant_like": len(mal), "n_tumor_cnv_low": len(low)}
    if len(nor) and len(mal): r["auc_malignant_vs_normal"] = roc_auc_score(np.r_[np.zeros(len(nor)), np.ones(len(mal))], np.r_[nor["sig_score"], mal["sig_score"]])
    if len(low) and len(mal): r["auc_malignant_vs_tumor_cnvlow"] = roc_auc_score(np.r_[np.zeros(len(low)), np.ones(len(mal))], np.r_[low["sig_score"], mal["sig_score"]])
    r["share_called_by_signature_among_malignant_like"] = float(mal["sig_call"].mean()) if len(mal) else np.nan
    r["share_called_by_signature_among_normal"] = float(nor["sig_call"].mean()) if len(nor) else np.nan
    val.append(r)
pd.DataFrame(val).to_csv(tab / "cna_signature_validation_by_dataset.tsv", sep="\t", index=False)
print(pd.DataFrame(val).round(3).to_string(), flush=True)
s = j[j["sig_score"].notna()].groupby("sample_id", observed=True).agg(
    dataset=("dataset", "first"), condition=("condition", "first"), cells_scored=("sig_score", "size"),
    median_signature=("sig_score", "median"), share_called_by_signature=("sig_call", "mean"))
s.to_csv(tab / "cna_signature_by_sample.tsv", sep="\t")

# ---- (b) purity and reference counts per sample
nonepi = o[o["lineage"] != "epithelial"].groupby("sample_id", observed=True).size()
pur = j.groupby("sample_id", observed=True).agg(dataset=("dataset", "first"), condition=("condition", "first"),
                                                epithelial=("epi_class", "size"),
                                                malignant_like=("epi_class", lambda x: int((x == "malignant_like").sum())))
pur["purity"] = pur["malignant_like"] / pur["epithelial"]
pur["reference_nonepithelial_cells"] = nonepi.reindex(pur.index).fillna(0).astype(int)
pur["epithelial_to_reference_ratio"] = pur["epithelial"] / pur["reference_nonepithelial_cells"].replace(0, np.nan)
pur.to_csv(tab / "sample_purity_and_reference.tsv", sep="\t")
print(pur.round(2).to_string(), flush=True)
print("done", flush=True)
