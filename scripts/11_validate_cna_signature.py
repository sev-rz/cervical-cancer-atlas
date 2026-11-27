"""Step 11 (CPU): independent check of the tumor-cell calls with the cervical-cancer copy-number signature named in the source papers
(Li and Hua 2022: gains on 3q and 18, losses on 3p, 5 and 13; Wang 2025: changes on 1q, 3q, 18q).
For each dataset that has normal epithelium, the arm-level signature score of malignant-like cells is compared with normal-condition
epithelial cells (AUC), and with CNV-low cells of tumor samples."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
from sklearn.metrics import roc_auc_score

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from cervatlas import load_params, project_paths
from cervatlas.malignant import cnv_signal, ensure_gtf, gene_positions

params = load_params()
P = project_paths(params)
tab = P["results"] / "tables"
a = sc.read_h5ad(P["processed"] / "atlas_final.h5ad")
obs = a.obs
gtf = ensure_gtf(P["interim"] / "gencode.v44.basic.annotation.gtf.gz")
pos = gene_positions(gtf)
ref_lin = ["T_NK", "B_plasma", "myeloid", "endothelial", "fibroblast", "smooth_muscle_pericyte", "mast"]
CEN = {"chr1": 123.4e6, "chr3": 91.0e6}                 # approximate hg38 centromere positions
GAIN = [("chr1", "q"), ("chr3", "q"), ("chr18", None)]
LOSS = [("chr3", "p"), ("chr5", None), ("chr13", None)]
NORMAL = ["normal_healthy", "normal_adjacent", "HPV_infected_normal"]


def arm_mask(chrom, start, ch, arm):
    m = chrom == ch
    if arm == "q":
        m &= start >= CEN[ch]
    if arm == "p":
        m &= start < CEN[ch]
    return m


rows = []
for ds in sorted(obs["dataset"].unique()):
    sub = a[a.obs["dataset"] == ds]
    ep = sub.obs[sub.obs["lineage"] == "epithelial"]
    norm = ep[ep["condition"].isin(NORMAL)]
    if len(norm) < 200:
        print("skip (no normal epithelium):", ds, flush=True)
        continue
    samples = list(ep["sample_id"].unique())
    out = cnv_signal(sub, gtf, ref_lin, samples, per_sample=500, return_pos=True)
    if out is None:
        continue
    S, names, chrom, nref, start = out
    nepi = len(names) - nref
    g = np.zeros(nepi, dtype=np.float32)
    for ch, arm in GAIN:
        m = arm_mask(chrom, start, ch, arm)
        g += S[:nepi, m].mean(1) if m.any() else 0
    for ch, arm in LOSS:
        m = arm_mask(chrom, start, ch, arm)
        g -= S[:nepi, m].mean(1) if m.any() else 0
    o = sub.obs.loc[names[:nepi]]
    df = pd.DataFrame({"score": g, "cls": o["epi_class"].values, "cond": o["condition"].values, "sample": o["sample_id"].values})
    nor = df[df["cond"].isin(NORMAL)]
    mal = df[df["cls"] == "malignant_like"]
    low = df[(df["cls"] == "cnv_low") & ~df["cond"].isin(NORMAL)]
    r = {"dataset": ds, "n_normal": len(nor), "n_malignant_like": len(mal), "n_tumor_cnv_low": len(low)}
    if len(nor) and len(mal):
        r["auc_malignant_vs_normal"] = roc_auc_score(np.r_[np.zeros(len(nor)), np.ones(len(mal))], np.r_[nor["score"], mal["score"]])
    if len(low) and len(mal):
        r["auc_malignant_vs_tumor_cnvlow"] = roc_auc_score(np.r_[np.zeros(len(low)), np.ones(len(mal))], np.r_[low["score"], mal["score"]])
    rows.append(r); print(r, flush=True)
    df.groupby("sample")["score"].agg(["count", "median"]).assign(dataset=ds).to_csv(tab / f"cna_signature_by_sample_{ds}.tsv", sep="\t")
pd.DataFrame(rows).to_csv(tab / "cna_signature_validation_by_dataset.tsv", sep="\t", index=False)
print("done", flush=True)
