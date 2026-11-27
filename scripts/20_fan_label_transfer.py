"""Step 20 (CPU): independent check of our lineages with Fan et al. 2023's labels (public processed matrix, 9 level-1 types).
A logistic-regression classifier is trained on Fan cells (log-normalised, shared genes) and applied to a stratified sample of our atlas (CP10k log1p).
Compared: Fan-transfer vs our lineage, per dataset; for SCP1950 also vs the authors' labels, to see whom Fan agrees with where ours and the authors' disagree."""
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
import anndata as ad
from sklearn.linear_model import LogisticRegression

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from cervatlas import load_params, project_paths
from cervatlas.annotate import map_author_label

params = load_params(); P = project_paths(params); tab = P["results"] / "tables"; rng = np.random.default_rng(0)
fan = ad.read_h5ad(P["raw"] / "FAN2023_sciencedb" / "all_scRNAseq.h5ad.new")
M = {"Squamous": "epithelial", "Glandular": "epithelial", "T": "T_NK", "NK": "T_NK", "B": "B_plasma", "Myeloid": "myeloid", "Fibroblast": "fibroblast", "Myocyte": "smooth_muscle_pericyte", "Endothelial": "endothelial"}
fan.obs["lin"] = fan.obs["cell_type_l1"].astype(str).map(M)
fan = fan[fan.obs["lin"].notna().values]
a = ad.read_h5ad(P["processed"] / "atlas_final.h5ad", backed="r"); o = a.obs
shared = [g for g in fan.var_names if g in set(a.var_names)]
hv = fan.var.loc[shared, "highly_variable"].values if "highly_variable" in fan.var else np.ones(len(shared), bool)
genes = [g for g, h in zip(shared, hv) if h][:3000] if hv.sum() >= 500 else shared[:3000]
print("shared genes", len(shared), "used", len(genes), flush=True)
tr = np.concatenate([rng.choice(np.flatnonzero((fan.obs["lin"] == k).values), min(4000, int((fan.obs["lin"] == k).sum())), replace=False) for k in fan.obs["lin"].unique()])
Xf = fan[tr][:, genes].X; Xf = Xf.toarray() if hasattr(Xf, "toarray") else np.asarray(Xf); yf = fan.obs["lin"].values[tr]
mu, sd = Xf.mean(0), Xf.std(0) + 1e-3
clf = LogisticRegression(max_iter=300, C=0.05, n_jobs=4).fit((Xf - mu) / sd, yf)
print("trained on", len(tr), "Fan cells; training accuracy", round(float(clf.score((Xf - mu) / sd, yf)), 3), flush=True)
samp = np.sort(np.concatenate([rng.choice(np.flatnonzero((o["dataset"] == d).values), min(15000, int((o["dataset"] == d).sum())), replace=False) for d in o["dataset"].unique()]))
b = a[samp][:, genes].to_memory(); Xb = b.X.toarray() if hasattr(b.X, "toarray") else np.asarray(b.X)
tot = o["total_counts"].values[samp][:, None]; Xb = np.log1p(Xb / tot * 1e4)
pr = clf.predict_proba((Xb - mu) / sd); pred = clf.classes_[pr.argmax(1)]; conf = pr.max(1)
d = o.iloc[samp][["dataset", "sample_id", "lineage", "condition"]].copy(); d["fan_pred"] = pred; d["fan_conf"] = conf
d["ours_eq"] = d["lineage"].replace({"mast": "myeloid"}); d["agree"] = d["fan_pred"] == d["ours_eq"]
out = d.groupby("dataset").agg(cells=("agree", "size"), agreement=("agree", "mean")).round(3); out.loc["ALL"] = [len(d), round(float(d["agree"].mean()), 3)]
per = d.groupby("ours_eq").agg(cells=("agree", "size"), agreement=("agree", "mean")).round(3)
out.to_csv(tab / "fan_label_transfer_agreement_by_dataset.tsv", sep="\t"); per.to_csv(tab / "fan_label_transfer_agreement_by_lineage.tsv", sep="\t")
pd.crosstab(d["ours_eq"], d["fan_pred"]).to_csv(tab / "fan_label_transfer_confusion.tsv", sep="\t"); print(out.to_string(), "\n", per.to_string(), flush=True)
s = d[d["dataset"] == "SCP1950"].copy(); s["author"] = o.iloc[samp]["author_cell_type"].values[(d["dataset"] == "SCP1950").values]
s["author_lin"] = s["author"].map(map_author_label); s = s[s["author_lin"].notna() & (s["author_lin"] != "other")]
s["author_eq"] = s["author_lin"].replace({"mast": "myeloid"}); dis = s[s["author_eq"] != s["ours_eq"]]
res = {"scp1950_cells": len(s), "ours_eq_authors": float((s["ours_eq"] == s["author_eq"]).mean()), "fan_eq_ours": float((s["fan_pred"] == s["ours_eq"]).mean()), "fan_eq_authors": float((s["fan_pred"] == s["author_eq"]).mean()),
       "disagreeing_cells": len(dis), "among_disagreeing_fan_with_ours": float((dis["fan_pred"] == dis["ours_eq"]).mean()), "among_disagreeing_fan_with_authors": float((dis["fan_pred"] == dis["author_eq"]).mean())}
pd.Series(res).to_csv(tab / "fan_label_transfer_scp1950_adjudication.tsv", sep="\t", header=False); print(res, flush=True)
x = dis.groupby("author").apply(lambda g: pd.Series({"cells": len(g), "fan_with_ours": (g["fan_pred"] == g["ours_eq"]).mean(), "fan_with_authors": (g["fan_pred"] == g["author_eq"]).mean()})).sort_values("cells", ascending=False).round(2)
x.to_csv(tab / "fan_label_transfer_scp1950_disagreement_by_author_label.tsv", sep="\t"); print(x.head(12).to_string(), flush=True); print("done", flush=True)
