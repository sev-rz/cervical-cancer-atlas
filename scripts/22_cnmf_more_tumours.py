"""Step 22 (CPU): cNMF (Kotliar 2019) on every tumour with at least 1,000 malignant-like cells (cleaned of immune/stromal cells when step 19 has run),
K = 5, 6, 7, 20 iterations; programs matched to the v2 meta-programs, the earlier ones and Fan's by Jaccard overlap of the top 50 genes.
Existing factorisations (step 14) are reused."""
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from cervatlas import load_params, project_paths
from cnmf import cNMF

params = load_params(); P = project_paths(params); tab = P["results"] / "tables"
cl = pd.read_parquet(P["interim"] / "tumor_calls_clean_v2.parquet") if (P["interim"] / "tumor_calls_clean_v2.parquet").exists() else None
a = sc.read_h5ad(P["processed"] / "atlas_annotated.h5ad", backed="r"); o = a.obs
mal = (o["epi_class"] == "malignant_like") & o["condition"].isin(["tumor", "LN_metastasis"])
if cl is not None: mal &= cl["malignant_clean"].reindex(o.index).fillna(False).astype(bool)
cnt = o.loc[mal, "sample_id"].value_counts(); todo = cnt[cnt >= 1000].index.tolist(); print("tumours:", len(todo), dict(cnt[todo]), flush=True)
refs = {}
for f, pre in (("meta_programs_v3.tsv", "v3"), ("meta_programs_v2.tsv", "v2"), ("meta_programs_ours.tsv", "ours")):
    if (tab / f).exists():
        d = pd.read_csv(tab / f, sep="\t"); refs.update({f"{pre}_{c}": set(d[c].dropna()) for c in d.columns})
fan = pd.read_csv("config/reference_programs/fan2023_nmf_mp.csv", index_col=0); refs.update({f"fan_{c}": set(fan[c].dropna()) for c in fan.columns})
out = P["interim"] / "cnmf"; out.mkdir(parents=True, exist_ok=True); rows = []
for s in todo:
    try:
        fn = out / f"{s}.h5ad"
        if not fn.exists():
            b = a[(mal & (o["sample_id"] == s)).values].to_memory(); b.X = b.X.astype(np.float32); b.write_h5ad(fn)
        c = cNMF(output_dir=str(out), name=s)
        if not (out / s / "cnmf_tmp" / f"{s}.spectra.k_7.merged.df.npz").exists():
            c.prepare(counts_fn=str(fn), components=[5, 6, 7], n_iter=20, densify=False, num_highvar_genes=2000, seed=14); c.factorize(worker_i=0, total_workers=1); c.combine()
        for k in (5, 6, 7):
            if not (out / s / f"{s}.gene_spectra_score.k_{k}.dt_2_0.txt").exists():
                try: c.consensus(k=k, density_threshold=2.0, show_clustering=False)
                except TypeError: c.consensus(k=k, density_threshold=2.0)
            usage, scores, tpm, top = c.load_results(K=k, density_threshold=2.0)
            for prog in scores.columns:
                top50 = list(scores[prog].sort_values(ascending=False).index[:50]); g = set(top50)
                j = {n: len(g & v) / len(g | v) for n, v in refs.items()}; best = max(j, key=j.get)
                rows.append({"tumour": s, "K": k, "program": str(prog), "best_match": best, "jaccard": round(j[best], 3), "top10": " ".join(map(str, top50[:10]))})
        print("cNMF done", s, flush=True)
    except Exception as ex:
        print("cNMF failed", s, type(ex).__name__, str(ex)[:200], flush=True)
    pd.DataFrame(rows).to_csv(tab / "cnmf_all_tumours_v2.tsv", sep="\t", index=False)
d = pd.DataFrame(rows)
if len(d):
    d6 = d[d.K == 6]; sm = d6.groupby("tumour").jaccard.agg(["count", "median", "max"]).round(2); sm.to_csv(tab / "cnmf_all_tumours_summary_v2.tsv", sep="\t"); print(sm.to_string(), flush=True)
    rec = d6.groupby("best_match").agg(tumours=("tumour", "nunique"), median_jaccard=("jaccard", "median")).sort_values("tumours", ascending=False).round(2); rec.to_csv(tab / "cnmf_all_tumours_recurrence_v2.tsv", sep="\t"); print(rec.head(20).to_string(), flush=True)
print("done", flush=True)
