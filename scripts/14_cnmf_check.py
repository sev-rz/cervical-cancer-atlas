"""Step 14 (CPU): cNMF cross-check of the per-tumour programs (Kotliar 2019) on three large tumours; cNMF programs are compared with our meta-programs and Fan's by Jaccard overlap of their top 50 genes."""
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
a = sc.read_h5ad(P["processed"] / "atlas_annotated.h5ad")
ours = pd.read_csv(tab / "meta_programs_ours.tsv", sep="\t"); fan = pd.read_csv("config/reference_programs/fan2023_nmf_mp.csv", index_col=0)
ref = {f"ours_{c}": set(ours[c].dropna()) for c in ours.columns}; ref.update({f"fan_{c}": set(fan[c].dropna()) for c in fan.columns})
out = P["interim"] / "cnmf"; out.mkdir(parents=True, exist_ok=True); rows = []
for s in ["FUD_T3", "FUD_T4", "G168652_T"]:
    b = a[((a.obs["sample_id"] == s) & (a.obs["epi_class"] == "malignant_like")).values].copy()
    if b.n_obs < 150: print("skip", s, b.n_obs); continue
    b.X = b.X.astype(np.float32); fn = out / f"{s}.h5ad"; b.write_h5ad(fn)
    try:
        K = [5, 6, 7]
        c = cNMF(output_dir=str(out), name=s)
        if not (out / s / "cnmf_tmp" / f"{s}.spectra.k_7.merged.df.npz").exists():   # reuse a finished factorization
            c.prepare(counts_fn=str(fn), components=K, n_iter=20, densify=False, num_highvar_genes=2000, seed=14)
            c.factorize(worker_i=0, total_workers=1); c.combine()
        for k in K:
            try: c.consensus(k=k, density_threshold=2.0, show_clustering=False)
            except TypeError: c.consensus(k=k, density_threshold=2.0)
            usage, scores, tpm, top = c.load_results(K=k, density_threshold=2.0)
            for prog in scores.columns:                      # cNMF gene scores: genes x programs
                top50 = list(scores[prog].sort_values(ascending=False).index[:50]); genes = set(top50)
                j = {n: len(genes & v) / len(genes | v) for n, v in ref.items()}; best = max(j, key=j.get)
                rows.append({"tumour": s, "K": k, "program": str(prog), "best_match": best, "jaccard": j[best], "top10": " ".join(map(str, top50[:10]))})
        print("cNMF done", s, flush=True)
    except Exception as ex:
        print("cNMF failed", s, type(ex).__name__, str(ex)[:300], flush=True)
pd.DataFrame(rows).to_csv(tab / "cnmf_vs_our_programs.tsv", sep="\t", index=False)
if rows: print(pd.DataFrame(rows).round(2).to_string(), flush=True)
print("done", flush=True)
