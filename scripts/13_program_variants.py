"""Step 13 (CPU): robustness of the NMF meta-programs (proposals 3 and 4): rerun the per-tumour NMF pipeline
 (a) without SCP1950 (nuclei as a sensitivity check), (b) without mitochondrial, ribosomal and MALAT1/NEAT1 genes (nuclei-consistent gene set),
 (c) only on cells in the consensus tumour call (step 11). Each variant's meta-programs are compared with the full run by Jaccard overlap."""
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
from joblib import Parallel, delayed

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from cervatlas import load_params, project_paths
from cervatlas.annotate import lognorm_copy
from cervatlas.programs import meta_programs, robust_programs, sample_programs

params = load_params(); P = project_paths(params); tab = P["results"] / "tables"; pc = params["programs"]
a = sc.read_h5ad(P["processed"] / "atlas_annotated.h5ad")
base = (a.obs["epi_class"] == "malignant_like") & a.obs["condition"].isin(["tumor", "LN_metastasis"])
mal0 = a[base.values].copy(); del a
mal0 = lognorm_copy(mal0)
cons = pd.read_parquet(P["interim"] / "tumor_calls_by_method.parquet")["consensus_call"] if (P["interim"] / "tumor_calls_by_method.parquet").exists() else None
excl = lambda g: g.startswith(("MT-", "RPL", "RPS")) or g in ("MALAT1", "NEAT1")
full = pd.read_csv(tab / "meta_programs_ours.tsv", sep="\t"); full = {c: set(full[c].dropna()) for c in full.columns}


def run(mal, label, drop_genes=False):
    if drop_genes:
        mal = mal[:, [g for g in mal.var_names if not excl(g)]].copy()
    counts = mal.obs["sample_id"].value_counts(); keep = counts[counts >= pc["min_malignant_cells"]].index.tolist()

    def one(s):
        b = mal[mal.obs["sample_id"] == s].copy(); sc.pp.highly_variable_genes(b, n_top_genes=2000, flavor="seurat"); b = b[:, b.var["highly_variable"]]
        X = b.X.toarray() if hasattr(b.X, "toarray") else np.asarray(b.X)
        return s, sample_programs(X.astype(np.float64), b.var_names.values, pc["k_range"], pc["top_genes"], params["seed"])
    progs = dict(Parallel(n_jobs=12)(delayed(one)(s) for s in keep))
    chosen = robust_programs(progs, pc, pc["top_genes"]); mps, members, D, lab = meta_programs(chosen, top=pc["top_genes"])
    rows = []
    for k, genes in mps.items():
        gs = set(genes); j = {f: len(gs & v) / len(gs | v) for f, v in full.items()}; best = max(j, key=j.get)
        rows.append({"variant": label, "meta_program": k, "genes": len(gs), "tumours_contributing": len({s for s, _ in members[k]}), "best_full_match": best, "jaccard_with_best": j[best],
                     "mito_ribo_genes_in_top50": sum(excl(g) for g in genes), "top10": " ".join(list(genes)[:10])})
    print(label, "tumours", len(keep), "programs", sum(len(v) for v in progs.values()), "robust", len(chosen), "meta-programs", len(mps), flush=True)
    pd.DataFrame({k: pd.Series(v) for k, v in mps.items()}).to_csv(tab / f"meta_programs_variant_{label}.tsv", sep="\t", index=False)
    return rows, {"variant": label, "tumours": len(keep), "robust_programs": len(chosen), "meta_programs": len(mps)}


allrows, summ = [], []
for label, m, drop in (("no_SCP1950", mal0[(mal0.obs["dataset"] != "SCP1950").values].copy(), False), ("no_mito_ribo_genes", mal0, True)) + \
        ((("consensus_cells", mal0[cons.reindex(mal0.obs_names).fillna(False).values.astype(bool)].copy(), False),) if cons is not None else ()):
    r, s = run(m, label, drop); allrows += r; summ.append(s)
pd.DataFrame(allrows).to_csv(tab / "meta_program_variants.tsv", sep="\t", index=False); pd.DataFrame(summ).to_csv(tab / "meta_program_variants_summary.tsv", sep="\t", index=False)
print(pd.DataFrame(allrows)[["variant", "meta_program", "genes", "tumours_contributing", "best_full_match", "jaccard_with_best", "mito_ribo_genes_in_top50"]].round(2).to_string(), flush=True); print("done", flush=True)
