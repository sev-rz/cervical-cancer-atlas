"""Step 19b (CPU; v3 = v2 plus exclusion of immune, stromal and housekeeping genes from the NMF gene space): quick fixes after the review. (a) flag immune/stromal cells inside the malignant-like set with the lineage marker panels;
(b) rerun the per-tumour NMF meta-programs on the cleaned cells without mitochondrial/ribosomal/MALAT1/NEAT1 genes (v2 program set);
(c) node versus primary cell-level test on the cleaned cells with immediate-early/stress genes removed (dissociation artefacts).
Main pipeline outputs are NOT overwritten: everything is written with a _v3 suffix."""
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
from cervatlas.annotate import load_markers, lognorm_copy
from cervatlas.programs import assign_program, meta_programs, robust_programs, sample_programs, score_programs

params = load_params(); P = project_paths(params); tab = P["results"] / "tables"; pc = params["programs"]
a = sc.read_h5ad(P["processed"] / "atlas_final.h5ad", backed="r")
o = a.obs
epi_idx = np.flatnonzero((o["lineage"] == "epithelial").values)
e = a[epi_idx].to_memory(); e = lognorm_copy(e); e.obs = o.iloc[epi_idx].copy()
NORMAL = ["normal_healthy", "normal_adjacent", "HPV_infected_normal"]
mk = load_markers(); nonepi = [k for k in mk if k != "epithelial"]
for k, genes in mk.items():
    g = [x for x in genes if x in e.var_names]
    sc.tl.score_genes(e, g, score_name=f"mk_{k}", random_state=0)
S = e.obs[[f"mk_{k}" for k in nonepi]]; e.obs["nonepi_max"] = S.max(1).values; e.obs["nonepi_which"] = S.idxmax(1).str.replace("mk_", "").values
norm = e.obs["condition"].isin(NORMAL).values
thr = max(0.25, float(np.percentile(e.obs.loc[norm, "nonepi_max"], 95)))
e.obs["contaminated"] = (e.obs["nonepi_max"] > thr) & (e.obs["nonepi_max"] > e.obs["mk_epithelial"])
mal = (e.obs["epi_class"] == "malignant_like").values
e.obs["malignant_clean"] = mal & ~e.obs["contaminated"].values
print("contamination threshold", round(thr, 3), "flagged among malignant-like:", int((mal & e.obs["contaminated"].values).sum()), "of", int(mal.sum()), flush=True)
byc = e.obs.groupby("condition", observed=True).agg(cells=("contaminated", "size"), contaminated=("contaminated", "mean")).round(3)
bys = e.obs[mal].groupby("sample_id", observed=True).agg(malignant_like=("contaminated", "size"), contaminated=("contaminated", "mean"), top_lineage=("nonepi_which", lambda s: s[e.obs.loc[s.index, "contaminated"]].mode().iat[0] if e.obs.loc[s.index, "contaminated"].any() else "")).round(3)
byc.to_csv(tab / "contamination_by_condition_v3.tsv", sep="\t"); bys.to_csv(tab / "contamination_malignant_like_by_sample_v3.tsv", sep="\t")
print(byc.to_string(), "\n", bys.sort_values("contaminated", ascending=False).head(10).to_string(), flush=True)
e.obs[["nonepi_max", "nonepi_which", "contaminated", "malignant_clean", "mk_epithelial"]].to_parquet(P["interim"] / "tumor_calls_clean_v3.parquet")
pd.DataFrame({"threshold": [thr], "malignant_like": [int(mal.sum())], "flagged": [int((mal & e.obs["contaminated"].values).sum())], "malignant_clean": [int(e.obs["malignant_clean"].sum())]}).to_csv(tab / "contamination_summary_v3.tsv", sep="\t", index=False)

# (b) programs on cleaned cells without technical genes
tum = e.obs["condition"].isin(["tumor", "LN_metastasis"]).values
m2 = e[(e.obs["malignant_clean"].values & tum)].copy()
EXTRA = set("PTPRC CD52 CD53 LTB CCL3 CCL4 CCL5 CXCR4 SRGN TYROBP FCER1G LST1 AIF1 C1QA C1QB C1QC CD74 HLA-DRA HLA-DRB1 HLA-DPA1 HLA-DPB1 HLA-DQA1 HLA-DQB1 APOE APOC1 S100A4 VIM RGS1 RGS2 CORO1A LAPTM5 IL7R CD69 IGKC IGHA1 IGHG1 JCHAIN MZB1 COL1A1 COL1A2 COL3A1 DCN LUM FN1 SPARC IGFBP7 CAV1 TAGLN ACTA2 GAPDH TMSB4X TMSB10 ACTB ACTG1 PTMA B2M S100A6 S100A11 TPT1 EEF1A1 FTH1 FTL UBA52".split())
for _k, _v in load_markers().items():
    if _k != "epithelial": EXTRA |= set(_v)
excl = lambda g: g.startswith(("MT-", "RPL", "RPS")) or g in ("MALAT1", "NEAT1", "XIST") or g in EXTRA
m2 = m2[:, [g for g in m2.var_names if not excl(g)]].copy()
counts = m2.obs["sample_id"].value_counts(); keep = counts[counts >= pc["min_malignant_cells"]].index.tolist(); counts.to_csv(tab / "malignant_clean_cells_per_sample_v3.tsv", sep="\t")
print(len(keep), "tumours with >=", pc["min_malignant_cells"], "clean malignant cells", flush=True)


def one(s):
    b = m2[m2.obs["sample_id"] == s].copy(); sc.pp.highly_variable_genes(b, n_top_genes=2000, flavor="seurat"); b = b[:, b.var["highly_variable"]]
    X = b.X.toarray() if hasattr(b.X, "toarray") else np.asarray(b.X)
    return s, sample_programs(X.astype(np.float64), b.var_names.values, pc["k_range"], pc["top_genes"], params["seed"])


progs = dict(Parallel(n_jobs=8)(delayed(one)(s) for s in keep))
chosen = robust_programs(progs, pc, pc["top_genes"]); mps, members, D, lab = meta_programs(chosen, top=pc["top_genes"])
print(sum(len(v) for v in progs.values()), "programs ->", len(chosen), "robust ->", len(mps), "meta-programs", flush=True)
pd.DataFrame({k: pd.Series(v) for k, v in mps.items()}).to_csv(tab / "meta_programs_v3.tsv", sep="\t", index=False)
old = pd.read_csv(tab / "meta_programs_ours.tsv", sep="\t"); old = {c: set(old[c].dropna()) for c in old.columns}
fan = pd.read_csv("config/reference_programs/fan2023_nmf_mp.csv", index_col=0); fanp = {f"fan_{c}": set(fan[c].dropna()) for c in fan.columns}
rows = []
for k, genes in mps.items():
    gs = set(genes); j = {f"ours_{n}": len(gs & v) / len(gs | v) for n, v in old.items()}; j.update({n: len(gs & v) / len(gs | v) for n, v in fanp.items()})
    b = max(j, key=j.get); rows.append({"meta_program": k, "genes": len(gs), "tumours": len({s for s, _ in members[k]}), "best_match": b, "jaccard": round(j[b], 2), "top10": " ".join(list(genes)[:10])})
pd.DataFrame(rows).to_csv(tab / "meta_program_v3_summary.tsv", sep="\t", index=False); print(pd.DataFrame(rows).to_string(), flush=True)
# shares in clean malignant cells vs normal epithelium
en = e[:, [g for g in e.var_names if not excl(g)]].copy()
score_programs(en, mps, "v2"); cols = [f"v2_{k}" for k in mps if f"v2_{k}" in en.obs]
Sx = en.obs[cols].copy(); Sx.columns = [c[3:] for c in cols]; en.obs["v2_program"] = assign_program(Sx).values
grp = np.where(en.obs["condition"].isin(NORMAL), "normal_epithelium", np.where(en.obs["malignant_clean"], "tumor_malignant_clean", "other"))
sh = pd.crosstab(grp, en.obs["v2_program"], normalize="index").round(3); sh.to_csv(tab / "meta_program_v3_assignment_share_by_group.tsv", sep="\t"); print(sh.to_string(), flush=True)
pd.concat([Sx, en.obs[["v2_program", "sample_id", "condition", "malignant_clean"]]], axis=1).to_parquet(P["processed"] / "program_scores_v3_epithelium_per_cell.parquet")

# (c) node vs primary on clean cells without stress genes
STRESS = set("FOS FOSB FOSL1 JUN JUNB JUND IER2 IER3 IER5 ATF3 ATF4 EGR1 EGR2 DUSP1 DUSP2 DUSP5 HSPA1A HSPA1B HSPA6 HSPB1 HSP90AA1 HSP90AB1 HSPH1 DNAJB1 DNAJB4 ZFAND2A DDIT3 DDIT4 BTG1 BTG2 KLF2 KLF4 KLF6 NR4A1 NR4A2 PPP1R15A GADD45B SOCS3 NFKBIA CXCL8 CCNL1 MCL1 UBC UBB".split())
dd = e[(e.obs["malignant_clean"].values) & e.obs["sample_id"].isin(["FUD_L1", "FUD_T4"]).values].copy()
dd = dd[:, [g for g in dd.var_names if g not in STRESS and not excl(g)]].copy()
sc.tl.rank_genes_groups(dd, "sample_id", groups=["FUD_L1"], reference="FUD_T4", method="wilcoxon")
r = sc.get.rank_genes_groups_df(dd, "FUD_L1"); r = r.rename(columns={"names": "gene", "scores": "wilcoxon_z", "logfoldchanges": "log2fc_node_vs_primary", "pvals": "p_value", "pvals_adj": "p_adj"})
r.to_csv(tab / "L1_vs_T4_wilcoxon_clean_nostress_v3.tsv", sep="\t", index=False)
r2 = r[r.log2fc_node_vs_primary.abs() < 10]; top = pd.concat([r2.sort_values("wilcoxon_z", ascending=False).head(12).assign(direction="higher in node"), r2.sort_values("wilcoxon_z").head(12).assign(direction="higher in primary")])
top.to_csv(tab / "L1_vs_T4_wilcoxon_clean_nostress_top_v3.tsv", sep="\t", index=False)
print("clean cells", dict(dd.obs["sample_id"].value_counts()), "genes", len(r), "adj<0.05", int((r.p_adj < 0.05).sum()), "adj<0.001", int((r.p_adj < 0.001).sum()), flush=True)
print(top.groupby("direction").gene.apply(lambda x: " ".join(x.head(10))).to_dict(), flush=True); print("done", flush=True)
