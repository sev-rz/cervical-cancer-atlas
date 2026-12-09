"""Statistics: Wilcoxon rank-sum tests on cells with Benjamini-Hochberg correction, and compositional tests (scCODA)."""
import numpy as np
import pandas as pd
import scanpy as sc


def wilcoxon_de(a, groupby, de, groups="all", reference="rest"):
    """Wilcoxon rank-sum test on cells, BH-corrected, on log1p(CP10k) of the raw counts in a.X (a is not changed).
    Returns the full table of every tested group: group, names, scores, pvals, pvals_adj, log2fc_scanpy (scanpy's fold change),
    log2fc_seurat = log2((mean CP10k in the group + 1) / (mean CP10k in the reference or rest + 1)), the Seurat v4 FindMarkers
    fold change that the cutoff's source uses (Li 2023 J Med Virol), pct_in / pct_out (share of cells with a count > 0), and
    significant = |log2fc_seurat| > de['min_abs_log2fc'] and BH FDR < de['max_fdr']."""
    b = a.copy()
    sc.pp.normalize_total(b, target_sum=1e4)
    cp = b.X.copy()
    sc.pp.log1p(b)
    sc.tl.rank_genes_groups(b, groupby, groups=groups, reference=reference, method="wilcoxon", corr_method="benjamini-hochberg")
    tested = list(b.uns["rank_genes_groups"]["names"].dtype.names)
    df = sc.get.rank_genes_groups_df(b, group=None)
    if "group" not in df.columns:                      # scanpy omits the column when one group was tested
        df.insert(0, "group", tested[0])
    df = df.rename(columns={"logfoldchanges": "log2fc_scanpy"})
    lab = b.obs[groupby].astype(str).values
    parts = []
    for g in tested:
        m_in = lab == g
        m_out = ~m_in if reference == "rest" else lab == reference
        mean_in, mean_out = (np.asarray(cp[m].mean(0)).ravel() for m in (m_in, m_out))
        pct_in, pct_out = (np.asarray((cp[m] > 0).sum(0)).ravel() / m.sum() for m in (m_in, m_out))
        parts.append(pd.DataFrame({"group": g, "names": b.var_names, "log2fc_seurat": np.log2((mean_in + 1) / (mean_out + 1)),
                                   "pct_in": pct_in, "pct_out": pct_out}))
    df = df.merge(pd.concat(parts), on=["group", "names"], how="left", validate="one_to_one")
    df["significant"] = (df["log2fc_seurat"].abs() > de["min_abs_log2fc"]) & (df["pvals_adj"] < de["max_fdr"])
    return df


def sccoda_test(a, cell_type_key, sample_key, covariate, est_fdr, reference_cell_type="automatic", num_samples=4000):
    """Bayesian composition test (scCODA). Returns (effects table of the first covariate level versus the reference level at
    est_fdr, the reference cell type used, the credible cell types at est_fdr 0.05 and 0.2). Pass the reference cell type of
    a first run to later runs on subsets, so their effects are relative to the same cell type."""
    import pertpy as pt
    m = pt.tl.Sccoda()
    md = m.load(a, type="cell_level", generate_sample_level=True, cell_type_identifier=cell_type_key,
                sample_identifier=sample_key, covariate_obs=[covariate])
    md = m.prepare(md, formula=covariate, reference_cell_type=reference_cell_type)
    m.run_nuts(md, num_samples=num_samples, num_warmup=1000)
    credible = {}
    for f in (0.05, 0.2):
        ce = m.credible_effects(md, est_fdr=f)
        credible[f] = sorted(ce.index.get_level_values(-1)[ce.values].astype(str))
    m.set_fdr(md, est_fdr=est_fdr)
    eff = md["coda"].varm[[k for k in md["coda"].varm.keys() if k.startswith("effect_df")][0]]
    return eff, md["coda"].uns["scCODA_params"]["reference_cell_type"], credible
