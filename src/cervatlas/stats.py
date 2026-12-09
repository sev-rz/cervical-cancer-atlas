"""Statistics: Wilcoxon rank-sum tests on cells with Benjamini-Hochberg correction, and compositional tests (scCODA)."""
import scanpy as sc


def wilcoxon_de(b, groupby, de, groups="all", reference="rest"):
    """Wilcoxon rank-sum test on cells, BH-corrected (b.X log-normalised). Returns the full table of every tested group
    (columns group, names, scores, logfoldchanges, pvals, pvals_adj) with 'significant' = |log2FC| > de['min_abs_log2fc']
    and BH FDR < de['max_fdr']."""
    sc.tl.rank_genes_groups(b, groupby, groups=groups, reference=reference, method="wilcoxon", corr_method="benjamini-hochberg")
    tested = list(b.uns["rank_genes_groups"]["names"].dtype.names)
    df = sc.get.rank_genes_groups_df(b, group=None)
    if "group" not in df.columns:                      # scanpy omits the column when one group was tested
        df.insert(0, "group", tested[0])
    df["significant"] = (df["logfoldchanges"].abs() > de["min_abs_log2fc"]) & (df["pvals_adj"] < de["max_fdr"])
    return df


def sccoda_test(a, cell_type_key, sample_key, covariate, fdr=0.2, num_samples=4000):
    """Bayesian composition test; returns the effects table of the first covariate level versus the reference."""
    import pertpy as pt
    m = pt.tl.Sccoda()
    md = m.load(a, type="cell_level", generate_sample_level=True, cell_type_identifier=cell_type_key,
                sample_identifier=sample_key, covariate_obs=[covariate])
    md = m.prepare(md, formula=covariate, reference_cell_type="automatic")
    m.run_nuts(md, num_samples=num_samples, num_warmup=1000)
    m.set_fdr(md, est_fdr=fdr)
    return md["coda"].varm[[k for k in md["coda"].varm.keys() if k.startswith("effect_df")][0]]
