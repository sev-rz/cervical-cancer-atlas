"""Patient-level statistics: pseudobulk differential expression (pyDESeq2) and compositional tests (scCODA)."""
import numpy as np
import pandas as pd
import scipy.sparse as sp


def pseudobulk(a, group_key, layer="counts", min_cells=50):
    """Sum raw counts per group. Returns (counts DataFrame samples x genes, cells per group)."""
    g = a.obs[group_key].astype(str).values
    levels = [x for x in pd.unique(g) if (g == x).sum() >= min_cells]
    X = a.layers[layer] if layer in a.layers else a.X
    rows = []
    for lv in levels:
        rows.append(np.asarray(X[np.flatnonzero(g == lv)].sum(0)).ravel())
    return pd.DataFrame(np.vstack(rows), index=levels, columns=a.var_names).round().astype(int), pd.Series({lv: int((g == lv).sum()) for lv in levels})


def paired_deseq(counts, meta, contrast, design="~ patient_id + condition", min_total=10):
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.ds import DeseqStats
    keep = counts.columns[counts.sum(0) >= min_total]
    dds = DeseqDataSet(counts=counts[keep], metadata=meta, design=design, quiet=True)
    dds.deseq2()
    st = DeseqStats(dds, contrast=contrast, quiet=True)
    st.summary()
    return st.results_df.sort_values("padj")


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
