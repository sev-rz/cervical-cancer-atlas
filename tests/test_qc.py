import sys; sys.path.insert(0, "src")
import anndata as ad
import numpy as np
import pandas as pd

from cervatlas.qc import filter_cells


def _cells():
    """Three cells: a 60,000-UMI cell, an ordinary cell, a cell below the UMI minimum."""
    obs = pd.DataFrame({"n_genes_by_counts": [6000, 1500, 300], "total_counts": [60000.0, 4000.0, 150.0],
                        "pct_counts_mt": [5.0, 5.0, 5.0], "predicted_doublet": [False, False, False]},
                       index=["high_umi", "ordinary", "low_umi"])
    return ad.AnnData(np.zeros((3, 2), dtype=np.float32), obs=obs)


def test_missing_or_null_max_umi_means_no_upper_bound():
    # pandas 3: Series.between(200, None) is False for every cell, so a removed cap once dropped all cells
    base = {"min_genes": 200, "min_umi": 200, "max_pct_mito": 20}
    for qc in (base, base | {"max_umi": None, "max_genes": None}):
        assert filter_cells(_cells(), qc).obs_names.tolist() == ["high_umi", "ordinary"]
    assert filter_cells(_cells(), base | {"max_umi": 50000}).obs_names.tolist() == ["ordinary"]
