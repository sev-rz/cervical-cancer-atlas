import sys; sys.path.insert(0, "src")
import numpy as np

from cervatlas.malignant import cnv_correlation


def test_cnv_correlation_leave_one_out():
    """A 30-cell clone with a shared gain correlates with its sample's profile (r > 0.5, Qu 2023). Oracle: np.corrcoef
    against the explicit mean of the other profile cells. A profile of one cell leaves nothing after leave-one-out: NaN."""
    rng = np.random.default_rng(0)
    S = rng.normal(0, 0.1, (33, 200)).astype(np.float32)
    S[:30, :50] += 1.0                                   # sample A: clone with a gain on the first 50 genes
    groups = np.array(["A"] * 31 + ["B"] * 2)
    in_profile = np.array([True] * 30 + [False] + [True, False])   # A: 30 profile cells + 1 other; B: profile of one cell
    r = cnv_correlation(S, groups, in_profile)
    loo = [np.corrcoef(S[i], np.delete(S[:30], i, axis=0).mean(0))[0, 1] for i in range(30)]
    assert np.allclose(r[:30], loo, atol=1e-5)          # float32 input, float64 arithmetic
    assert (r[:30] > 0.5).all()
    assert np.isclose(r[30], np.corrcoef(S[30], S[:30].mean(0))[0, 1], atol=1e-5)   # non-profile cell: whole profile
    assert np.isnan(r[31])                               # its group's profile is the cell itself
    assert np.isclose(r[32], np.corrcoef(S[32], S[31])[0, 1], atol=1e-5)
