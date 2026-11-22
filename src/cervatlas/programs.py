"""Gene programs of malignant cells: per-tumour NMF, robust-program selection (Fan 2023 rules, after Gavish 2023),
clustering into meta-programs, and per-cell program scoring."""
import numpy as np
import pandas as pd
import scanpy as sc
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import squareform
from sklearn.decomposition import NMF


def sample_programs(X, genes, k_range, top, seed=0):
    """NMF on one tumour's malignant cells. X: cells x genes log-normalised (dense). Returns list of (K, gene list)."""
    X = X - X.mean(0, keepdims=True)
    X[X < 0] = 0
    out = []
    for k in range(k_range[0], k_range[1] + 1):
        H = NMF(n_components=k, init="nndsvda", max_iter=400, random_state=seed).fit(X).components_
        for j in range(k):
            out.append((k, list(genes[np.argsort(-H[j])[:top]])))
    return out


def robust_programs(progs, cfg, top):
    """progs: {sample: [(K, genes)]}. Apply the three overlap rules of Fan 2023; returns list of (sample, K, genes)."""
    n_same, n_other, n_within = (int(round(cfg[k] * top)) for k in ("overlap_same_tumor_other_k", "overlap_other_tumor", "overlap_within_tumor_max"))
    flat = [(s, k, set(g)) for s, pl in progs.items() for k, g in pl]
    cand = []
    for i, (s, k, g) in enumerate(flat):
        same = any(s2 == s and k2 != k and len(g & g2) >= n_same for s2, k2, g2 in flat)
        other = [len(g & g2) for s2, k2, g2 in flat if s2 != s]
        if same and other and max(other) >= n_other:
            cand.append((max(other), i))
    chosen = []
    for _, i in sorted(cand, reverse=True):
        s, k, g = flat[i]
        if all(len(g & g2) < n_within + 1 for s2, k2, g2 in chosen if s2 == s):
            chosen.append((s, k, g))
    return chosen


def meta_programs(chosen, cut=0.85, min_programs=3, min_samples=2, top=50):
    """UPGMA on Jaccard distance; clusters with >= min_programs programs from >= min_samples tumours become meta-programs."""
    n = len(chosen)
    D = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            a, b = chosen[i][2], chosen[j][2]
            D[i, j] = D[j, i] = 1 - len(a & b) / len(a | b)
    Z = linkage(squareform(D), method="average")
    lab = fcluster(Z, t=cut, criterion="distance")
    mps, members = {}, {}
    for c in np.unique(lab):
        idx = np.flatnonzero(lab == c)
        if len(idx) < min_programs or len({chosen[i][0] for i in idx}) < min_samples:
            continue
        cnt = pd.Series([g for i in idx for g in chosen[i][2]]).value_counts()
        keep = cnt[cnt >= max(2, 0.25 * len(idx))].index[:top]
        mps[f"MP{len(mps) + 1}"] = list(keep)
        members[f"MP{len(mps)}"] = [(chosen[i][0], chosen[i][1]) for i in idx]
    return mps, members, D, lab


def score_programs(a, programs, prefix):
    """scanpy score_genes for each program; adds obs[<prefix>_<name>]. a.X must be log-normalised."""
    for name, genes in programs.items():
        genes = [g for g in genes if g in a.var_names]
        if len(genes) >= 5:
            sc.tl.score_genes(a, genes, score_name=f"{prefix}_{name}", random_state=0)
    return a


def assign_program(scores, ratio=0.85):
    """Top program per cell if the runner-up scores <= ratio * top (positive scores only), else 'unresolved'."""
    S = scores.values
    top = S.argmax(1)
    srt = np.sort(S, axis=1)
    ok = (srt[:, -1] > 0) & (srt[:, -2] <= ratio * srt[:, -1])
    return pd.Series(np.where(ok, scores.columns[top], "unresolved"), index=scores.index)
