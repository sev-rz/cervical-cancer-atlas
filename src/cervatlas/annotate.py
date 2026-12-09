"""Marker-based lineage labels. Scores are computed on log-normalised expression and do not use any embedding."""
import numpy as np
import scanpy as sc
import yaml


def load_markers(path="config/marker_genes.yaml"):
    with open(path) as f:
        return yaml.safe_load(f)


def lognorm_copy(a):
    b = a.copy()
    sc.pp.normalize_total(b, target_sum=1e4)
    sc.pp.log1p(b)
    return b


def score_lineages(a, markers, min_score=0.1, min_margin=0.05):
    """Adds obs[score_<lineage>] and obs[coarse_label]; low-confidence cells are 'unknown'."""
    b = lognorm_copy(a)
    names = []
    for lin, genes in markers.items():
        genes = [g for g in genes if g in b.var_names]
        sc.tl.score_genes(b, genes, score_name=f"score_{lin}", random_state=0)
        a.obs[f"score_{lin}"] = b.obs[f"score_{lin}"].values
        names.append(lin)
    S = np.column_stack([a.obs[f"score_{n}"].values for n in names])
    top = S.argmax(1)
    srt = np.sort(S, axis=1)
    ok = (srt[:, -1] >= min_score) & ((srt[:, -1] - srt[:, -2]) >= min_margin)
    a.obs["coarse_label"] = np.where(ok, np.array(names)[top], "unknown")
    return a


def cluster_lineage(a, cluster_key="louvain", label_key="coarse_label"):
    """Assign every cluster the majority marker-based lineage (ignoring 'unknown'); returns obs['lineage']."""
    known = a.obs[a.obs[label_key] != "unknown"]
    maj = known.groupby(cluster_key, observed=True)[label_key].agg(lambda s: s.value_counts().idxmax())
    a.obs["lineage"] = a.obs[cluster_key].map(maj).astype(str).values
    return maj

