"""Marker-based lineage labels. Scores are computed on log-normalised expression and do not use any embedding,
so they are an independent label for benchmarking the integration."""
import numpy as np
import pandas as pd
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


def cluster_lineage(a, cluster_key="leiden", label_key="coarse_label"):
    """Assign every cluster the majority marker-based lineage (ignoring 'unknown'); returns obs['lineage']."""
    known = a.obs[a.obs[label_key] != "unknown"]
    maj = known.groupby(cluster_key, observed=True)[label_key].agg(lambda s: s.value_counts().idxmax())
    a.obs["lineage"] = a.obs[cluster_key].map(maj).astype(str).values
    return maj


def map_author_label(s):
    """Map SCP1950 author cell-type ontology labels to our lineages."""
    s = str(s).lower()
    if "myofibroblast" in s or "pericyte" in s or "smooth" in s:
        return "smooth_muscle_pericyte"
    if "t cell" in s or "natural killer" in s:
        return "T_NK"
    if "b cell" in s or "plasma" in s:
        return "B_plasma"
    if any(k in s for k in ("macrophage", "myeloid", "monocyte", "dendritic", "granulocyte")):
        return "myeloid"
    if "endothelial" in s:
        return "endothelial"
    if "mesenchymal" in s or "fibroblast" in s:
        return "fibroblast"
    if any(k in s for k in ("basal", "epithelial", "keratinocyte", "malignant")):
        return "epithelial"
    return "other"


def author_lineage_labels(a, raw_dir):
    """Authors' cell-type label (SCP1950 only; '' for all other cells). The authors' barcodes lack the '-1' suffix."""
    from pathlib import Path
    md = pd.read_csv(Path(raw_dir) / "SCP1950" / "metadata" / "metadata.txt", sep="\t", skiprows=[1], index_col=0,
                     usecols=["NAME", "cell_type__ontology_label"])
    is_scp = (a.obs["dataset"] == "SCP1950").values
    key = (a.obs.loc[is_scp, "sample_id"].str.replace("SCP1950_", "", regex=False) + "_"
           + a.obs.loc[is_scp, "barcode"].astype(str).str.replace(r"-1$", "", regex=True))
    lab = np.full(a.n_obs, "", dtype=object)
    lab[is_scp] = md["cell_type__ontology_label"].reindex(key.values).fillna("").astype(str).values
    return lab
