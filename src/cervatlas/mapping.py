"""Reference mapping with scArches: place new cells on the atlas without retraining it (Lotfollahi et al. 2022)."""
import numpy as np
import pandas as pd


def map_query(query, ref_model_dir, batch_key="dataset", max_epochs=100):
    """query: AnnData with raw counts in X or layers['counts'], same gene symbols as the atlas, obs[batch_key] set.
    Returns (latent array, predicted labels). Reference weights are frozen; only a small adapter is trained."""
    import scvi
    q = query.copy()
    q.layers["counts"] = q.layers["counts"] if "counts" in q.layers else q.X.copy()
    m = scvi.model.SCANVI.load_query_data(q, ref_model_dir)
    m.train(max_epochs=max_epochs, plan_kwargs={"weight_decay": 0.0}, accelerator="gpu", batch_size=1024)
    return m.get_latent_representation(), m.predict(), m


def accuracy_table(true, pred):
    """Per-lineage and overall accuracy of predicted labels against marker-based labels (unknown cells excluded)."""
    d = pd.DataFrame({"true": np.asarray(true), "pred": np.asarray(pred)})
    d = d[d["true"] != "unknown"]
    per = d.groupby("true").apply(lambda x: pd.Series({"cells": len(x), "accuracy": (x["true"] == x["pred"]).mean()}))
    per.loc["ALL"] = [len(d), (d["true"] == d["pred"]).mean()]
    return per
