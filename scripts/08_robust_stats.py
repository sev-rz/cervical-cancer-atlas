"""Step 8 (CPU): robustness of the composition test: scCODA (paired tumour vs adjacent, as in step 7) repeated with each
patient left out once; inclusion probabilities per lineage."""
import sys
import warnings
from pathlib import Path

import pandas as pd
import scanpy as sc

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from cervatlas import load_params, project_paths
from cervatlas.stats import sccoda_test
from cervatlas.utils import main_subcluster_key

warnings.filterwarnings("ignore")
params = load_params()
main_subcluster_key(params)                  # steps 07 onwards run only after the user picked the sub-cluster resolution
P = project_paths(params)
tab = P["results"] / "tables"
a = sc.read_h5ad(P["processed"] / "atlas_final.h5ad")
PAIR = ["FUD_P1", "FUD_P2", "FUD_P3", "G168652_P1"]
pair = a[a.obs["condition"].isin(["tumor", "normal_adjacent"]) & a.obs["patient_id"].isin(PAIR)].copy()
patients = sorted(pair.obs["patient_id"].unique())
print("patients in the paired test:", patients, flush=True)

rows = []
for p in [None] + patients:
    sub = pair if p is None else pair[pair.obs["patient_id"] != p]
    try:
        eff = sccoda_test(sub, "lineage", "sample_id", "condition")
        ip = eff["Inclusion probability"] if "Inclusion probability" in eff.columns else eff.iloc[:, 3]
        rows.append(ip.rename("all patients" if p is None else f"without {p}"))
    except Exception as e:
        print("scCODA failed", p, type(e).__name__, str(e)[:120], flush=True)
if rows:
    sc_tab = pd.concat(rows, axis=1); sc_tab.to_csv(tab / "sccoda_lopo_inclusion_probability.tsv", sep="\t"); print(sc_tab.round(2).to_string(), flush=True)
print("done", flush=True)
