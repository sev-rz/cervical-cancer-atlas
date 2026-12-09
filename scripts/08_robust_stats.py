"""Step 8 (CPU): robustness of the composition test: scCODA (tumour vs adjacent samples, as in step 7; the model has condition
only, no patient term) repeated with each patient left out once. Every leave-one-out run uses the reference cell type that the
all-patient run chose, so the inclusion probabilities refer to the same reference. A failed run stops the step."""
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
fdr = params["sccoda"]["est_fdr"]
a = sc.read_h5ad(P["processed"] / "atlas_final.h5ad")
PATIENTS = ["FUD_P1", "FUD_P2", "FUD_P3", "G168652_P1"]
sel = a[a.obs["condition"].isin(["tumor", "normal_adjacent"]) & a.obs["patient_id"].isin(PATIENTS)].copy()
patients = sorted(sel.obs["patient_id"].unique())
print("patients in the test:", patients, flush=True)

eff, ref, credible = sccoda_test(sel, "lineage", "sample_id", "condition", fdr)
print("all patients: reference cell type", ref, "| credible at est_fdr 0.05:", credible[0.05], "| at 0.2:", credible[0.2], flush=True)
cols = {"all patients": eff["Inclusion probability"]}
for p in patients:
    eff_p, _, credible_p = sccoda_test(sel[sel.obs["patient_id"] != p], "lineage", "sample_id", "condition", fdr, reference_cell_type=ref)
    cols[f"without {p}"] = eff_p["Inclusion probability"]
    print(f"without {p}: credible at est_fdr 0.05:", credible_p[0.05], "| at 0.2:", credible_p[0.2], flush=True)
sc_tab = pd.concat(cols, axis=1)
sc_tab["reference_cell_type"] = ref
sc_tab.to_csv(tab / "sccoda_lopo_inclusion_probability.tsv", sep="\t")
print(sc_tab.round(2).to_string(), flush=True)
print("done", flush=True)
