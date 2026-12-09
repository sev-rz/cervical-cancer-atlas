"""Step 2 (CPU): merge the per-dataset QC tables of step 1 into results/tables/qc_summary.tsv and draw qc_overview.png.
Stops when a dataset's tables are missing or a sample failed QC, so the atlas is never built from an incomplete QC run."""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from cervatlas import load_params, project_paths
from cervatlas.utils import included_samples

P = project_paths(load_params())
samples = included_samples(load_params()).set_index("sample_id")
qdir = P["interim"] / "qc_tables"
datasets = sorted(samples["dataset"].unique())
missing = [d for d in datasets if not (qdir / f"{d}_summary.tsv").exists()]
if missing:
    raise SystemExit(f"step 1 tables missing for datasets {missing} (expected in {qdir})")
stats = pd.concat([pd.read_csv(qdir / f"{d}_summary.tsv", sep="\t") for d in datasets], ignore_index=True)
if "error" in stats and stats["error"].notna().any():
    raise SystemExit("samples failed QC in step 1:\n" + stats.loc[stats["error"].notna(), ["sample_id", "error"]].to_string())
absent = sorted(set(samples.index) - set(stats["sample_id"]))
if absent:
    raise SystemExit(f"samples without a QC row: {absent}")
stats["dataset"] = stats["sample_id"].map(samples["dataset"])
stats["condition"] = stats["sample_id"].map(samples["condition"])
(P["results"] / "tables").mkdir(parents=True, exist_ok=True)
stats.to_csv(P["results"] / "tables" / "qc_summary.tsv", sep="\t", index=False)
m = pd.concat([pd.read_parquet(qdir / f"{d}_metrics.parquet") for d in datasets])
order = stats.sort_values(["dataset", "sample_id"])["sample_id"].tolist()
ds = sorted(stats["dataset"].unique())
col = dict(zip(ds, plt.get_cmap("tab10").colors))
fig, ax = plt.subplots(4, 1, figsize=(15, 13), sharex=True)
for a, (c, lab, log) in zip(ax[:3], [("n_genes_by_counts", "genes per cell", True), ("total_counts", "UMIs per cell", True), ("pct_counts_mt", "mitochondrial %", False)]):
    data = [m.loc[m["sample_id"] == s, c].dropna().values for s in order]
    bp = a.boxplot(data, patch_artist=True, showfliers=False, widths=0.7)
    for patch, s in zip(bp["boxes"], order):
        patch.set_facecolor(col[samples.loc[s, "dataset"]])
    a.set_ylabel(lab)
    if log:
        a.set_yscale("log")
x = np.arange(1, len(order) + 1)
st = stats.set_index("sample_id").loc[order]
ax[3].bar(x - 0.2, st["cells_raw"], 0.4, color="lightgray", label="before QC")
ax[3].bar(x + 0.2, st["cells_qc"], 0.4, color=[col[d] for d in st["dataset"]], label="after QC")
ax[3].set_ylabel("cells"); ax[3].legend()
ax[3].set_xticks(x); ax[3].set_xticklabels(order, rotation=90, fontsize=7)
ax[0].legend(handles=[plt.Line2D([], [], marker="s", ls="", color=col[d], label=d) for d in ds], ncol=7, loc="upper center", bbox_to_anchor=(0.5, 1.25), frameon=False)
fig.tight_layout()
(P["results"] / "figures").mkdir(parents=True, exist_ok=True)
fig.savefig(P["results"] / "figures" / "qc_overview.png", dpi=130, bbox_inches="tight")
print(stats.groupby("dataset")[["cells_raw", "cells_qc"]].sum().to_string()); print("total", int(stats["cells_qc"].sum()), "of", int(stats["cells_raw"].sum()))
