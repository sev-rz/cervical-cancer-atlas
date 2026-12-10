"""Step 12 (CPU): copy-number subclones of the node-primary pair of E-MTAB-12305, exploratory and one patient: FUD_T4 (primary tumour,
Li & Hua 2022 "tumor 3") and FUD_L1 (its positive lymph node; the pairing is inferred from the shared age in the SDRF, patient_id FUD_P4).
Question: was the node seeded late from the primary's main clone (linear-like) or early, after which both sites evolved apart (parallel-like)?
Every threshold below was fixed before any node-vs-primary result was seen.
 (a) Signal: cnv_signal (the step 04 caller) on the malignant_like cells of FUD_T4 and FUD_L1 and all epithelial cells of the normal_adjacent
     samples of E-MTAB-12305 (the baseline); reference = up to 8,000 non-epithelial cells of E-MTAB-12305 as in step 04. Arm mean per cell
     over arms with >= MIN_ARM_GENES genes (centromeres as in step 11b).
 (b) Calls per cell and arm: gain if the arm mean > the GAIN_PCT percentile of the baseline cells and > 0; loss if < the LOSS_PCT percentile
     and < 0.
 (c) Events: an arm event is present in a set of cells if its share of called cells is >= MIN_SHARE and >= MIN_FOLD x the baseline share.
     Shared, node-private and primary-private events come from all malignant_like cells of each site. Noise floor: the primary's cells split
     at random into two halves N_SPLITS times, the events private to one half against the other counted with the same rule; floor = the
     NOISE_PCT percentile of the 2 x N_SPLITS per-half counts. A site's private events are above the floor when their count is > floor.
 (d) Subclones: both sites subsampled to the smaller site's cell count (seeded), Ward clustering of the pooled cells on their arm means,
     k in K_RANGE by the largest silhouette (ties: smaller k). A subclone is node-dominated when node cells are >= NODE_DOMINATED of its
     cells. Tree: average linkage (Euclidean) of the subclone mean profiles plus the baseline mean profile ('normal'). Main clone = the
     subclone with the most primary cells; its events = rule (c) on its primary cells.
 (e) Reading: linear-like if every main-clone event is present in the node, the node-private events are <= floor, and the node nests in
     the primary's subclones (fewer than half of the node cells in node-dominated subclones, or the node-dominated subclones are not one
     whole side of the first split of the tumour subclones in the tree); parallel-like if >= MAINLY_TRUNCAL of the shared events are
     truncal (TRUNCAL) and both sites have private events > floor; otherwise undetermined.
Writes results/tables/node_primary_subclones_*.tsv(.gz) and results/figures/node_primary_subclones.png."""
import sys
from collections import Counter
from pathlib import Path

import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
from scipy.cluster.hierarchy import dendrogram, fcluster, leaves_list, linkage, to_tree
from sklearn.metrics import silhouette_score

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from cervatlas import load_params, project_paths
from cervatlas.malignant import cnv_signal, ensure_gtf

DATASET, PRIMARY, NODE = "E-MTAB-12305", "FUD_T4", "FUD_L1"
REF_LIN = ["T_NK", "B_plasma", "myeloid", "endothelial", "fibroblast", "smooth_muscle_pericyte", "mast"]   # as step 04
MIN_ARM_GENES, GAIN_PCT, LOSS_PCT = 30, 95, 5
MIN_SHARE, MIN_FOLD = 0.30, 3.0
N_SPLITS, NOISE_PCT = 100, 95
K_RANGE = range(2, 7)
NODE_DOMINATED = 0.8
TRUNCAL = {("3q", "gain"), ("3p", "loss"), ("5p", "loss"), ("5q", "loss"), ("13q", "loss")}
MAINLY_TRUNCAL = 0.5
CEN = {"chr1": 123.4, "chr2": 93.9, "chr3": 90.9, "chr4": 50.0, "chr5": 48.8, "chr6": 59.8, "chr7": 60.1, "chr8": 45.2, "chr9": 43.0, "chr10": 39.8, "chr11": 53.4,
       "chr12": 35.5, "chr13": 17.7, "chr14": 17.2, "chr15": 19.0, "chr16": 36.8, "chr17": 25.1, "chr18": 18.5, "chr19": 26.2, "chr20": 28.1, "chr21": 12.0, "chr22": 15.0}
PRIM_C, NODE_C = "#1b9e77", "#d95f02"
CLONE_C = ["#7570b3", "#e7298a", "#66a61e", "#e6ab02", "#a6761d", "#666666"]   # Dark2 without the two site colours

params = load_params(); P = project_paths(params); tab = P["results"] / "tables"; fig = P["results"] / "figures"; pref = "node_primary_subclones"
for d in (tab, fig):
    d.mkdir(parents=True, exist_ok=True)
rng = np.random.default_rng(params["seed"])

# (a) signal of the two sites and the normal-adjacent baseline, one caller run so all three share reference and genes
A = ad.read_h5ad(P["processed"] / "atlas_final.h5ad", backed="r")
in_ds = (A.obs["dataset"] == DATASET).values; o = A.obs[in_ds]
sid = o["sample_id"].astype(str).values
pid = o.loc[np.isin(sid, [PRIMARY, NODE]), ["sample_id", "patient_id"]].astype(str).drop_duplicates()
if len(pid) != 2 or pid["patient_id"].nunique() != 1:
    raise SystemExit(f"{PRIMARY} and {NODE} must both be in {DATASET} with one shared patient_id; found {pid.values.tolist()}")
normal_samples = sorted(set(sid[(o["condition"] == "normal_adjacent").values]))
epi = (o["lineage"] == "epithelial").values
keep = ~epi | (epi & np.isin(sid, normal_samples)) | ((o["epi_class"] == "malignant_like").values & np.isin(sid, [PRIMARY, NODE]))
sub = A[np.flatnonzero(in_ds)[keep]].to_memory()
S, names, chrom, nref, pos = cnv_signal(sub, ensure_gtf(P["gtf"]), REF_LIN, [PRIMARY, NODE] + normal_samples, per_sample=sub.n_obs,
                                        seed=params["seed"], return_pos=True)
nepi = len(names) - nref; S, names = S[:nepi], names[:nepi]
cell_sid = sub.obs.loc[names, "sample_id"].astype(str).values
site = np.where(cell_sid == PRIMARY, "primary", np.where(cell_sid == NODE, "node", "baseline"))
arm = np.array([c.replace("chr", "") + ("p" if x / 1e6 < CEN[c] else "q") for c, x in zip(chrom, pos)])
genes = pd.Series(arm).value_counts()
arms = sorted([a for a in genes.index if genes[a] >= MIN_ARM_GENES], key=lambda s_: (int(s_[:-1]), s_[-1]))
M = np.column_stack([S[:, arm == a].mean(1) for a in arms])                       # (cells, arms)
prim, node, base = (np.flatnonzero(site == s_) for s_ in ("primary", "node", "baseline"))
base_samples = sorted(set(cell_sid[base]))
print(f"cells: primary {len(prim)}, node {len(node)}, baseline {len(base)} ({base_samples}); reference {nref}; genes {S.shape[1]}; arms {len(arms)}", flush=True)

# (b) per-cell arm calls against the normal-adjacent baseline
hi = np.maximum(np.percentile(M[base], GAIN_PCT, axis=0), 0); lo = np.minimum(np.percentile(M[base], LOSS_PCT, axis=0), 0)
calls = {"gain": M > hi, "loss": M < lo}
bshare = {d: c[base].mean(0) for d, c in calls.items()}


def shares(rows):
    return {d: c[rows].mean(0) for d, c in calls.items()}


def events(rows):
    """Arm events (arm, direction) present in the cells `rows`: share of called cells >= MIN_SHARE and >= MIN_FOLD x the baseline share."""
    sh = shares(rows)
    return {(a, d) for d in calls for j, a in enumerate(arms) if sh[d][j] >= MIN_SHARE and sh[d][j] >= MIN_FOLD * bshare[d][j]}


# (c) shared and private events, noise floor from random halves of the primary
ev_p, ev_n = events(prim), events(node)
shared, node_priv, prim_priv = ev_p & ev_n, ev_n - ev_p, ev_p - ev_n
split_counts, split_freq = [], Counter()
for i in range(N_SPLITS):
    perm = rng.permutation(prim); h = len(perm) // 2
    ea, eb = events(perm[:h]), events(perm[h:2 * h])
    split_counts.append((i, len(ea - eb), len(eb - ea))); split_freq.update(ea ^ eb)
noise = pd.DataFrame(split_counts, columns=["split", "private_in_half_a", "private_in_half_b"])
floor = float(np.percentile(noise[["private_in_half_a", "private_in_half_b"]].values, NOISE_PCT))
print(f"events: primary {len(ev_p)}, node {len(ev_n)}, shared {len(shared)}, node-private {len(node_priv)}, primary-private {len(prim_priv)}; "
      f"noise floor {floor} (mean {noise[['private_in_half_a', 'private_in_half_b']].values.mean():.2f})", flush=True)

# (d) subclones on equal-size subsamples
n_sub = min(len(prim), len(node))
sub_rows = np.r_[rng.choice(prim, n_sub, replace=False), rng.choice(node, n_sub, replace=False)]
X, site_sub = M[sub_rows], site[sub_rows]
Z = linkage(X, "ward"); order = leaves_list(Z)


def cut(k):
    """Subclone label of each subsampled cell for the Ward cut into k clusters, numbered S1..Sk in dendrogram order."""
    lab = fcluster(Z, k, "maxclust")
    ids = {c: f"S{i + 1}" for i, c in enumerate(pd.unique(lab[order]))}
    return np.array([ids[c] for c in lab])


def composition(lab):
    ct = pd.crosstab(pd.Series(lab, name="subclone"), pd.Series(site_sub, name="site")).reindex(columns=["primary", "node"], fill_value=0)
    ct.columns = ["primary_cells", "node_cells"]
    ct["share_of_primary_cells"] = ct["primary_cells"] / n_sub; ct["share_of_node_cells"] = ct["node_cells"] / n_sub
    ct["node_fraction"] = ct["node_cells"] / (ct["primary_cells"] + ct["node_cells"]); ct["node_dominated"] = ct["node_fraction"] >= NODE_DOMINATED
    return ct


cuts = {k: cut(k) for k in K_RANGE}
sil = {k: float(silhouette_score(X, lab)) for k, lab in cuts.items()}
k = max(sil, key=sil.get); clone = cuts[k]; clones = sorted(set(clone)); comp = composition(clone)
subclones = pd.concat({kk: composition(lab).assign(chosen=kk == k) for kk, lab in cuts.items()}, names=["k"])
main = comp["primary_cells"].idxmax()
main_rows = sub_rows[(clone == main) & (site_sub == "primary")]; ev_main = events(main_rows)
prof = np.vstack([X[clone == s_].mean(0) for s_ in clones] + [M[base].mean(0)]); leaf = clones + ["normal"]
Zt = linkage(prof, "average", metric="euclidean")


def leaves(nd):
    return {leaf[i] for i in nd.pre_order()}


top = to_tree(Zt)
for a_, b_ in ((top.get_left(), top.get_right()), (top.get_right(), top.get_left())):
    if leaves(a_) == {"normal"}:
        top = b_; break
sides = [leaves(c) - {"normal"} for c in (top.get_left(), top.get_right())]
node_dom = set(comp.index[comp["node_dominated"]])
node_in_dom = float(comp.loc[sorted(node_dom), "node_cells"].sum() / n_sub)
nested = node_in_dom < 0.5 or not any(s_ == node_dom for s_ in sides)

# (e) pre-registered reading
superset = ev_main <= ev_n
mainly_truncal = len(shared) > 0 and len(shared & TRUNCAL) / len(shared) >= MAINLY_TRUNCAL
linear_like = superset and len(node_priv) <= floor and nested
parallel_like = mainly_truncal and len(node_priv) > floor and len(prim_priv) > floor
reading = "linear-like" if linear_like else "parallel-like" if parallel_like else "undetermined"

# tables
def fmt(ev):
    return ", ".join(f"{a} {d}" for a, d in sorted(ev, key=lambda e: (arms.index(e[0]), e[1]))) or "none"


sh_p, sh_n, sh_m = shares(prim), shares(node), shares(main_rows)
ev_tab = pd.DataFrame([{"arm": a, "direction": d, "genes": int(genes[a]), "threshold": (hi if d == "gain" else lo)[j], "baseline_share": bshare[d][j],
                        "primary_share": sh_p[d][j], "node_share": sh_n[d][j], "main_clone_share": sh_m[d][j], "present_primary": (a, d) in ev_p,
                        "present_node": (a, d) in ev_n, "present_main_clone": (a, d) in ev_main,
                        "category": "shared" if (a, d) in shared else "node_private" if (a, d) in node_priv else "primary_private" if (a, d) in prim_priv else "absent",
                        "truncal": (a, d) in TRUNCAL, "private_in_half_splits": split_freq[(a, d)] / N_SPLITS}
                       for d in ("gain", "loss") for j, a in enumerate(arms)])
ev_tab.round(4).to_csv(tab / f"{pref}_events.tsv", sep="\t", index=False)
umi = sub.obs.loc[names, "total_counts"].values
# post hoc, descriptive only (added after the first full run): each subclone split by site, with median UMI, to show whether a site's
# lower depth drives the split and which events the node cells of a mixed subclone carry
groups = {"normal_baseline": base, "primary_all": prim, "node_all": node} | {s_: sub_rows[clone == s_] for s_ in clones} \
    | {f"{s_}_{t}": sub_rows[(clone == s_) & (site_sub == t)] for s_ in clones for t in ("primary", "node") if ((clone == s_) & (site_sub == t)).any()}
pd.DataFrame([{"group": g, "cells": len(r), "median_umi": float(np.median(umi[r])), "arm": a, "mean_signal": M[r, j].mean(), "share_gain": calls["gain"][r, j].mean(),
               "share_loss": calls["loss"][r, j].mean()} for g, r in groups.items() for j, a in enumerate(arms)]) \
    .round(4).to_csv(tab / f"{pref}_profiles.tsv", sep="\t", index=False)
subclones.round(4).to_csv(tab / f"{pref}_subclones.tsv", sep="\t")
pd.Series(sil, name="silhouette").rename_axis("k").round(4).to_csv(tab / f"{pref}_silhouette.tsv", sep="\t")
noise.to_csv(tab / f"{pref}_noise.tsv", sep="\t", index=False)
summary = {"primary_sample": PRIMARY, "node_sample": NODE, "primary_cells": len(prim), "node_cells": len(node), "baseline_cells": len(base),
           "baseline_samples": "+".join(base_samples), "reference_cells": nref, "genes": S.shape[1], "arms": len(arms),
           "primary_median_umi": float(np.median(umi[prim])), "node_median_umi": float(np.median(umi[node])),
           "events_primary": fmt(ev_p), "events_node": fmt(ev_n), "shared": fmt(shared), "node_private": fmt(node_priv), "primary_private": fmt(prim_priv),
           "n_shared": len(shared), "n_node_private": len(node_priv), "n_primary_private": len(prim_priv),
           "noise_floor": floor, "noise_mean_per_half": float(noise[["private_in_half_a", "private_in_half_b"]].values.mean()),
           "noise_max_per_half": int(noise[["private_in_half_a", "private_in_half_b"]].values.max()), "subsample_per_site": n_sub, "k": k, "silhouette": sil[k],
           "main_clone": main, "main_clone_primary_cells": len(main_rows), "events_main_clone": fmt(ev_main), "node_has_all_main_clone_events": superset,
           "node_dominated_subclones": "+".join(sorted(node_dom)) or "none", "share_of_node_cells_in_node_dominated": node_in_dom,
           "tree_first_split_of_tumour_subclones": " | ".join("+".join(sorted(s_)) for s_ in sides), "node_nested_in_primary_subclones": nested,
           "shared_truncal": len(shared & TRUNCAL), "shared_mainly_truncal": mainly_truncal, "reading": reading}
pd.Series(summary).to_csv(tab / f"{pref}_summary.tsv", sep="\t", header=False)
cells = pd.DataFrame(M, index=names, columns=arms).round(4); cells.insert(0, "site", site); cells.insert(1, "subclone", "")
cells.iloc[sub_rows, 1] = clone
cells.rename_axis("cell").to_csv(tab / f"{pref}_cells.tsv.gz", sep="\t")
for key, val in summary.items():
    print(f"  {key}: {val}", flush=True)
print(comp.round(3).to_string(), flush=True)

# figure: cells ordered by Ward leaf order (subclones contiguous) with site and subclone bars, and the subclone tree
f, ax = plt.subplots(1, 4, figsize=(16, 7.5), gridspec_kw={"width_ratios": [0.35, 0.35, 9, 3], "wspace": 0.04})
vmax = float(np.percentile(np.abs(X), 99)); co = clone[order]
ax[0].imshow((site_sub[order] == "node").astype(int)[:, None], aspect="auto", interpolation="nearest", cmap=ListedColormap([PRIM_C, NODE_C]), vmin=0, vmax=1)
ax[1].imshow(pd.Categorical(co, categories=clones).codes[:, None], aspect="auto", interpolation="nearest",
             cmap=ListedColormap(CLONE_C[:k]), vmin=-0.5, vmax=k - 0.5)
im = ax[2].imshow(X[order], aspect="auto", interpolation="nearest", cmap="RdBu_r", vmin=-vmax, vmax=vmax)
for s_ in clones:
    rows = np.flatnonzero(co == s_)
    ax[1].text(0, rows.mean(), s_, ha="center", va="center", fontsize=8, color="white", rotation=90)
    ax[2].axhline(rows.max() + 0.5, color="k", lw=0.8)
for a_, t in zip(ax[:2], ["site", "subclone"]):
    a_.set_xticks([]); a_.set_yticks([]); a_.set_title(t, fontsize=8, rotation=90, va="bottom")
ax[2].set_xticks(range(len(arms))); ax[2].set_xticklabels(arms, rotation=90, fontsize=7); ax[2].set_yticks([])
ax[2].set_xlabel("chromosome arm (genome order)")
cax = ax[2].inset_axes([0.0, -0.2, 0.45, 0.025]); f.colorbar(im, cax=cax, orientation="horizontal"); cax.tick_params(labelsize=7)
cax.set_title("arm mean of the inferred copy-number signal (red: gain-like, blue: loss-like)", fontsize=7, loc="left")
ax[2].legend(handles=[Patch(color=PRIM_C, label=f"primary {PRIMARY}"), Patch(color=NODE_C, label=f"node {NODE}")], loc="upper right",
             bbox_to_anchor=(1.0, -0.17), ncol=2, frameon=False, fontsize=8)
labels = [f"{s_}: {comp.loc[s_, 'share_of_node_cells']:.0%} of node, {comp.loc[s_, 'share_of_primary_cells']:.0%} of primary" for s_ in clones]
dendrogram(Zt, orientation="left", labels=labels + ["normal-adjacent epithelium"], ax=ax[3], color_threshold=0, above_threshold_color="k", leaf_font_size=8)
ax[3].set_xlabel("distance between mean arm profiles (average linkage)", fontsize=8); ax[3].tick_params(axis="x", labelsize=7); ax[3].set_title("subclone tree", fontsize=9)
f.suptitle(f"{PRIMARY} (primary) and {NODE} (lymph node): {n_sub} malignant_like cells per site, Ward k = {k} (silhouette {sil[k]:.2f}); "
           f"reading: {reading}", fontsize=10)
f.savefig(fig / f"{pref}.png", dpi=150, bbox_inches="tight"); plt.close(f)
print("done", flush=True)
