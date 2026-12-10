# REPORT — cervical cancer atlas, rerun 2 (2026-12-10)

**Outcome.** The full pipeline (steps 00–12) ran on the cluster under the agreed rules. One combined report covers the atlas and the lab sample: `/Users/sev_rz/Desktop/zhao lab/cervical-cancer-atlas/docs/report/pdf/cervical_atlas_report.pdf` (17 pages). The literature review is `/Users/sev_rz/Desktop/zhao lab/cervical-cancer-atlas/docs/literature/literature_review.pdf` (9 pages). Both are on GitHub `main`.

## What ran
- Data: 70 samples from 8 public datasets plus the lab sample (LAB_WNX004), 461,720 cells x 15,705 genes after QC (genes >= 200, UMI >= 200, mito <= 20%, Scrublet score 0.28).
- Harmony by dataset, 2,000 HVG, 30 PCs, Louvain 0.8. Malignant_like = burden above the depth-matched threshold (5 UMI bins, D-a) AND Qu rule r > 0.5.
- Epithelial sub-clusters: 153,773 cells at 0.2 / 0.6 / 0.8; main resolution 0.2 (user).
- Steps 07–11b, and step 12 (node-primary copy-number subclones, exploratory). Job ids are in `STATE.md` and `subagents/subclone_log.md`.

## Main results (sources: `results/tables/` on the cluster, copies in `docs/report/tables/`)
| Result | Value |
|---|---|
| Malignant_like epithelial cells | 108,388 of 153,773 |
| Normal epithelium above T, per dataset x depth bin (D-a check) | 1.0–7.3% |
| Burden / T of malignant_like cells, untreated tumors vs HSIL | median 2.4–3.3x vs 1.25–1.55x (decision A: precancer calls are low-amplitude, not tumor-like) |
| Sub-clusters at 0.2 | 17; 16 with >= 5 patients; 3 single-patient tumor clusters |
| scCODA tumor vs adjacent (FDR 0.05) | epithelium up; endothelium, fibroblasts, smooth muscle down |
| Node vs primary DE (FUD_L1 vs FUD_T4) | 328 genes; 265 survive depth thinning; IGLC2/IGKC/IGHG4 among the top 5, as in Li & Hua 2022 |
| Tumor malignant_like vs non-malignant epithelium | 222 genes; 187 survive depth thinning |
| Node-primary subclones | 15 shared arm events, 9 node-private, 10 primary-private, noise floor 2; pre-registered reading "undetermined" |
| Lab sample | 88% myeloid; 199 epithelial cells near tumor epithelium; 3q gain, 3p and 5q loss; not an island in the map (own-share 0.5 vs peer median 0.333) |

## Comparison with the dataset papers
Cell counts match within 1–16% where the sample sets match. E-MTAB-12305 differs from the premalignant paper (+68%), but the two Li & Hua 2022 papers disagree on the same samples, and the node matches the metastasis paper within 5%. GSE297041: the deposit equals the paper's 80,828 cells within 0.7%; our QC removes 15%. G208653_HSIL_2 malignant_like calls sit at 1.24x T with no cancer arm pattern, in line with Qu 2023 Fig 1D–F.

## Corrections to what I told the user during the run
- SPP1: I wrote that the ambient-RNA flag did not hold at full size. It does hold. After depth thinning, 93.8% of the sample's T/NK cells express SPP1, against at most 23.3% in 50 atlas samples (`patient_WNX004_spp1_depth_matched.tsv`).
- scCODA: with G168652_P1 left out, only epithelium and smooth muscle stay credible at FDR 0.05 (the report states this).

## Limits
- T is learned in 3 datasets with normal tissue and transferred to the other 5.
- The node-primary analysis is one patient. The node is shallower than the primary (median UMI 11,987 vs 20,790.5), and the noise floor does not control depth. The pre-registered truncal set did not fit this tumor.
- Lab sample: no clinical metadata, BD Rhapsody chemistry, a mostly myeloid CNV reference, possible doublets in the epithelium.
- GSE297041 tumor-cell gap (25,347 epithelial vs 34,484 tumor cells in the paper) is not explained.
- `pixi.toml` still lists dropped tools (scvi, cnmf, scib-metrics); the repo `CLAUDE.md` still describes the old cluster-side PDF build. Neither was changed.

## Repo
Old atlas and patient reports: `docs/report/archive/` (local only). Literature: `docs/literature/` (README, cards, 16 paper PDFs, review). Step 12: `scripts/12_node_primary_subclones.py`. Metadata validator fixed (`OK: 23 datasets, 74 samples`).
