# Dataset papers: malignant calls, epithelial sub-clusters, DE, node vs primary (read 2026-12-09)

Read-only pass for `dataset_paper_methods_brief.md`. Every answer is checked against the full text. "not stated" means the main text (and the supplement, where one is named) does not say it. Fan 2023 and SCP1950/Liu X 2023 are left out as instructed.

## Sources and keys
Paths are under `docs/literature/notes/` unless given in full. "p.N" is the page of the PDF file. I converted PDFs with `pdftotext -layout` into the session scratchpad, which is temporary.
- **MET** `lihua2022_fimmu_966291.pdftxt` = Li C, Liu D, Yang S, Hua K. Front Immunol 2022;13:966291 (metastasis paper, E-MTAB-12305). The file named `...metastasis.pdftxt` holds the other paper (see Corrections).
- **PRE** `lihua2022_fimmu_metastasis.pdftxt` = Li C, Hua K. Front Immunol 2022;13:897366 (normal/HSIL/tumour/node immune paper, also E-MTAB-12305).
- **CB** `commbiol2022_s42003-022-04142-w.pdftxt` (Li C 2022 Commun Biol, E-MTAB-11948). **LET** `docs/literature/pdfs/li2023_cancercomm_precancer_cac212451.pdf` (Li & Hua 2023 letter; its samples are not deposited).
- **JMV** `/Users/sev_rz/Desktop/zhao lab/papers_atlas/Li_2023_JMedVirol_S-BSST1035.pdf` (no text file in notes/). **CHEN** `PMC11730844.txt`.
- **LI21** `PMC8099483.txt` (GSE168652 primary). **BRX** `li2023_biorxiv_hpv_GSE168652.pdftxt`.
- **QU** `PMC10631485.txt` (the whole article is one line, so it is cited as `:1` plus the section) and `papers_atlas/Qu_2023_CancerCommun_GSE197461.pdf`. I also searched the supplement `CAC2-43-1207-s001.docx` (Europe PMC, fetched 2026-12-09) for "CNV" and "correlat": no hit.
- **GUO** `PMC10040725.txt` plus supplement `CTM2-13-e1219-s001.pdf` (Europe PMC, fetched 2026-12-09; not in the repo). **XIA** `PMC12120119.txt`. **LIU** `PMC9882988.txt`. **WANG** `wang2025_scirep.pdftxt`.
- **SAN** Sandoval 2026, PMC13007708, NCBI BioC full text (fetched 2026-12-09; "psg N" = passage number). Its "Extended Materials and Methods" file was not obtained.
- GSE236738 has no paper in the repo, so it has no row below.

## Q1. Malignant-cell call
| Paper (data) | Method and reference cells | Window, score, threshold | Correlation rule | Quote (file:line) |
|---|---|---|---|---|
| MET (E-MTAB-12305) | inferCNV v1.6.0, cells grouped by sample and by cluster. Reference not stated | Window not stated. "Average CNV values were rounded to the closest integers". No per-cell call: CNA shown per cell type (Fig 1G) | none | "R package inferCNV ... v1.6.0 ... one is by sample, and the other is by cluster, or cell type" MET:179-184; "main copy number aberration (CNA) events in each cell type" MET:293-294 |
| PRE (E-MTAB-12305) | no CNV analysis (no "inferCNV"/"CNV" in the text) | - | - | not stated |
| CB (E-MTAB-11948) | inferCNV, reference not stated. Call per sub-cluster: C1-C4 high CNA, C5-C7 low | "A sliding window of 100 genes"; per epithelial cell, mean CNA "for each bin of 30 genes". No per-cell threshold | none | CB:325-327; "subcluster C1, C2, C3, and C4 exhibited copy number gains in chromosome 3q and 18 ... loss in ... 3p, 5, and 13" CB:76-78 |
| JMV (S-BSST1035) | inferCNV "for cell clusters labeled as epithelial/tumor cells ... in each single cell to identify malignant epithelial cells". Reference not stated | not stated | none | JMV p.4 (section 2.11) |
| CHEN (GSE197461 + S-BSST1035) | inferCNV 1.20, reference "endothelial cells and fibroblasts", "Approximately 20% of epithelial cells were randomly selected" | CNV score = "quadratic sum of CNV regions". No malignant threshold | none | CHEN:27 |
| LI21 (GSE168652) | no CNV. Epithelial/cancer cells by "EPCAM, TP63, CDH1, and CDKN2A" | - | - | LI21:15 |
| BRX (GSE168652) | no CNV | - | - | not stated |
| QU (GSE197461 + GSE208653) | inferCNV 0.8.2, reference "endothelial cells, fibroblasts and smooth muscle cells". Run "in epithelial cells from each clinical sample" | "CNV signal, defined as the mean of the squared CNV values across the genome". Window not stated. Signal > 0.04 | "Putative malignant cells were defined as those with a CNV signal > 0.04 and CNV correlation > 0.5." Combined by AND. What is correlated with what, Pearson or Spearman, and which cells form the mean profile: not stated (main text and supplement) | QU:1 section 2.5; QU p.4; "from each clinical sample" QU p.7 |
| GUO (GSE208653) | inferCNV, "The epithelial cells were selected as malignant cells, leaving all the remaining cells as normal cells". Call per cluster: clusters 6, 7, 9, 13 (higher CNV, cancer samples only) | "cutoff= 0.1, analysis_mode= 'samples' ... cluster_by_groups=TRUE, denoise=TRUE ... HMM=F"; "window size of 101 genes". No per-cell threshold | none | GUO supp p.26; PMC10040725.txt:17 |
| XIA (GSE208653 re-analysis) | inferCNV, reference "the normal epithelial cells in NO_HPV". Tumour cells in CA_HPV "based on K-means clustering" | no threshold | none | XIA:32, XIA:81 |
| LIU (PRJCA008573) | inferCNV "with default parameters". Reference not stated | "The quadratic sum of the CNV region was calculated as the CNV signal, and cells with a CNV signal of >0.04 were defined as putative tumor cells" | none | LIU:95 |
| WANG (GSE208653, GSE197461, GSE168652 + SCP1950) | inferCNV 1.16, reference lymphocytes ("CNV scores of Epi clusters relative to Lym"). Malignant = clusters 0, 3, 4, 5, 7 from CNV + stemness + markers | no threshold | none | WANG:164-167, 315-317, 357 |
| SAN (GSE297041) | method not stated in the main text. "34,484 tumor cells" | not stated | none | SAN psg 54 |

## Q2. Malignant or epithelial sub-clustering
| Paper | Cells clustered, pooling | Correction for this step | HVG, PCs | Algorithm, resolution | Characterization; patient-specific? | Quote |
|---|---|---|---|---|---|---|
| MET | all 27,641 epithelial cells of 3 tumours + P-LN, pooled -> Epi 0-6 | none stated (UMI count and mito % regressed) | 2,000 HVG, 30 PCs (main clustering; not restated for epithelium) | Louvain; resolution not stated | markers, GO, GSVA, metabolism per cluster; cluster proportions per sample (Fig 2D); "tumor cells ... had prominent molecular intertumor heterogeneity" (CNV) | MET:165-174, 319-320, 368, 296-297 |
| PRE | no epithelial sub-clustering (NK/T and myeloid only) | - | 2,000 HVG, 30 PCs (main) | Louvain | - | PRE:105-110, 225 |
| CB | all epithelial cells of 3 tumours + 3 NAT, pooled -> C1-C7 ("C1 ... C5 were mainly from tumor samples, whereas ... C6 and C7 ... from normal samples") | none stated: "data of all samples was normalized and merged" | 2,000 HVG; PCs not stated | graph-based, "find the optimal cluster resolution" | FindAllMarkers, CNA per sub-cluster, GO, SCENIC | CB:52-54, 380, 390-396 |
| LET | 28,364 epithelial cells of normal, HPV+ normal, HSIL, AIS -> 13 clusters | not stated | not stated in the letter | not stated | proportions per group | LET p.1 |
| JMV | all 40,894 epithelial cells of 3 SCC + 3 AD, pooled -> C0-C9 | "reintegration, reclustering, and reannotation ... using the same analysis" = Harmony "to remove the batch effects" (variable not stated) | 2,000 HVG, 20 PCs | FindClusters, resolution 0.8 | markers, DoRothEA; "Tumor cells exhibited a patient-specific expression pattern" | JMV p.3 (2.4-2.5), p.6 |
| CHEN | 27,282 epithelial cells of 8 tumours, pooled -> Epi C0-C8 | "re-integration ... following the same analytical pipeline" = Harmony "to integrate multiple samples" | 2,000 HVG, 25 PCs | FindClusters, resolution 0.2 | GSVA; cluster composition per group (bar plot) | CHEN:15, 18, 51 |
| LI21 | epithelial clusters 0, 1, 3, 8 of the global clustering (1 patient); cluster 8 sub-clustered -> 6 subclusters | none (1 patient) | 2,000 HVG, 30 PCs | Louvain | markers, GSEA, Monocle | LI21:15, 19, 56 |
| BRX | 1 tumour, global clustering | none | 2,000 HVG, 20 PCs | "Louvain ... resolution of 0.6" | markers, HPV+ fraction per cluster | BRX:211-213 |
| QU | epithelial cells of 17 samples, "unsupervised reclustering" -> 24 subclusters | fastMNN "(k = 5, d = 50 ...) to correct for batch effects among samples" (global step) | 10 PCs (global); HVG not stated | graph-based; resolution not stated | FindAllMarkers Wilcoxon | QU:1 section 2.4; QU p.7 (Fig 1C) |
| GUO | all epithelial cells of 9 samples -> 15 clusters | none stated | Macosko dispersion HVG, number not stated; PCs not stated | graph-based | markers, HPV reads, CNV per cluster | PMC10040725.txt:17; GUO supp p.20 |
| XIA | malignant only: tumour cells of CA_HPV (3 patients) -> Epi_C1-C3 | Harmony v1.2.1 (global) | not stated | not stated | markers, cell cycle, CytoTRACE, GO, metabolism, TFs | XIA:39, 72 |
| LIU | all squamous epithelial cells of 13 samples (4 stage groups) -> 8 subclusters | Harmony (global; variable not stated) | HVG number not stated, "top 30 significant principal components" | not stated | FindAllMarker default, GSVA; group differences by "two-sided unpaired Wilcoxon rank sum test" on signature scores | LIU:23-24, 77, 80 |
| WANG | 34,293 epithelial cells AND nuclei pooled -> 8 clusters | Harmony "across samples" | 2,000 HVG; PCs not stated | FindClusters, resolution not stated | CNV, stemness, markers per cluster | WANG:146, 154, 312 |
| SAN | tumour cells only | not stated | not stated | not stated | "clustering reflected patient-specific profiles rather than conventional histopathological features" | SAN psg 54 |

## Q3. DE thresholds
| Paper | Test / function | logFC | min.pct | adj p | Correction | Quote |
|---|---|---|---|---|---|---|
| MET | FindAllMarkers (only.pos = T); node vs tumour DEGs | markers: none; node vs tumour "Log2FC>2" | 0.25 | < 0.05 ("p_val_adj<0.05") | not stated | MET:190-195, 312-314 |
| PRE | FindAllMarkers (only.pos = T) | not stated | 0.25 | < 0.05 | not stated | PRE:124-126 |
| CB | FindAllMarkers (clusters); tumour vs NAT per cell type | "\|log2FoldChange\| >0.585" | "at least 20% of cells in either sample groups" | < 0.01 | not stated | CB:317-319, 396 |
| JMV | FindMarkers, "default parameters of the Wilcoxon rank-sum test" | \|log2FC\| > 0.50 | default | "false discovery rate < 0.01" | FDR (method not named) | JMV p.3 (2.5) |
| CHEN | FindAllMarkers, Wilcoxon | \|log2FC\| > 0.25 | not stated | < 0.05 | not stated | CHEN:18 |
| LI21 | FindMarkers | "fold change (FC) >1.5" | not stated | < 0.01 | "Benjamini-Hochberg" | LI21:62 |
| BRX | FindAllMarker / FindMarker, Wilcoxon | \|log2FC\| > 0.25 | not stated | < 0.05 | "Bonferroni-adjusted" | BRX:219-223 |
| QU | FindAllMarkers / FindMarkers, Wilcoxon (malignant vs non-malignant epithelium) | "lnFC > 0.25" (natural log) | > 0.1 | none: "P value < 0.05" | none | QU:1 sections 2.4, 2.6 |
| GUO | FindMarkers (test not named for scRNA; "wilcox" named for spatial DE) | \|log2FC\| > 0.58 | not stated | none: "P value < 0.05" | none | GUO supp p.20 |
| XIA | not stated ("Wilcoxon rank-sum" for non-parametric tests, P < 0.05) | - | - | - | - | XIA:102 |
| LIU | FindAllMarker "default parameters"; DEGs for GO | \|logFC\| > 0.5 | default | < 0.05 | not stated | LIU:80, 86 |
| WANG | FindMarkers | \|log2FC\| > 0.25 | 25% in either group | < 0.05 | not stated | WANG:177-178 |
| SAN | scRNA thresholds not stated; bulk DE: Wilcoxon, BH, adj p < 0.05, log2FC > 0.8 | - | - | - | - | SAN psg 31, 33 |

## Q4. Node (lymph-node metastasis) vs primary
Only MET compares tumour cells of a node with primary tumours. Its node is one sample (P-LN), from the same patient as "tumor 3" (MET:235). PRE has the same single node but compares only composition and immune cells. No other dataset paper has node samples. SAN lists "Node Positive" only as a clinical variable (SAN psg 179).

| What MET compared | How | Quote |
|---|---|---|
| Epithelial sub-cluster fractions | proportion of each Epi cluster per sample (Fig 2D), descriptive, no test | "The proportion of each cell cluster in four samples" MET:368 |
| DE node vs every primary | P-LN vs tumour 1, 2 and 3 separately, then the overlap of up-regulated genes, then GO | "957, 982, and 220 DEGs between P-LN vs. tumor 1, P-LN vs. tumor 2, and P-LN vs. tumor 3 ... (Log2FC>2 and p_val_adj<0.05). A Venn diagram showed 120 significantly overlapping upregulated genes in P-LN" MET:312-316 |
| DE node vs same-patient primary | volcano P-LN vs tumour 3; node up: IGLC2, IGHG4, IGKC | "tumor 3 and P-LN came from the same patient, so we focused on ... tumor 3 and the P-LN sample" MET:321-327 |
| Module scores | immune escape and surveillance scores, boxplots, \*\*\*P < 0.001 (t-test, cell level) | MET:371, MET:213 |
| Metabolism | per cluster; "the metastatic lymph node had a lower metabolic level" | MET:381-384 |
| Trajectory | Monocle 2 on epithelial cells; tumour and node at the two ends; node with CDH3, ECM1, TGFB1, VIM (EMT) | MET:387, 399-406 |
| CNV | "tumor cells from the primary tumor and metastasis LN exhibited high CNV levels in different regions" (no test) | MET:720-721 |
| Metastatic vs non-metastatic primary | tumour 3 vs tumours 1-2: GSVA hallmarks, cell-type proportions, DE (\|log2FC\|>2) | MET:269-270, 297 |
| Immune and stroma | NK/T P-LN vs N-LN DE and scores; macrophages and CAFs P-LN vs tumour 3 | MET:406-407, 571, 574 |
| PRE | cell-type composition in groups N, H, T, L (L n = 1), descriptive | "changing trend of cell number in four groups (N, H, T and L)" PRE:177 |

The statistics in MET are cell-level t-tests (MET:211-214). No paper tests node vs primary composition at sample level, and none uses scCODA. Mapping to the atlas: the E-MTAB-12305 SDRF has Sample 9 (neoplasm, 48 y) and Sample 10 (metastatic lymph node, 48 y) (`sdrf_E-MTAB-12305.txt`). That these are MET's "tumor 3" and P-LN (atlas T4 and L1, `metadata/sources.tsv`) is inferred from the shared age, not stated by the paper. MET's N-LN is not in the deposit (card 01).

## Q5. Author cell labels in the deposits
No paper states that cell-level labels were deposited. The file lists show the following.
| Deposit | What it ships | Cell labels? | Source |
|---|---|---|---|
| E-MTAB-12305, E-MTAB-11948 | per sample barcodes, features, matrix.mtx and one csv (`H1matrixdata.csv`, `Sample1.csv`) | none listed | `sdrf_E-MTAB-12305.txt`, `sdrf_E-MTAB-11948.txt` (Derived Array Data File columns) |
| S-BSST1035 | dense CSV matrices; "raw data ... available from the corresponding author" | none known | `metadata/sources.tsv`; JMV p.17 |
| GSE168652 | `GSM5155196_Tumor.tar.gz`, `GSM5155197_Normal.tar.gz` | none | GEO suppl filelist.txt (fetched 2026-12-09) |
| GSE197461 | 10x mtx per sample plus `*_all_contig_annotations.csv` (TCR) for SCC_1-3, ADC_1-5 | no labels, but TCR contigs mark T cells by barcode | GEO filelist.txt |
| GSE208653, GSE236738 | 10x mtx per sample | none | GEO filelist.txt |
| PRJCA008573 / OMIX001005 | `*.count.txt` per sample | none | `agent_notes/.../omix001005_inventory.tsv` |
| GSE297041 | one Seurat object `GSE297041_CESC_18_scRNA_rmdoublet_0.2_cluster_ident_without_anchor.rds` | the converted h5ad has obs `sampleID_v2`, `category`, `caseID` as recorded; whether the rds meta.data also holds cluster idents or cell types is not recorded (the name suggests resolution-0.2 cluster idents) | `agent_notes/tasks/2026-11-27_treated_cohorts/STATE.md:10`; GEO suppl listing |

## Consensus for the atlas
**(1) Qu correlation rule.** Only QU uses a correlation criterion (1 paper; it covers GSE197461 and GSE208653). QU states only: inferCNV with endothelial, fibroblast and smooth-muscle reference cells, CNV signal = mean of squared CNV values, malignant = signal > 0.04 AND CNV correlation > 0.5. The definition of "CNV correlation" is missing from the main text and from the supplement: what is correlated with what, the correlation type, and whether the mean profile is per sample. The earlier note "cell profile vs tumor mean > 0.5" (card 00, item 7) is an earlier agent's reading, not QU's text. LIU uses the same signal definition and the same 0.04 cut with no correlation (1 paper). The code needs a definition that no dataset paper gives, so this is the user's choice:
- (a) Pearson r of each cell's CNV vector with the mean vector of the top 5% of epithelial cells by CNV signal in the same sample. This is the convention of Puram et al. 2017 (Cell), whose wording QU repeats. That source is outside the dataset papers and I recall it from memory; I did not check it in a file here.
- (b) the same, with the mean over all epithelial cells of the sample.
- (c) the same, with the mean over cells above our burden threshold in the sample.
The combination is AND in QU. Our burden threshold (95th percentile of normal epithelium) replaces QU's 0.04, as the user decided. 0 dataset papers back any of (a)-(c).

**(2) Malignant sub-clustering.** The papers agree on some steps and split on others.
- Cells: 9 papers cluster all epithelial cells of all conditions together and read malignancy per cluster (MET, CB, LET, JMV, CHEN, QU, GUO, LIU, WANG). 2 papers cluster malignant cells only (XIA, SAN). The user's choice (malignant only) follows XIA and SAN.
- Pooling: all papers pool patients. None clusters per patient. JMV and SAN report that tumour-cell clusters are patient-specific, and MET shows cluster fractions per sample.
- Correction: Harmony in 5 (JMV and CHEN re-integrate at the epithelial step; LIU, WANG, XIA at the global step; CHEN and WANG name samples as the batch). fastMNN in 1 (QU). None stated in 5 (MET, CB, GUO, LI21, LET); BRX is 1 sample.
- HVG: 2,000 in every paper that gives a number (MET, PRE, CB, JMV, CHEN, LI21, BRX, WANG). No paper gives another number.
- PCs: 30 in 4 (MET, PRE, LI21, LIU); 20 in 2 (JMV, BRX); 25 in 1 (CHEN); 10 in 1 (QU); not stated in 5.
- Algorithm: Louvain is named in 4 (MET, PRE, LI21, BRX). The others use Seurat FindClusters or "graph-based" without a name. **No dataset paper uses Leiden.** The user's "Leiden as the dataset papers do" does not match the texts, so the user needs to confirm Leiden or switch to Louvain.
- Resolution: 0.8 (JMV), 0.6 (BRX), 0.2 (CHEN; the GSE297041 file name also says 0.2), "optimal" (CB); not stated elsewhere. There is no consensus value.
- Marker test: FindAllMarkers with the Wilcoxon default in all papers that characterise clusters. Then GO or GSVA per cluster (MET, CB, JMV, CHEN, LIU, XIA). CB, GUO and WANG also compare CNV per sub-cluster.

**(3) DE thresholds.** Every paper that names a test uses Seurat's Wilcoxon on cells. No dataset paper uses pseudobulk. The papers split on the thresholds:
- logFC: 0.25 log2 in 3 (BRX, CHEN, WANG); QU uses 0.25 on the natural-log scale. 0.5 in 2 (JMV, LIU). About 0.585 (FC 1.5) in 3 (CB, LI21, GUO). 2 in MET, for node vs tumour only.
- min.pct: 0.25 in 3 (MET, PRE, WANG); 0.2 in 1 (CB); 0.1 in 1 (QU); default or not stated elsewhere.
- Adjusted p: < 0.05 in 6 (MET, PRE, BRX, CHEN, WANG, LIU); < 0.01 in 3 (CB, LI21, JMV); raw P < 0.05 in 2 (QU, GUO).
- Correction method: BH in 2 (LI21; JMV says "FDR"); Bonferroni in 1 (BRX); not named in the rest. The user's BH choice matches LI21 and JMV.

**(4) Node vs primary.** One paper (MET) does this, on n = 1 node. The steps it used:
- sub-cluster fractions per sample, descriptive only;
- DE of the node vs each primary separately, then the overlap of up-regulated genes;
- DE of the node vs the same-patient primary (atlas L1 vs T4, inferred mapping), with log2FC > 2 and adj p < 0.05;
- immune-escape and surveillance module scores;
- metabolism, a Monocle 2 trajectory, and CNV regions, all descriptive.
No paper uses a composition model, so scCODA rests on the user's decision and not on a dataset paper. PRE adds only the node's cell-type composition.

## Corrections to the cards and the brief (found while reading)
1. File names are swapped. `lihua2022_fimmu_metastasis.pdftxt` is doi 10.3389/fimmu.2022.897366 (the premalignant/immune paper, header line 3). `lihua2022_fimmu_966291.pdftxt` is the metastasis paper. The brief maps them the other way round. Cards 01 and 16 carry the correct DOIs.
2. Card 09 says "PMC9780385 re-read", but PMC9780385 is the metastasis paper; Commun Biol is PMC9649750. Card 09's "Update 2026-11-26" (N-LN, P-LN, tumour 3, macrophages, CAFs) describes MET, not CB.
3. QU analysed 17 samples: GSE197461 (8) plus GSE208653 (9) (QU:1 section 2.3). Its Fig 1D example "SCC_4" is a GSE208653 sample (GEO filelist). So QU's rule was applied to Guo's samples too.
4. Card 04's Guo CNV settings (cutoff 0.1, window 101, denoise, HMM off, all non-epithelial cells as reference) are confirmed in the supplement p.26. `sources.tsv` still says Guo's methods are missing; they are in that supplement.
5. XIA's methods say inferCNV ran on "epithelial cells in tumor samples" (XIA:81), but its results use NO_HPV normal epithelium as the reference (XIA:32). The two statements are not reconciled in the text.
