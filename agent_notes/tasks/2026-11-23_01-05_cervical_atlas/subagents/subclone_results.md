# Node-primary subclones: FUD_T4 (primary) and FUD_L1 (node), E-MTAB-12305. Exploratory, one patient.

**Reading by the pre-registered rule: undetermined.** Linear-like fails on all three conditions. Parallel-like fails on one condition only, because only 2 of the 15 shared events are truncal.
Run: `scripts/12_node_primary_subclones.py`, job 362820 (identical numbers in jobs 362816 and 362818). Tables are `results/tables/node_primary_subclones_*.tsv`; copies are in `docs/report/tables/`.

**Method.**
1. The step 04 caller (`cnv_signal`) runs on the malignant_like cells of both sites and on the normal_adjacent epithelium (the baseline), with 8,000 E-MTAB-12305 non-epithelial reference cells. The output is an arm mean per cell over 39 arms with at least 30 genes.
2. A cell has a gain on an arm if its arm mean is above the baseline 95th percentile and above 0. It has a loss if the mean is below the 5th percentile and below 0. An event is present if at least 30% of the cells carry the call and that share is at least 3 times the baseline share.
3. Noise floor: I split the primary into random halves 100 times and counted the events private to one half. The floor is the 95th percentile of the 200 per-half counts.
4. Subclones: I drew 1,736 cells per site (seed 0) and clustered them with Ward linkage on the arm means. I chose k in 2-6 by silhouette. The tree is an average-linkage tree of the subclone mean profiles plus the normal mean profile.
5. Every threshold and the reading rule are written in the script header. They were fixed before any node-vs-primary result was seen, and they did not change after the twin run (job 362814).

**Cells** (`_summary`): primary 4,924, node 1,736, baseline 3,601 (FUD_N1 and FUD_N2; FUD_N3 has no epithelium), 12,635 genes. Median UMI: primary 20,790.5, node 11,987.

**Events** (`_summary`, `_events`, `_noise`): the primary has 25, the node 24. Of these, 15 are shared, 9 are node-private and 10 are primary-private. The noise floor is 2 private events per half (mean 0.615, maximum 2).
- Node-private events, as the share of node cells against the share of primary cells: 1p gain 0.90 vs 0.07, 17p gain 0.32 vs 0.09, 17q gain 0.36 vs 0.05. The others are 9p, 9q, 12p, 12q and 14q loss and 16q gain.
- Primary-private events, as primary against node: 8q gain 0.58 vs 0.21, 15q gain 0.53 vs 0.16, 17p loss 0.40 vs 0.09, 17q loss 0.34 vs 0.05. The others are 6p, 6q, 21q, 22q and 13q loss and 7p gain. So chromosome 17 is gained in the node and lost in the primary.
- In the 100 half splits, each node-private event was private in at most 1% of splits, and each primary-private event in at most 2%. The exception is 13q loss, private in 57% of splits, because its primary share of 0.304 sits at the 0.30 cut.
- Shared events: 1q gain, 2p loss, 2q loss, 3p gain, 3q gain, 4p loss, 4q loss, 5q loss, 7q gain, 11p loss, 11q gain, 16p gain, 18p gain, 18q gain and 20p gain. Only 3q gain and 5q loss are in the truncal set. 3p is gained at both sites (0.32 primary, 0.68 node), 5p carries no event, and 13q loss is primary-only.

**Subclones** (`_silhouette`, `_subclones`): the silhouette is low for every k. It is 0.157 at k = 2 (chosen) and between 0.105 and 0.139 at k = 3-6.
- S1 holds 924 node cells (53.2% of the node subsample) and 14 primary cells (0.8%).
- S2, the main clone, holds 1,722 primary cells (99.2%) and 812 node cells (46.8%).
- In the tree, normal is the outgroup and the tumour subclones split as S1 | S2. At k = 4, 740 more node cells form a second node-dominated subclone (node fraction 0.85). 1,664 of the 1,736 node cells (95.9%) then sit in node-dominated subclones.

**Pre-registered criteria.** Linear-like fails three times. The node lacks 10 of the 24 main-clone events. It has 9 private events, against a floor of 2. 53% of its cells sit in the node-dominated S1, which forms one whole side of the first split. Parallel-like fails only on "shared events mainly truncal": 2 of 15 is 13%, and the rule needs at least 50%. Both sites have private events above the floor (9 and 10, against 2).

**Post hoc, descriptive only** (`_profiles`, columns `group`, `median_umi`). I added this breakdown after the first full run, and it adds no threshold. It suggests that low depth puts node cells into the primary's clone.
- Median UMI is 22,018 for the node cells in S1, 1,932.5 for the node cells in S2, and 21,436.5 for the primary cells in S2.
- 5 of the 9 node-private events reach 30% in both node groups: 1p gain, 14q loss, 16q gain, 17p gain and 17q gain. 1p gain is in 0.99 of S1-node cells and 0.80 of S2-node cells, against 0.06 of S2-primary cells. 17q gain is 0.38 and 0.33, against 0.04. 9p, 9q, 12p and 12q loss reach 30% only in S1-node (S2-node 0.17-0.29).
- 9 of the 10 primary-private events stay below 30% in the deep S1-node cells, for example 8q gain 0.18, 15q gain 0.13 and 17p loss 0.10, against 0.58, 0.53 and 0.41 in S2-primary. The exception is 22q loss, at 0.35 in S1-node.
- Inferred, not tested: the two sites share many non-truncal arm events, and each has about 9-10 private events. That fits a common ancestor carrying most of the arm changes, followed by divergence. That pattern is neither of the two pre-registered patterns.

**Limitations.**
- The study covers one patient, and the pairing is inferred from the shared age in the SDRF. RNA-inferred CNV sees only large segments, so focal events are invisible, and expression programs can mimic an arm signal.
- The node epithelium carries plasma-cell RNA. Immunoglobulin loci sit on 2p, 14q and 22q, and 14q loss is node-private.
- The node cells fall into two depth groups. The noise floor covers sampling within the primary only, not technical differences between sites.
- The brief's truncal set does not fit this tumour: 3p is gained here, and 5p has no event. At most 3 truncal events could therefore have been shared.
- The analysis uses one subsample seed, and the silhouette is low. A phylogeny needs DNA, such as WES or WGS of both sites, or single-cell DNA.
