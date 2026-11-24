# Li C et al. Front Immunol 2022 (premalignant lesion, cervical cancer and metastatic lymph nodes; PMC9263187) - E-MTAB-12305 (second paper on the same deposit)
Read status: Methods, abstract, design and limitations read; results (immune subsets by stage) skimmed.
Design: 10 untreated patients in four groups (HSIL, tumor, metastatic node ...), 59,913 cells.
Methods: collagenase IV + DNase I digestion; 10x 3' v1 kit on NextSeq500 with 59-bp reads (LOW coverage); Cell Ranger 3.0.1; Seurat 3.0.1; QC <200 UMIs or >10% mito removed; clusters driven by cell cycle excluded from downstream analysis; manual markers.
Authors' limits: relatively low coverage of 3' sequencing, limited sample size, observational.
Relevance: (1) together with the metastasis paper this explains why E-MTAB-12305 is a mixed bag: v1 chemistry, short reads, two papers' samples; (2) low-depth libraries have more dropout, so dataset-level batch correction matters here; (3) excluding cell-cycle-driven clusters downstream (their step) would remove proliferating tumor cells, unlike ours.
