# Zhang et al. EBioMedicine 2023 (cervical cancer stem-like cells; PMC10277926) - GSA-Human subHRA005765 (submission ID only)
Read status: Abstract, Methods (QC, Scanpy, inferCNV HMM, stemness), results opening and limitations read; most results sections skimmed.
Design: ~122,400 cells from 20 biopsies: 5 healthy controls, 4 HSIL, 5 microinvasive, 6 invasive squamous carcinoma.
Methods: Scanpy; genes 200-6,000 and mito <50% (very permissive); genes in <2 cells removed; SingleR annotation; inferCNV with an HMM; stemness index (one-class logistic regression); Wilcoxon on cells with genes expressed in >=30% of cells and fold change >=2, Bonferroni. Validation by tissue-array multiplex IHC.
Limits: no LSIL samples; T/B clonality not examined; no in-vivo/in-vitro functional validation.
Relevance: best published normal -> HSIL -> microinvasive -> invasive series, but the raw data are controlled and the released accession is untraced (subHRA005765 is only the submission); its mito <50% cutoff would need re-filtering before pooling.
