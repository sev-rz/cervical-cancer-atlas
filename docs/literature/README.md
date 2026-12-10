# Literature

The papers behind the atlas: the paper of each public dataset, and five papers that the user added on 2026-12-09. The set holds only these two kinds of paper. Papers outside it were removed on 2026-12-09 and remain in git history.

- [`literature_review.pdf`](literature_review.pdf), built from `literature_review.tex`, states what the atlas can take from each paper, compares their methods in one table and gives the read status of every citation.
- `cards/` holds one reading card per paper, with line-level notes. `cards/00_TODO_bugs_found_while_reading.md` lists the issues found while reading.
- `papers/` holds the 16 paper PDFs. The cards call this folder `papers_atlas/`, the local folder the PDFs were copied from. Sandoval et al. 2026 has no PDF.
- `access/`, `notes/` and `screenshots/` hold the portal records that `metadata/sources.tsv` was checked against: GEO headers, ArrayExpress sample sheets and portal screenshots. Extracted full texts, publisher XML, supplements and older PDF copies stay on the local machine.

## Papers

"Settings" are the thresholds that `config/params.yaml` takes from the paper. "Full text" means that the main text was read. The review lists the parts left unread.

| Paper | Dataset | Role in the atlas | Card | Read |
|---|---|---|---|---|
| [Li et al. 2022, Front Immunol 13:966291](papers/Li_Hua_2022_FrontImmunol_metastasis_E-MTAB-12305.pdf) | E-MTAB-12305 | tumors and the only lymph-node metastasis; settings: UMI minimum, 30 PCs, regression, Louvain | 01 | full text |
| [Li & Hua 2022, Front Immunol 13:897366](papers/Li_Hua_2022_FrontImmunol_premalignant_E-MTAB-12305.pdf) | E-MTAB-12305 | normal, HSIL and tumor samples of the same deposit | 16 | full text |
| [Li et al. 2022, Commun Biol 5:1208](papers/Li_Hua_2022_CommunBiol_E-MTAB-11948.pdf) | E-MTAB-11948 (same files as E-MTAB-12305 T1-T3, N1-N3) | arm-level copy-number signature checked in step 05; settings: gene and UMI minimum, Scrublet | 09 | full text, Discussion at headline level |
| [Li & Hua 2023, Cancer Commun 43:1055 (letter)](papers/Li_Hua_2023_CancerCommun_letter.pdf) | none, data on request | not in the atlas; precancer samples of the same group | 19 | full text and Supporting Information |
| [Li et al. 2023, J Med Virol 95:e28857](papers/Li_2023_JMedVirol_S-BSST1035.pdf) | S-BSST1035 | the three adenocarcinomas; settings: gene minimum, 20% mitochondrial cap, 2,000 HVGs, Louvain 0.8, DE thresholds | 05 | full text |
| [Qu et al. 2023, Cancer Commun 43:1207](papers/Qu_2023_CancerCommun_GSE197461.pdf) | GSE197461, GSE208653 | GSE197461 tumors; settings: gene minimum, mitochondrial cap, "CNV correlation > 0.5" of the tumor call | 08 | full text |
| [Chen et al. 2025, World J Surg Oncol 23:12](papers/Chen_2025_WorldJSurgOncol_S-BSST1035_GSE197461.pdf) | GSE197461, S-BSST1035 (re-analysis) | no samples of its own; settings: sub-cluster resolution 0.2 | 07 | full text, Discussion body not read |
| [Li et al. 2021, Mol Ther Nucleic Acids 24:682](papers/Li_Hua_2021_MolTherNucleicAcids_GSE168652.pdf) | GSE168652 | one tumor and its adjacent normal; settings: 30 PCs | 20 | full text |
| [Guo et al. 2023, Clin Transl Med 13:e1219](papers/Guo_2023_ClinTranslMed_GSE208653.pdf) | GSE208653 | normal, HPV-infected normal, HSIL and tumor samples | 04 | full text; supplement Methods read on 2026-11-24, not stored |
| [Liu et al. 2023, Sci Adv 9:eadd8977](papers/Liu_2023_SciAdv_PRJCA008573.pdf) | PRJCA008573 | FACS-sorted normal, CIN and tumor samples; settings: mitochondrial cap, 30 PCs, regression | 03 | full text |
| [Dai et al. 2024, Cell Rep Med 5:101550](papers/Dai_2024_CellRepMed_GSE236738.pdf) | GSE236738 | tumors before and after chemoradiotherapy | 21 | full text |
| Sandoval et al. 2026, Cancer Res 86:1639 (no PDF) | GSE297041 | tumors before and during chemoradiation; its author clusters are checked in step 04 | 15 | main text from PMC13007708 |
| [Cao et al. 2023, EMBO J 42:e110757](papers/Cao_2023_EMBOJ_HRA001742.pdf) | HRA001742 (controlled, not in the atlas) | added by the user: paired tumor and adjacent samples, scCODA checked with ALDEx2 | 13 | full text except Discussion and Expanded View |
| [Lei et al. 2026, J Med Virol 98:e70912](papers/Lei_2026_JMedVirol_PRJCA059199.pdf) | PRJCA059199 (T cells only) | added by the user: confirms that the PRJCA008573 normals are ectocervix of endometrial-cancer patients | 22 | full text |
| [Lin et al. 2024, Front Immunol 15:1351287](papers/Lin_2024_FrontImmunol_GSE171894.pdf) | GSE171894 (not used) | added by the user: re-analysis of the excluded dataset | 23 | full text |
| [Kim et al. 2022, J Gynecol Oncol 33:e7](papers/Kim_2022_JGynecolOncol_GSE168009.pdf) | GSE168009 (bulk RNA-seq) | added by the user: bulk signature of poor response to chemoradiotherapy | 24 | full text |
| [Chen W et al. 2025, Front Immunol 16:1633748](papers/ChenW_2025_FrontImmunol_ESCC_GSE145370.pdf) | GSE145370 | added by the user; it studies esophageal, not cervical, cancer | 25 | full text |
