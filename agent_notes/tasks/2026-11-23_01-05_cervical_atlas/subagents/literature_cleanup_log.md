# Literature cleanup log (2026-12-09, brief: literature_cleanup_brief.md)

Outcome: the cards, local literature files and references.bib now hold only the kept set (16 PDFs in papers_atlas + Sandoval 2026 without PDF). The review was rewritten and builds to a 9-page PDF with no overfull boxes or undefined citations.

## Cards
- Kept and corrected: 00, 01, 03, 04, 05, 07, 08, 09, 13, 15, 16, 19, 20.
- Moved to trash/literature_cleanup_2026-12-09/cards/: 02 (Liu X 2023, SCP1950), 06 (Li Y 2023 bioRxiv), 10 (Wang 2025 Sci Rep), 11 (Fan 2023), 12 (Xia 2025), 14 (Zhang 2023), 17 (Wang 2024 TRM), 18 (Wang 2025 J Cancer).
- New, each after reading the full text: 21 Dai 2024, 22 Lei 2026, 23 Lin 2024, 24 Kim 2022, 25 Chen W 2025 (esophageal).
- Card numbers were kept because config/marker_genes.yaml cites cards 01, 03, 04, 05, 08, 09, 15, 16, 20 by number.

Corrections applied:
- Card 09 named PMC9780385, which is the metastasis paper. Commun Biol is PMC9649750. The section "Update 2026-11-26: remaining results read in full" described the metastasis paper (P-LN, N-LN, 13,904 NK/T, 3,418 macrophages, 685 CAFs; terms found only in PMC9780385.txt). I moved that section to card 01. Its tool name "CellPhoneDB" is in neither text, so I replaced it.
- Swapped file names: cards 01 and 16 now name their local text files. lihua2022_fimmu_metastasis.pdftxt holds the premalignant paper (897366). I kept the file names because dataset_paper_methods.md cites line numbers in them.
- Card 04: the CNV settings come from supplement p.26 (quoted, not re-checked; the supplement is not in the repo). "window size of 101 genes" is NOT in PMC10040725.txt (grep 'window', '101 genes'). dataset_paper_methods.md cites PMC10040725.txt:17 for it, and that citation is wrong.
- Cards 00 and 08: Qu's "CNV correlation > 0.5" is undefined in the paper. The reading "cell profile vs tumour mean" was an earlier agent's. Qu's 17 samples = GSE197461 (8) + GSE208653 (9).
- Card 00: item 3 (SCP1950) removed. The clause on Fan meta-programs was removed from Bug 6.

## Findings while reading (for the caller)
- Qu 2023 cites the GSE197461 samples to Qiu J, Qu X et al. Adv Sci 2023;10(10):e2204951 (its ref 14). This may be the primary GSE197461 paper. It is not in the kept set and I did not read it.
- Sandoval 2026 Table 1: 10 pre-RT, 4 on-RT#1, 4 on-RT#2. metadata/samples.tsv: 9 preRT, 4 onRT1, 5 onRT2. CE321 has only an onRT2 sample.
- Dai 2024 states the 10x 3' kit. samples.tsv says 10x_unspecified for GSE236738.
- sources.tsv says Guo's methods are missing. They are in the supplement.
- Lin 2024 does not mention treatment. The GEO record for GSE171894 says the donors were CCRT patients.
- Chen W 2025 is esophageal: "cervical" occurs 0 times in its text.

## Local files moved to trash/literature_cleanup_2026-12-09/ (by subfolder)
- pdfs/: han2024_reprodsci, li2023_biorxiv_hpv_GSE168652, openevidence_metastatic_atlas, yuan2025_fimmu, zhang2023_ebiom_supp_mmc1 (.pdf)
- pdfs2/: all 5 (cnmf_kotliar2019, hlca_sikkema2023, scarches_lotfollahi2022, scib_luecken2022, wang2025_scirep)
- notes/: cnmf_kotliar2019.pdftxt, han.txt, han2024_reprodsci.pdftxt, han2024_TableS1_samples.tsv (tracked), hlca_sikkema2023.pdftxt, jcancer.html, jcancer2025_S1.txt, li2023_biorxiv_hpv_GSE168652.pdftxt, openevidence_metastatic.txt, PMC11916872 (Zhou 2025, GSE171894 re-analysis), PMC12120119 (Xia), PMC12328340 (Li 2025 TSPAN1), PMC12508775 (Yuan), PMC12748429 (Zhuang 2025, GSE236738 re-analysis), PMC8479118 (Squair), PMC8616929 (scCODA) (.txt), scarches/scib/wang2025_scirep/yuan2025_fimmu .pdftxt, zhang2023_supp.pdftxt
- xml/: han.xml, PMC11916872, PMC12328340, PMC12508775, PMC12748429 (.xml)
- xml2/: all 11 files including index.json
- supp/: han2024/, jcancer2025_S1.pdf
- figures/: han2024/, li2023biorxiv/, yuan2025/
- screenshots/: SCP1950.png, GSE308792.png (tracked); screenshots_crop/: the same two crops
- access/: GSE308792.geo.txt (tracked; Yuan 2025 dataset)
- report_old/: the previous docs/report/literature_report.tex and docs/report/pdf/literature_report.pdf
- Kept on purpose: access/PRJCA026222.html and the portals.tsv rows, because Lei 2026 names PRJCA026222 as the deposit of its normal NC4. portals.tsv is unchanged. It still lists GSE308792 and SCP1950.
- Added: notes/*.pdftxt for Dai, Lei, Lin, Kim, Chen W, Li 2023 JMV, the letter and Qu. notes/PMC13007708.txt is Sandoval, from NCBI BioC. All of these are gitignored.

## Other files
- metadata/references.bib was empty. It now holds 17 entries, one per kept paper. It had no tool entries and no entries of disregarded papers.
- docs/literature/latex/: not changed. atlas_review.tex includes figures and screenshots that are now in the trash (figures/han2024, li2023biorxiv, yuan2025; screenshots/crop/GSE308792.png and SCP1950.png), so it will not rebuild as it is.
- These tracked metadata files of disregarded papers are outside my scope and were not touched: metadata/stage_table_wang2025_jcancer.tsv and metadata/zhang2023_patients_TableS1.tsv.
- I used TRASH_DIR to send files to the repo trash, because the `trash` helper would otherwise append "trash/" to .gitignore. The existing line "trash/*" does not match its check.

## Review
docs/report/literature_report.tex (gitignored), PDF docs/report/pdf/literature_report.pdf, 9 pages. It was built with tectonic in the scratchpad under the same relative layout, because the .tex reads ../../metadata/references.bib. I looked at all 9 pages after the last build.
