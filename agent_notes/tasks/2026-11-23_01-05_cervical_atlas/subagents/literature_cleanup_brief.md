# Brief: literature set reduced to dataset papers + the user's additions; literature review rewritten

Repo: `/Users/sev_rz/Desktop/zhao lab/cervical-cancer-atlas` (quote the path; it has a space), branch `task/cervical_atlas`. PDF folder: `/Users/sev_rz/Desktop/zhao lab/papers_atlas/` (already reorganized by me, 16 PDFs; do not change it).

## User rule (2026-12-09 21:50)
Keep only (a) the papers of the datasets the atlas uses, including Chen 2025 which combines S-BSST1035 and GSE197461, and both Fudan duplicates-deposit papers (Commun Biol 2022 and the Cancer Commun 2023 letter, user said keep both), and (b) the papers the user added today. Every other paper is disregarded. The GitHub repo is organized the same way, and the literature review is redone so that it contains only these papers.

## The kept set (16 PDFs in papers_atlas + 1 card without PDF)
Dataset papers:
- E-MTAB-12305: `Li_Hua_2022_FrontImmunol_metastasis_E-MTAB-12305.pdf`, `Li_Hua_2022_FrontImmunol_premalignant_E-MTAB-12305.pdf`; same patients via duplicate deposits: `Li_Hua_2022_CommunBiol_E-MTAB-11948.pdf`, `Li_Hua_2023_CancerCommun_letter.pdf`.
- S-BSST1035: `Li_2023_JMedVirol_S-BSST1035.pdf`. GSE197461: `Qu_2023_CancerCommun_GSE197461.pdf`. Both combined: `Chen_2025_WorldJSurgOncol_S-BSST1035_GSE197461.pdf`.
- GSE168652: `Li_Hua_2021_MolTherNucleicAcids_GSE168652.pdf`. GSE208653: `Guo_2023_ClinTranslMed_GSE208653.pdf`. PRJCA008573: `Liu_2023_SciAdv_PRJCA008573.pdf`.
- GSE236738: `Dai_2024_CellRepMed_GSE236738.pdf` (NEW, added today; this is the dataset's own paper).
- GSE297041: Sandoval 2026 Cancer Res: dataset paper, card 15 exists, NO PDF in the folder. Keep the card, mark it "full text not available", and list it as a PDF the user must provide.
Added by the user today (not atlas datasets):
- `Cao_2023_EMBOJ_HRA001742.pdf` (card 13 exists), `Lei_2026_JMedVirol_PRJCA059199.pdf`, `Lin_2024_FrontImmunol_GSE171894.pdf`, `Kim_2022_JGynecolOncol_GSE168009.pdf` (bulk, chemoradiotherapy signature), `ChenW_2025_FrontImmunol_ESCC_GSE145370.pdf` (esophageal squamous cell carcinoma, NOT cervical: keep, say so plainly, the user may have meant another paper).
Disregarded (already moved out of papers_atlas): Fan 2023, Liu X 2023 (SCP1950), Xia 2025, scIB (Luecken 2022); also every other paper that is neither a dataset paper nor added today (for example Wang 2025 Sci Rep, Wang 2025 J Cancer, Wang 2024 TRM, Zhang 2023, Han 2024, Li 2023 bioRxiv HPV, Yuan 2025, cNMF, HLCA, scArches).

## Do
1. Invoke the `writing` skill (public register for the review) and the `latex-report` skill before writing the review.
2. Cards (`docs/literature/cards/`, committed): keep the cards of kept papers; move cards of disregarded papers to the repo trash with `trash <path>` (never rm). Write new cards, in the format of the existing ones, for Dai 2024, Lei 2026, Lin 2024, Kim 2022, Chen W 2025, after reading each full text (`pdftotext` on the PDF in papers_atlas; put the extracted text in `docs/literature/notes/` as `<name>.pdftxt`, which is gitignored). In kept cards, fix the errors listed in `agent_notes/tasks/2026-11-23_01-05_cervical_atlas/subagents/dataset_paper_methods.md`, section "Corrections to the cards and the brief" (card 09 PMC mix-up, swapped text file names, Guo CNV settings in the supplement, card 00 item 7 reading of Qu). Update or trash `00_TODO_bugs_found_while_reading.md` so it refers only to kept papers.
3. Local-only literature files (gitignored: `docs/literature/pdfs/`, `pdfs2/`, `notes/` text, `xml/`, `xml2/`, `supp/`, `figures/`, `screenshots/`, `access/`): move the files of disregarded papers to the repo trash; keep those of kept papers. List what you moved.
4. `metadata/references.bib`: add entries for kept papers that lack one (metadata from the PDF first page: authors, title, journal, year, DOI); remove entries of disregarded papers ONLY when no file under `docs/report/` cites their key (grep first). Keep software/tool entries.
5. `docs/literature/latex/` (`atlas_pipelines_and_plan.tex`, `atlas_review.tex` and PDFs): do not change; report in your return which disregarded papers each cites, so I can decide.
6. Rewrite `docs/report/literature_report.tex` (local only, gitignored by user rule) so it covers ONLY the kept set. Structure: Summary first (what the papers give the atlas), then one section per atlas dataset (dataset, samples and conditions, chemistry, the paper's QC, integration, malignant-cell call, epithelial clustering, DE, key findings relevant to the atlas), then one short section for the user's other added papers (what each is and its relevance; Chen W 2025 flagged as esophageal). Style rule of the user: master-student voice, third person, short, logical, most important first, "limitation" never "caveat", no claim or number that is not in the paper text. Mark every citation as full text / abstract only / not read; cite a paper as a method source only if its full text was read. Reuse `subagents/dataset_paper_methods.md` (it has quotes with file:line) and the existing cards; verify against the full texts.
7. Build the PDF with tectonic (latex-report skill), render every page to PNG and look at them, fix layout problems, copy the PDF to `docs/report/pdf/literature_report.pdf` (local only, gitignored).
8. Commit on `task/cervical_atlas` the tracked changes (cards, references.bib, trash moves of tracked files): one or two commits, no Claude attribution or Co-Authored-By lines. Do NOT push. Do not touch `scripts/`, `src/`, `config/`, `metadata/samples.tsv`, `metadata/sources.tsv`, `docs/report/atlas_report.tex`, `docs/report/patient_WNX004_report.tex`, or `agent_notes/` except your own log `subagents/literature_cleanup_log.md`.

## Return (at most 30 lines)
Cards kept / trashed / new (names), local files moved, bib changes, commits, the review PDF path and page count, a one-line summary per new paper, the papers in `docs/literature/latex/` that cite disregarded papers, and anything you could not read or verify.
