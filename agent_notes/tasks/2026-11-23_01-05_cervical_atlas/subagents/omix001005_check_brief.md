# Brief: inventory of OMIX001005 (Liu et al. Sci Adv 2023, PRJCA008573)

## Goal
Find out whether the full open file set of OMIX001005 is now downloadable and complete,
which file is which sample, and what each file contains. Report facts with evidence.

## What is known
- Study: Liu C et al. Sci Adv 2023 (PMC9882988). 13 samples from Shandong: 3 normal ectocervix
  (NC1-3, taken from endometrial-cancer patients), 2 CIN (CIN1-2), 8 CESC (3 early FIGO IB2,
  5 advanced IIB-IIIC). 10x 3' v3, Cell Ranger v4. Cells were FACS-sorted into immune,
  endothelial, epithelial and fibroblast fractions before sequencing. Paper total after the
  authors' QC: 76,911 cells.
- 2026-11-22: only these downloaded: OMIX001005-14/-15/-16.tar.gz = NC1-3 and
  OMIX001005-20-10/-20-11.count.tar.gz = CIN2/CIN1. The CESC files were listed on the web page
  but returned 404.
- Earlier problems: NC3 was once loaded from a truncated extraction (fixed). The CIN tables
  store cells in rows (the repo loader auto-detects orientation).
- 2026-12-09 03:15 Dubai: `curl ftp://download.cncb.ac.cn/OMIX/OMIX001005/` lists 16 files,
  all dated Dec 08 08:59:

```
16117749 OMIX001005-14.tar.gz
22729748 OMIX001005-15.tar.gz
23112685 OMIX001005-16.tar.gz
18277746 OMIX001005-20-01.count.tar.gz
 9406172 OMIX001005-20-02.count.tar.gz
27872343 OMIX001005-20-03.count.tar.gz
16731327 OMIX001005-20-04.count.tar.gz
10313311 OMIX001005-20-05.count.tar.gz
23535143 OMIX001005-20-06.count.tar.gz
32133726 OMIX001005-20-07.count.tar.gz
48232555 OMIX001005-20-08.count.tar.gz
30193181 OMIX001005-20-09.count.tar.gz
32787326 OMIX001005-20-10.count.tar.gz
25790230 OMIX001005-20-11.count.tar.gz
44386170 OMIX001005-20-12.count.tar.gz
17801211 OMIX001005-20-13.count.tar.gz
```

## Tasks
1. Map every file to its sample name. Use the OMIX release page
   https://ngdc.cncb.ac.cn/omix/release/OMIX001005 and any file list, metadata sheet or API it
   links. Quote the source of each mapping. If no source gives a mapping, say so and infer it
   only from file contents, marked as inferred.
2. Download all 16 files into
   `/private/tmp/claude-501/-Users-sev-rz-Desktop-zhao-lab-cervical-cancer-atlas/e709aab6-6f2c-4110-b5dc-73ad369c5fe7/scratchpad/omix001005/`
   (curl with retries and resume). Check byte sizes against the listing above, run `gzip -t`,
   and list each archive. Verify md5 sums if OMIX publishes them.
3. For each sample: file format (10x mtx triplet, csv/tsv table, other), orientation,
   number of cells (barcodes), number of genes, gene identifier type, whether values are
   integers, total counts, and whether the cells look filtered or are all raw barcodes.
4. Check whether any -20-xx file duplicates NC1-3 (-14/-15/-16), by cell counts and barcodes.
5. Compare the summed cell count with the paper's 76,911 (post-QC, so raw sums should be at
   least that).
6. Read how the repo loads PRJCA008573 (`src/cervatlas/`, `metadata/samples.tsv`,
   `config/params.yaml`) and say what a loader change would need for the new files. Do not
   edit any repo file.
7. Write exact cluster download commands (do not run them) that put the files under
   `/l/users/sevinch.zoda/schub/projects/cervical-atlas/data/raw/` in the same layout the repo
   expects for PRJCA008573 (find that layout in the code or notes; if not found, say so).

## Rules
- Open data only. Download nothing except the 16 files above.
- Do not edit repo files. Write your table to
  `.../scratchpad/omix001005/inventory.tsv` (same scratchpad path as above).
- Return: the per-file table (file, sample, format, cells, genes, integer yes/no, status),
  every problem found, the mapping source, and the cluster commands. Raw facts, no summary prose.
