# OMIX001005 (Liu 2023 Sci Adv, PRJCA008573): all 13 samples are open since 2026-12-08

Checked 2026-12-09 from the Mac. The FTP folder `ftp://download.cncb.ac.cn/OMIX/OMIX001005/` holds 16 archives, all dated 2026-12-08. On 2026-11-22 the 8 tumor files returned 404. The release page still links the dead `-NN.tar` names, and the working files are `OMIX001005-20-NN.count.tar.gz`.

## Verified
- All 16 local sizes equal the FTP listing, and `gzip -t` passes (`omix001005_inventory.tsv`, md5 there). OMIX publishes no md5.
- Each archive holds one dense tab-separated table `<name>.count.txt` with gene symbols and integer counts.
- I recounted the cells of the 13 `-20` files with `tar -xOzf | wc -l` (sum 81,500) and the header width of `-14/-15/-16`.

| File | Sample | Cells | Genes | Stage (Han 2024 Table S1) |
|---|---|---|---|---|
| -20-09 | CESC1-Early1 | 8,124 | 22,881 | IB2 |
| -20-08 | CESC2-Early2 | 10,152 | 22,881 | IB2 |
| -20-07 | CESC3-Early3 | 7,323 | 22,881 | IB2 |
| -20-13 | CESC4-Adv1 | 3,889 | 22,881 | IIIB |
| -20-02 | CESC5-Adv2 | 1,763 | 22,881 | IIIB |
| -20-12 | CESC6-Adv3 | 10,723 | 22,881 | IIB |
| -20-06 | CESC7-Adv4 | 5,680 | 22,881 | IIIC |
| -20-04 | CESC8-Adv5 | 4,779 | 22,881 | IIIC |
| -20-10 | CIN2 | 7,410 | 22,881 | |
| -20-11 | CIN1 | 5,983 | 22,881 | |
| -14 / -15 / -16 | NC1 / NC2 / NC3, set B (in the atlas) | 7,850 / 7,992 / 9,316 | 28,167 | |
| -20-01 / -20-05 / -20-03 | NC1 / NC2 / NC3, set A | 4,938 / 3,089 / 7,647 | 22,881 | |

The 8 tumors hold 52,433 cells before our QC. Mapping source: the release page gives -14/-15/-16 and -20-10/-11 by name, and the CESC files by File ID with matching MiB sizes and tar member names. Set A is not on the release page, so its NC names come only from the tar member names. Stage and HPV16 per tumor come from Han 2024 Table S1 (`docs/literature/notes/han2024_TableS1_samples.tsv`), a secondary source. Liu 2023 gives only early = IB2 and advanced = IIB-IIIC.

## Problems
1. Two different NC1-3 sets. Set B (-14/-15/-16) has tar members dated 2022-11-15, 28,167 genes and genes in rows. Set A (-20-01/-05/-03) has members dated 2021-08-19, the same date and the same 22,881-gene list as the CIN and CESC files. Same-name pairs share 12-15 barcodes after the prefix is stripped, the background level (maximum over all 120 file pairs is 35). So A and B are different libraries. Which set Liu 2023 used, and whether they come from the same donors, is not known. Unverified hint: the STTT 2023 paper of the same group (PMC9884664) is listed on the OMIX page and sequenced adjacent normal tissue from 2 CIN patients.
2. `config/params.yaml` `max_umi: 50000` removes 2,556 of the 52,433 tumor cells (4.9%), and 647 of 4,779 (13.5%) in CESC8-Adv5. Maximum UMI per cell is 175,002. Recounted from the agent's per-cell tables, not from the raw files.
3. None of the files is the authors' final cell set. Their stated filter (genes 501-6000, mito <= 20%, UMI >= 2001) does not reproduce 76,911 cells with set A (70,445) or set B (76,698). The `-20` files reach 7,085-7,498 genes per cell.
4. The old note "PRJCA008573 NC3 median mito 0" came from the truncated extraction. The current -16 file gives a median mito fraction of 0.0415.
5. Every barcode carries an author prefix (for example `XY1_XY1_XY1_`).

## Loader
`src/cervatlas/io.py` (`count_tar`) loads the new files unchanged (tested on CESC5, CESC6 and NC1 copies). Needed: CESC1-8 rows in `scripts/00_build_sample_table.py` (condition tumor, histology SCC, chemistry 10x_3prime_v3, loader count_tar, path `PRJCA008573/CESCn`), then regenerate `metadata/samples.tsv`. If set A is ever added, its keys must not start with `NC1_`/`NC2_`/`NC3_`, because the loader takes the first glob match.

## Cluster download (not run; bash)
```bash
R=/l/users/sevinch.zoda/schub/projects/cervical-atlas/data/raw/PRJCA008573
U=ftp://download.cncb.ac.cn/OMIX/OMIX001005
mkdir -p "$R" && cd "$R" && ls -l
for p in CESC1:20-09 CESC2:20-08 CESC3:20-07 CESC4:20-13 CESC5:20-02 CESC6:20-12 CESC7:20-06 CESC8:20-04; do
  s=${p%%:*}; id=${p##*:}
  curl -sS --retry 5 --retry-delay 5 -C - -o "${s}_OMIX001005-${id}.count.tar.gz" "$U/OMIX001005-${id}.count.tar.gz"
done
md5sum -c <<'EOF'
fee38e4791005cd5a54099a713a07e8d  CESC1_OMIX001005-20-09.count.tar.gz
3e881d179cc651d57a636d132e130ff3  CESC2_OMIX001005-20-08.count.tar.gz
64f555aa60e7349796949b6f30d38776  CESC3_OMIX001005-20-07.count.tar.gz
fcd14ea6769b4c4e3871ca61bf4d2fbe  CESC4_OMIX001005-20-13.count.tar.gz
b4e7c90bbaa789267e10f387b5064fba  CESC5_OMIX001005-20-02.count.tar.gz
a84f21b9a33a3f482d505bd598acbe28  CESC6_OMIX001005-20-12.count.tar.gz
bf37c6027bfa9354dd0b0ad361f24e5e  CESC7_OMIX001005-20-06.count.tar.gz
abb386c5962503433bec888a314058e1  CESC8_OMIX001005-20-04.count.tar.gz
EOF
```
The md5 values are from my Mac download, not from the publisher.

## User decisions 2026-12-09
Add CESC1-8. Keep NC set B and ask the authors. Keep the high-UMI tumor cells, because the user changes `max_umi` later. Use the Liu 2023 stage groups only.

## Draft email to the authors (for the user to send)
> Subject: OMIX001005 normal samples NC1-3: which files belong to Liu et al. Sci Adv 2023?
>
> Dear authors, thank you for sharing OMIX001005. The FTP folder holds two versions of NC1-NC3: OMIX001005-14/-15/-16 (dated November 2022, 28,167 genes) and OMIX001005-20-01/-05/-03 (dated August 2021, 22,881 genes, the same gene list as the CIN and CESC files). The two versions share no cells. Could you tell us which version was used in the Sci Adv 2023 paper, and whether both come from the same three donors? Thank you.
