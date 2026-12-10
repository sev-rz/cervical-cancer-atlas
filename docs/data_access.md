# Data access notes

Verified 2026-11-21 against the portals themselves. Full table: `metadata/sources.tsv`.
Screenshots: `docs/literature/screenshots/` (GEO, BioStudies, Single Cell Portal).
Machine-readable portal metadata: `docs/literature/access/` (GEO headers, GSA page text) and
`docs/literature/notes/sdrf_*.txt` (ArrayExpress sample sheets). Literature review: `docs/literature/literature_review.pdf`.

## Catalog corrections
- GSE168009 is **bulk** RNA-seq; the 4-sample CCRT single-cell set is GSE171894 (raw reads withheld).
- GSE208653 is normal -> HPV -> precancer -> cancer scRNA (9 samples), not chemoradiotherapy.
- GSE197461 includes adenocarcinoma. The metastasis dataset is E-MTAB-12305 (not in the original catalog).

- HRA001742 is **Cao et al. 2023** (EMBO J), which Han 2024 used as its validation set; 10x 5' v1.1, unsorted.
- PRJCA059199 (Lei 2026) is FACS-sorted T cells only; its 4 normals duplicate PRJCA008573/PRJCA026222 samples.

- HRA007492 (Wang et al. J Cancer 2025) probably adds 5 primary tumors (CC7-CC11, FIGO IIA2-IVB, incl. 1 adenocarcinoma) to the 6 Cao tumors; no normals. Stage table: `metadata/stage_table_wang2025_jcancer.tsv`. In that paper "metastatic" means the *primary tumor of a patient with FIGO IIIC-IV disease*, not metastatic tissue.

## Access by repository
| Repository | Entry URL pattern | Notes |
|---|---|---|
| GEO | https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSEnnnnnn | machine-readable: add `&targ=self&form=text&view=brief` |
| ArrayExpress / BioStudies | https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-nnnnn | SDRF: https://www.ebi.ac.uk/biostudies/files/E-MTAB-nnnnn/E-MTAB-nnnnn.sdrf.txt; E-MTAB sets list processed data only |
| GSA BioProject | https://ngdc.cncb.ac.cn/bioproject/browse/PRJCAnnnnnn | renders for curl, not headless Chrome |
| GSA-Human | https://ngdc.cncb.ac.cn/gsa-human/browse/HRAnnnnnn | security check; access application likely required (HRA001742, HRA007492) |
| Single Cell Portal | https://singlecell.broadinstitute.org/single_cell/study/SCPnnnn | download needs sign-in |

## Still needed from you
- GSA-Human access for HRA001742 / HRA007492.
