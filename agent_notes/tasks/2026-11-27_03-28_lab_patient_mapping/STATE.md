# STATE — 2026-11-27_03-28_lab_patient_mapping
Status: DONE (report built and committed 2026-11-27 ~04:15). See REPORT.md.
Key docs: PLAN.md (this folder).
Local staged upload: /private/tmp/claude-501/-Users-sev-rz-Desktop-zhao-lab-cervical-cancer-atlas/547d58a3-51c7-4557-8d8c-89c545507874/scratchpad/patient_upload/WNX_004_CTL_2/
Cluster target: /l/users/sevinch.zoda/schub/projects/cervical-atlas/data/raw/lab_patient/WNX_004_CTL_2/
Next: load + QC -> map (src/cervatlas/mapping.map_query) -> kNN/OOD -> inferCNV on epithelium -> programs -> report.
- 2026-11-27 03:50: scripts/23_lab_patient.py written (repo) and installed on cluster code/scripts (sha256 994a5c6b..., cell c0427). Run as GPU job like c0416: PY=/l/users/sevinch.zoda/schub/envs/cervical-atlas/20261122-234412/venv/bin/python, cd code, log to logs/patient/23.log.
- Waiting for the user to upload the 3 files to data/raw/lab_patient/WNX_004_CTL_2/ (not there at c0427).
- 04:20 step 23 done (job 333488, cell c0432); checks c0439 (base rates, QC losses, epithelial markers, CNV by chromosome), c0442/c0443 (SPP1 ambient + levels), c0440 (CNV calibration with myeloid-only reference).

## Assumptions (made off-hours; user asleep from ~04:20 Dubai)
- Report states what the sample RESEMBLES; diagnosis/tissue/enrichment remain unknown and are not asserted.
- CNV call judged against a reference-matched calibration (myeloid-only reference on atlas normals), since the patient's reference is ~91% myeloid.
- SPP1 "fraction positive" is not used as evidence (ambient RNA saturates it); within-sample levels are used instead.
- Report built locally with tectonic, committed to task/cervical_atlas with no attribution lines (CLAUDE.md), pushed; PR #3 not merged.
