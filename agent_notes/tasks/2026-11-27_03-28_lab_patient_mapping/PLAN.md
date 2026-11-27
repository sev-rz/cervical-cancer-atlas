# Task: map the lab's patient WNX_004_CTL_2 onto the cervical atlas (PI priority 4)

## Intake (2026-11-27, answers from the user)
- Data: BD Rhapsody WTA, pipeline v2.3, GRCh38 Gencode v44; local folder `/Users/sev_rz/Desktop/zhao lab/ZY-BD-XR20260325ZY-WTA-Cellranger/`. Filtered RSEC MEX = 7,510 putative cells.
- Data move: user approved copying the filtered MEX (matrix only) to the cluster project `data/raw/lab_patient/WNX_004_CTL_2/`. Never into git.
- Sample identity: UNKNOWN (tissue, diagnosis, HPV, treatment). Do not assert; let the atlas say what it resembles.
- Enrichment/sorting: UNKNOWN. Report composition with a warning.
- Report: separate PDF in `docs/report/pdf/`, aggregates only (no cell-level tables), committed to task/cervical_atlas.

## What the report must answer
1. QC of the sample next to atlas samples (genes, UMIs, mito %), with the same thresholds.
2. Where it sits: scArches mapping onto the saved scANVI reference (`data/processed/models/scanvi`); lineage predictions, uncertainty and the distance-based out-of-distribution score (step 21 method).
3. Nearest atlas samples/conditions (kNN in latent space), composition vs atlas samples.
4. Epithelial cells (if any): inferCNV burden against the atlas normal reference -> malignant-like or not; programs (ours and Fan) on malignant-like cells.
5. Myeloid cells (dominant): SPP1+ macrophage state vs atlas myeloid cells.

## Caveats known up front
- Platform: no BD Rhapsody sample in the atlas (all 10x) -> platform batch confounded with patient.
- BD immune classifier calls 94% classical monocytes, but it cannot call non-immune cells.
