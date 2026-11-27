# REPORT — lab patient WNX_004_CTL_2 on the atlas (2026-11-27)
Deliverable: /Users/sev_rz/Desktop/zhao lab/cervical-cancer-atlas/docs/report/pdf/patient_WNX004_report.pdf (source docs/report/patient_WNX004_report.tex; built by scripts/build_reports.sh from figures in ~/Desktop/cervical_report_new/patient_WNX004/).
Code: scripts/23_lab_patient.py (cluster job 333488, cell c0432); checks c0439, c0440, c0442-c0443, c0445, c0446.

Key numbers: 7,510 -> 5,592 cells (1,910 removed for mito >15%); myeloid 88.4%, fibroblast 5.9%, epithelial 2.7% (152), T/NK 2.1%, B 0.9%.
Distance: 31.7% of cells beyond atlas 95th pct (epithelial 100%, fibroblast 95%). Nearest atlas cells 87.7% tumor; every lineage above base rate (fibroblast 97% vs 37%); epithelial 18.8% lymph-node neighbours vs 1.3% base rate.
Epithelium: KRT5/6A/17 and CDKN2A high; 147/152 malignant-like at the atlas threshold; 95.4% above a myeloid-reference-matched threshold (0.0136); clonal arms: 7p gain 91%, 2q loss 78%, 3q gain 54% + 3p loss 57%, 18 gain, 5q loss (matches Li 2022 Commun Biol except 13).
Programs: MP10 / Fan MP1 (quality programs) only. SPP1: ambient saturates detection (T/NK 95% positive); myeloid level 150 CP10k, highest of 41 samples.
Not verified: tissue/diagnosis/HPV/sorting of the sample (unknown); no ambient correction; platform effect not separable.
