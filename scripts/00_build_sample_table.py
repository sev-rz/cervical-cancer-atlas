"""Write metadata/samples.tsv: one row per sample actually used in the atlas.

Duplicate depositions are excluded: E-MTAB-11948 (all 6) and S-BSST1035 SCC1-3 are byte-identical to
E-MTAB-12305 T1-T3/N1-N3 (sha256 checked), so E-MTAB-12305 is the master copy.
"""
import csv

COLS = ["sample_id", "dataset", "patient_id", "condition", "histology", "stage", "hpv", "chemistry", "input",
        "site", "treatment", "naive", "is_metastatic_tissue", "patient_nodal_or_distant_status", "loader", "path", "include", "note"]
rows = []


def add(**kw):
    d = dict.fromkeys(COLS, "")
    d.update(site="cervix", treatment="none", naive="yes", is_metastatic_tissue="no",
             patient_nodal_or_distant_status="unknown", input="whole_cell", include="yes")
    d.update(kw)
    rows.append(d)


# --- Fudan (E-MTAB-12305 master copy), processed Cell Ranger 5 matrices
fud = dict(dataset="E-MTAB-12305", chemistry="10x_3prime", loader="mtx_prefix")
for k, cond, hist, pid in [("H1", "HSIL", "", "FUD_H1"), ("H2", "HSIL", "", "FUD_H2")]:
    add(sample_id=f"FUD_{k}", patient_id=pid, condition=cond, path=f"E-MTAB-12305/{k}", **fud)
for i in (1, 2, 3):
    add(sample_id=f"FUD_N{i}", patient_id=f"FUD_P{i}", condition="normal_adjacent", path=f"E-MTAB-12305/N{i}", **fud)
    add(sample_id=f"FUD_T{i}", patient_id=f"FUD_P{i}", condition="tumor", histology="SCC", stage="IB1",
        path=f"E-MTAB-12305/T{i}", **fud)
add(sample_id="FUD_T4", patient_id="FUD_P4", condition="tumor", histology="SCC", path="E-MTAB-12305/T4",
    note="primary tumor of the patient whose metastatic node is FUD_L1", **fud)
add(sample_id="FUD_L1", patient_id="FUD_P4", condition="LN_metastasis", histology="SCC", site="lymph_node",
    is_metastatic_tissue="yes", patient_nodal_or_distant_status="nodal", path="E-MTAB-12305/L1",
    note="only public metastatic tissue sample; n=1", **fud)
# --- Fudan adenocarcinoma (S-BSST1035 AD1-3): barcodes come from the csv header
for i in (1, 2, 3):
    add(sample_id=f"FUD_AD{i}", dataset="S-BSST1035", patient_id=f"FUD_AD{i}", condition="tumor", histology="ADC",
        chemistry="10x_3prime", loader="csv_dense", path=f"S-BSST1035/AD{i}.csv")
# --- GSE168652 (one patient, nested tar.gz)
add(sample_id="G168652_T", dataset="GSE168652", patient_id="G168652_P1", condition="tumor", histology="SCC", hpv="HPV18",
    chemistry="10x_3prime", loader="tar_mtx", path="GSE168652/Tumor")
add(sample_id="G168652_N", dataset="GSE168652", patient_id="G168652_P1", condition="normal_adjacent",
    chemistry="10x_3prime", loader="tar_mtx", path="GSE168652/Normal")
# --- GSE197461 (5' GEX, SCC and adenocarcinoma, GEO-reported HPV)
hp = {"SCC_1": "HPV58", "SCC_2": "HPV16", "SCC_3": "HPV16", "ADC_1": "HPV16", "ADC_2": "HPV18", "ADC_3": "HPV45",
      "ADC_4": "negative", "ADC_5": "negative"}
gsm = {"SCC_1": 37, "SCC_2": 38, "SCC_3": 39, "ADC_1": 40, "ADC_2": 41, "ADC_3": 42, "ADC_4": 43, "ADC_5": 44}
for k, h in hp.items():
    add(sample_id=f"G197461_{k}", dataset="GSE197461", patient_id=f"G197461_{k}", condition="tumor", histology=k[:3],
        hpv=h, chemistry="10x_5prime", loader="mtx_gsm", path=f"GSE197461/GSM59179{gsm[k]}_{k}_",
        note="ADC_5 HPV status inferred from series design (2 non-HPV-associated ADC)" if k == "ADC_5" else "")
# --- GSE208653 (normal -> HPV-infected normal -> HSIL -> cancer)
for k, cond, hist, gid in [("N_HPV_NEG_1", "normal_healthy", "", 80), ("N_HPV_NEG_2", "normal_healthy", "", 81),
                           ("N_1", "HPV_infected_normal", "", 82), ("N_2", "HPV_infected_normal", "", 83),
                           ("HSIL_1", "HSIL", "", 84), ("HSIL_2", "HSIL", "", 85),
                           ("SCC_4", "tumor", "SCC", 86), ("SCC_5", "tumor", "SCC", 87), ("ADC_6", "tumor", "ADC", 88)]:
    add(sample_id=f"G208653_{k}", dataset="GSE208653", patient_id=f"G208653_{k}", condition=cond, histology=hist,
        hpv="negative" if "NEG" in k else "positive", chemistry="10x_unspecified", loader="mtx_gsm_dot",
        path=f"GSE208653/GSM63606{gid}_{k}.")
# --- GSE171894 (BD Rhapsody, dense tables, 4 SCC)
for k, st, hpv in [("HPV+.1", "IIIC1", "positive"), ("HPV+.2", "IIB", "positive"), ("HPV-.1", "IIB", "negative"),
                   ("HPV-.2", "IB2", "negative")]:
    n = {"HPV+.1": 44, "HPV+.2": 45, "HPV-.1": 46, "HPV-.2": 47}[k]
    add(sample_id=f"G171894_{k}", dataset="GSE171894", patient_id=f"G171894_{k}", condition="tumor", histology="SCC",
        stage=st, hpv=hpv, chemistry="BD_Rhapsody", loader="dense_txt", path=f"GSE171894/GSM52365{n}_{k}.txt.gz",
        naive="unclear", patient_nodal_or_distant_status="nodal" if st == "IIIC1" else "no", include="no",
        note="EXCLUDED: only normalized values (non-integer, max 7), raw counts withheld by submitter; BD Rhapsody")
# --- PRJCA008573 (OMIX001005; NC1-3 = files -14/-15/-16, tumors CESC1-8 open since 2026-12-08)
# All 13 samples are FACS-sorted compartments (Liu 2023 Sci Adv PDF p14: CD45+, CD45-CD31+, CD45-EpCAM+, CD45-EpCAM-CD31-),
# so input = FACS_sorted keeps every one of them out of the composition analyses.
for k, cond in [("NC1", "normal_healthy"), ("NC2", "normal_healthy"), ("NC3", "normal_healthy"),
                ("CIN1", "CIN"), ("CIN2", "CIN")]:
    add(sample_id=f"PRJCA008573_{k}", dataset="PRJCA008573", patient_id=f"PRJCA008573_{k}", condition=cond,
        chemistry="10x_3prime_v3", input="FACS_sorted", loader="count_tar", path=f"PRJCA008573/{k}",
        note="normal ectocervix from patients with endometrial cancer" if k.startswith("NC") else "")
# Stage is the Liu 2023 group only (CESC1-3 early, CESC4-8 advanced); per-sample stages exist only in Han 2024.
for i in range(1, 9):
    add(sample_id=f"PRJCA008573_CESC{i}", dataset="PRJCA008573", patient_id=f"PRJCA008573_CESC{i}", condition="tumor",
        stage="IB2 (early group)" if i <= 3 else "IIB-IIIC (advanced group)", chemistry="10x_3prime_v3", input="FACS_sorted",
        loader="count_tar", path=f"PRJCA008573/CESC{i}")

# Treated samples get condition "tumor_treated", so every "tumor" selection downstream stays treatment-naive.
# --- GSE236738 (3 patients before = TN and after concurrent chemoradiotherapy = CCRT; GEO titles "PatientN,TN|CCRT")
for gid, name, pat, tp in [(77, "FXW", 1, "TN"), (78, "FXW2", 1, "CCRT"), (79, "SBJ", 2, "TN"), (80, "SBJ2", 2, "CCRT"),
                           (81, "WGX", 3, "TN"), (82, "WGX2", 3, "CCRT")]:
    treated = tp == "CCRT"
    add(sample_id=f"G236738_P{pat}_{tp}", dataset="GSE236738", patient_id=f"G236738_P{pat}", condition="tumor_treated" if treated else "tumor",
        chemistry="10x_unspecified", loader="mtx_gsm_dot", path=f"GSE236738/GSM75747{gid}_{name}.",
        treatment="CCRT" if treated else "none", naive="no" if treated else "yes",
        note="after concurrent chemoradiotherapy: exclude from untreated comparisons" if treated else "before CCRT (treatment-naive)")

# --- GSE297041 (Sandoval 2026): 10 patients, primary tumor before (preRT) and during chemoradiation (onRT1 = week 1-2,
# onRT2 = week 2-3); one Seurat object, authors' doublets removed; time point and patient from its metadata (sampleID_v2,
# category, caseID), matching the GEO sample titles
tp = {"1": "preRT", "2": "onRT1", "3": "onRT2"}
for s in ["CE321_3", "CE322_1", "CE322_2", "CE322_3", "CE323_1", "CE323_2", "CE323_3", "CE324_1", "CE325_1", "CE326_1",
          "CE326_2", "CE326_3", "CE327_1", "CE330_1", "CE331_1", "CE331_2", "CE331_3", "CE332_1"]:
    case, t = s.split("_"); t = tp[t]; treated = t != "preRT"
    add(sample_id=f"G297041_{case}_{t}", dataset="GSE297041", patient_id=f"G297041_{case}", condition="tumor_treated" if treated else "tumor",
        chemistry="10x_unspecified", loader="h5ad_subset", path=f"GSE297041/{s}",
        treatment=f"CRT_{t}" if treated else "none", naive="no" if treated else "yes",
        note="during chemoradiation: exclude from untreated comparisons" if treated else "before chemoradiation (treatment-naive)")

# --- lab patient (Zhao lab, BD Rhapsody WTA; restricted lab-internal data, see sources.tsv): its own batch in every step.
# Diagnosis, tissue and enrichment are unknown, so condition = unknown keeps it out of every test.
add(sample_id="LAB_WNX_004_CTL_2", dataset="LAB_WNX004", patient_id="LAB_WNX_004", condition="unknown",
    chemistry="BD_Rhapsody_WTA", site="unknown", treatment="unknown", naive="unknown", is_metastatic_tissue="unknown",
    loader="mex_zip", path="lab_patient/WNX_004_CTL_2/WNX_004_CTL_2_RSEC_MolsPerCell_MEX.zip",
    note="lab patient; restricted, stays on the cluster")

with open("metadata/samples.tsv", "w", newline="") as f:
    w = csv.DictWriter(f, COLS, delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
print(len(rows), "samples")
