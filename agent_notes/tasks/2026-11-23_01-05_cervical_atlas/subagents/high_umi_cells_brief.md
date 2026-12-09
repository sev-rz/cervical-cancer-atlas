# Brief: what are the high-UMI cells of PRJCA008573 CESC1-8?

## Question
The atlas QC cap `max_umi: 50000` removes 2,556 of the 52,433 cells of CESC1-8 (4.9%; 647 of 4,779 in CESC8).
The user considers dropping the cap. Are the cells above 50,000 UMIs mostly real single cells (tumor, cycling,
plasma, macrophage) or mostly doublets (two lineages in one barcode)?

## Data (open, already downloaded; read-only)
- Archives: `/private/tmp/claude-501/-Users-sev-rz-Desktop-zhao-lab-cervical-cancer-atlas/e709aab6-6f2c-4110-b5dc-73ad369c5fe7/scratchpad/omix001005/OMIX001005-20-NN.count.tar.gz`
  Tumors: CESC1 = -20-09, CESC2 = -20-08, CESC3 = -20-07, CESC4 = -20-13, CESC5 = -20-02, CESC6 = -20-12,
  CESC7 = -20-06, CESC8 = -20-04. Each holds one dense tab-separated table `<name>.count.txt`, cells in rows,
  22,881 gene symbols, integer counts. `src/cervatlas/io.py` (`count_tar` loader) reads them; a previous agent
  ran it on the Mac (peak RSS 3.75 GB for the largest file). Find the Python environment that works on this Mac
  (try the repo's pixi env first); never install into system Python. Run Python that reads the files with `-I`
  or from a directory outside the data folder.
- Lineage marker panels: `/Users/sev_rz/Desktop/zhao lab/cervical-cancer-atlas/config/marker_genes.yaml`.

## Do
1. Per tumor, split cells into UMI <= 50,000 and UMI > 50,000. Also report a 100,000 split.
2. Normalize each cell to 10,000 counts and log1p. Score each lineage panel per cell (mean of its markers).
   Call a panel "present" when the score exceeds the 95th percentile of that panel's score in the cells whose top
   panel is a different lineage (state the exact rule you use). Assign each cell its top lineage.
3. For each group (<= 50k, > 50k, > 100k) report: number of cells; lineage composition (%); fraction with two or
   more lineages present (doublet-like), with epithelial + immune called out; median genes per cell; fraction
   with MKI67 or TOP2A > 0.
4. If a `scrublet` package is importable in that environment, also run Scrublet per tumor (expected rate 0.06,
   seed 0) and report the predicted-doublet rate in each group. If it is not importable, say so; do not install.

## Rules
- Do not edit repo files. Write outputs to
  `/private/tmp/claude-501/-Users-sev-rz-Desktop-zhao-lab-cervical-cancer-atlas/e709aab6-6f2c-4110-b5dc-73ad369c5fe7/scratchpad/high_umi/`
  (scripts in a separate `high_umi_scripts/` folder next to it). Remove any extracted tables you create when done.
- Return: a table per group (pooled over the 8 tumors) and per tumor for the > 50k group, the exact rules used,
  the environment used, and every caveat. Raw facts, no summary prose.
