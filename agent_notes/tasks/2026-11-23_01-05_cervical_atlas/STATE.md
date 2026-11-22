# STATE: 2026-11-23_01-05_cervical_atlas

Status: planning. Waiting for the user to approve PLAN.md (4 decisions). No build step has started.

## Key docs
- agent_notes/tasks/2026-11-23_01-05_cervical_atlas/PLAN.md
- metadata/sources.tsv (datasets, access, duplicates)
- docs/literature/latex/atlas_pipelines_and_plan.pdf (pipelines of papers, plan)
- config/reference_programs/fan2023_nmf_mp.csv

## Environment
- Cluster project: cervical-atlas (sc-hub). Data root /l/users/sevinch.zoda/schub/projects/cervical-atlas/data/raw/
- Cluster packages installed and verified (scanpy 1.12.4, scvi-tools 1.5.1, scib-metrics, harmonypy, scanorama, scrublet, bbknn, celltypist, decoupler, pydeseq2, pertpy, infercnvpy, cnmf). No GPU in workbench (CPU node); GPU jobs via `%%slurm --partition gpu --gpus 1`.
- Slots: 2 ws-ia (magic-shell + workbench); `stop("workbench")` frees one.

## Running jobs
- Slurm 315806 (gpu partition): downloading GSE297041 (3.3 GB .rds) and GSE236738 (RAW.tar).

## Next steps
1. Wait for user approval of PLAN.md.
2. Create branch task/cervical_atlas; build samples.tsv.
3. Package src/cervatlas + notebooks 01-03 (load/QC).

## Pending / open
- Access applications by the user: HRA001742, HRA007492, HRA004971; Zhang 2023 accession unknown (subHRA005765 only).
- Tumors of PRJCA008573 missing on OMIX server.
- SCP1950: nuclei vs whole cells to verify.
- pixi install on the Mac failed (ulimit -n); run `ulimit -n 10240` first.

## Skill adaptation
autoresearch skill installed to ~/.claude/skills/autoresearch (passive files only). No hooks, no mars_* agents, no Telegram, settings.json untouched.
