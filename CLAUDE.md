# Project notes for Claude

## Research workflow
Any research task in this repo (data handling, integration, analysis, reports) MUST follow the `autoresearch` skill: invoke it before starting work. Artifacts follow the `agent_notes/` discipline from that skill. After any compact, re-read your task's `agent_notes/tasks/<task_id>/STATE.md` first; the task index is `$(git rev-parse --git-common-dir)/autoresearch/STATE.md`.

## Project rules
- Goal: single-cell RNA atlas of cervical cancer. Priority order from the PI: (1) metastasis atlas, (2) whole atlas, (3) include precancer, (4) map the lab's own patient.
- Data lives on Lustre: `/l/users/sevinch.zoda/schub/projects/cervical-atlas/data/raw/` (never in this repo). Controlled-access data (`HRA...`, `OMIX` controlled) stays on the cluster and is never copied elsewhere.
- Source of truth for datasets: `metadata/sources.tsv`. Duplicate samples exist across E-MTAB-11948, E-MTAB-12305 and S-BSST1035: count each once (master copy: E-MTAB-12305).
- Git commits and PR text carry no Claude attribution lines.
- Reports are committed as PDFs in `docs/report/pdf/` and refreshed there whenever a report changes (PI rule). Full PDFs with figures are built on the cluster and pulled with scp; `scripts/build_reports.sh` (run by the pre-commit hook in `.githooks/`) keeps the repo PDFs current and warns when the atlas PDF is older than its .tex.
- Cite a paper as a method source only if its full text was read; mark each citation full text / abstract only / not read, and flag to the user any paper that needs access or a downloaded PDF.
- Cluster: 2 job slots (ws-ia), 1 GPU (gpu partition); use sc-hub (`mcp__schub__*`) to run on the cluster; stop the workbench to free a slot.
- Skill adaptations for this project: no tmux compact hooks, no Telegram, no mars_* agents (desktop app). When the user is away, make the conservative choice and log it under `## Assumptions (made off-hours)` in the task notes.
