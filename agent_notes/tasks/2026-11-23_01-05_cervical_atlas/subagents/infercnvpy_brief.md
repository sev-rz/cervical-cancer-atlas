# Brief: why does infercnvpy crash, and can it run?

## Context
Repo `/Users/sev_rz/Desktop/zhao lab/cervical-cancer-atlas` (quote the path; it has a space). On 2026-11-23 the
atlas replaced infercnvpy with an own numpy implementation (`infer_cnv`, `cnv_burden` in
`src/cervatlas/malignant.py`). The only record is "infercnvpy crashed (pandas 3)" in
`agent_notes/tasks/2026-11-23_01-05_cervical_atlas/notes_history.md`; no traceback was kept. `pixi.toml` lists
`infercnvpy = "*"`. The local pixi env `default` has pandas 3.1.1, anndata 0.13.4, scanpy 1.12.5. The cluster env
had scanpy 1.12.4 (same pandas 3 family, not verified). The user wants to know the cause and whether infercnvpy can
run, by a fix or by a different pandas version.

## Do
1. Find which pixi env holds infercnvpy and its version. Reproduce the crash on a small synthetic AnnData
   (for example 1,500 cells x 3,000 genes, raw-like counts, var columns chromosome/start/end on chr1-chr22, two
   groups with a reference key), calling `infercnvpy.tl.infercnv` as its docs show (window_size 250 and 101).
   Keep the full traceback. Then also call `infercnvpy.tl.cnv_score` if infercnv succeeds.
2. Find the exact cause in the infercnvpy source (file and line, which pandas/anndata API it uses).
3. Test, in throwaway environments under the session scratchpad
   `/private/tmp/claude-501/-Users-sev-rz-Desktop-zhao-lab-cervical-cancer-atlas/e709aab6-6f2c-4110-b5dc-73ad369c5fe7/scratchpad/infercnvpy_test/`
   (uv or a temporary pixi project; never system Python; never change the repo's pixi.toml or lock file):
   (a) the newest infercnvpy release with pandas 3; (b) the same with pandas < 3 (and a matching anndata);
   (c) if the cause is a small API change, whether a one-line patch makes the current version work.
   Record versions and pass/fail for each.
4. Write the result as a note at `agent_notes/tasks/2026-11-23_01-05_cervical_atlas/infercnvpy_note.md`
   (internal register: outcome first, traceback excerpt, cause, each option with its cost, the exact commands
   to set up the working option on the cluster). Edit no other repo file.

## Return (at most 30 lines)
Cause with file:line, the pass/fail table of options with versions, the recommended option and its setup
commands, and anything not verified.
