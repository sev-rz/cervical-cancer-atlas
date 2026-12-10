# Subclone task: sbatch log

Code installed with rsync to `/l/users/sevinch.zoda/schub/projects/cervical-atlas/code/`, sha256 checked after each install.
Logs are in `/l/users/sevinch.zoda/schub/projects/cervical-atlas/logs/rerun_20261209/<job name>_<job id>.out`.

| Date | Job id | Job name | Command | Outcome |
|---|---|---|---|---|
| 2026-12-10 | 362814 | twin12 | `ATLAS_PARAMS=config/params_twin.yaml sbatch -J twin12 --cpus-per-task=4 --mem=24G --time=00:30:00 scripts/slurm/12_node_primary_subclones.sbatch` | completed, exit 0; 851 primary, 244 node, 379 baseline cells; k = 2; smoke test only |
| 2026-12-10 | 362816 | atlas12_node_primary_subclones | `sbatch scripts/slurm/12_node_primary_subclones.sbatch` (full run, after a layout fix and the baseline-sample label fix; thresholds unchanged) | completed, exit 0; reading undetermined |
| 2026-12-10 | 362818 | atlas12_node_primary_subclones | same, after adding the post-hoc subclone-by-site rows and median UMI to `_profiles` | completed, exit 0; every number of 362816 reproduced |
| 2026-12-10 | 362820 | atlas12_node_primary_subclones | same, after widening the figure colorbar (tick labels overlapped) | completed, exit 0; same numbers; final outputs (05:02) |
