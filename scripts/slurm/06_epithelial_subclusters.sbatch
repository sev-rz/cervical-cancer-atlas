#!/bin/bash
#SBATCH --job-name=atlas06_epithelial_subclusters
#SBATCH --partition=ws-ia
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=100G
#SBATCH --time=08:00:00
#SBATCH --output=/l/users/sevinch.zoda/schub/projects/cervical-atlas/logs/rerun_20261209/%x_%j.out
# Step 06: epithelial sub-clusters at every resolution, markers, resolution tables.
# Twin run: ATLAS_PARAMS=config/params_twin.yaml sbatch ... (sbatch passes the environment to the job).
set -euo pipefail
cd /l/users/sevinch.zoda/schub/projects/cervical-atlas/code
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK PYTHONUNBUFFERED=1
echo "job $SLURM_JOB_ID on $(hostname), $(date -Is), ATLAS_PARAMS=${ATLAS_PARAMS:-none}"
/l/users/sevinch.zoda/schub/envs/cervical-atlas/current/venv/bin/python scripts/06_epithelial_subclusters.py
