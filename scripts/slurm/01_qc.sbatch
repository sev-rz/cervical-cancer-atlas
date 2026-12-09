#!/bin/bash
#SBATCH --job-name=atlas01_qc
#SBATCH --partition=ws-ia
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=04:00:00
#SBATCH --output=/l/users/sevinch.zoda/schub/projects/cervical-atlas/logs/rerun_20261209/%x_%j.out
# Step 01: load and QC the samples of one dataset (samples in parallel: half the CPUs).
# Usage: sbatch scripts/slurm/01_qc.sbatch <dataset>   (dataset ids: python scripts/list_datasets.py)
# Twin run: ATLAS_PARAMS=config/params_twin.yaml sbatch ... (sbatch passes the environment to the job).
set -euo pipefail
DATASET="${1:?usage: sbatch scripts/slurm/01_qc.sbatch <dataset>}"
cd /l/users/sevinch.zoda/schub/projects/cervical-atlas/code
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK PYTHONUNBUFFERED=1
echo "job $SLURM_JOB_ID on $(hostname), $(date -Is), ATLAS_PARAMS=${ATLAS_PARAMS:-none}, dataset $DATASET"
/l/users/sevinch.zoda/schub/envs/cervical-atlas/current/venv/bin/python scripts/01_load_qc.py --dataset "$DATASET" --jobs $(( SLURM_CPUS_PER_TASK / 2 ))
