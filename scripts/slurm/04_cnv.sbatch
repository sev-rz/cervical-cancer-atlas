#!/bin/bash
#SBATCH --job-name=atlas04_cnv
#SBATCH --partition=ws-ia
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --output=/l/users/sevinch.zoda/schub/projects/cervical-atlas/logs/rerun_20261209/%x_%j.out
# Step 04, per dataset: CNV signal and burden of the epithelial cells of one dataset.
# Usage: sbatch scripts/slurm/04_cnv.sbatch <dataset>   (dataset ids: python scripts/list_datasets.py)
# Twin run: ATLAS_PARAMS=config/params_twin.yaml sbatch ... (sbatch passes the environment to the job).
set -euo pipefail
DATASET="${1:?usage: sbatch scripts/slurm/04_cnv.sbatch <dataset>}"
cd /l/users/sevinch.zoda/schub/projects/cervical-atlas/code
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK PYTHONUNBUFFERED=1
echo "job $SLURM_JOB_ID on $(hostname), $(date -Is), ATLAS_PARAMS=${ATLAS_PARAMS:-none}, dataset $DATASET"
/l/users/sevinch.zoda/schub/envs/cervical-atlas/current/venv/bin/python scripts/04_annotate_malignant.py --dataset "$DATASET"
