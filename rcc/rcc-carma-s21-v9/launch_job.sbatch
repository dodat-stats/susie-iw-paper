#!/bin/bash
#SBATCH --job-name=carma9-launch
#SBATCH --account=pi-mstephens
#SBATCH --partition=caslake
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00
#SBATCH --output=launch_%j.log
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?Submit from the bundle directory}"
source ./setup.sh --activate
python verify_bundle.py
python submit_pipeline.py --concurrency 20
