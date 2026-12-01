#!/bin/bash
#SBATCH --job-name=carma-setup
#SBATCH --account=pi-mstephens
#SBATCH --partition=caslake
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=setup_%j.log
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?Submit from the bundle directory}"
bash setup.sh
