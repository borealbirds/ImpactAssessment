#!/bin/bash
#SBATCH --account=def-bayne
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=01:00:00
#SBATCH --job-name=95CI_check
#SBATCH --mail-user=mannfred@ualberta.ca

if [ -z "${SLURM_JOB_ID:-}" ]; then
  set -euo pipefail
  LOG=/home/mannfred/scratch/impact_assessment/offset_test/logs
  mkdir -p "$LOG"
  N=$(grep -c '^[A-Z]' /home/mannfred/scratch/impact_assessment/Rscripts/misc/v5_upstream/species_priority55.txt)
  J=$(sbatch --parsable --array=${ARRAY:-1-$N} --output=$LOG/95CI_check_%A_%a.out "$0")
  echo "95CI_check job=$J array=${ARRAY:-1-$N} logs=$LOG"
  exit 0
fi

module load StdEnv/2023
module load gcc/12.3
module load gdal/3.9.1
module load udunits/2.2.28
module load r/4.4.0

Rscript --vanilla 95CI_check_predict.R
