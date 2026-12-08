#!/bin/bash
#SBATCH --account=def-bayne
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mail-user=mannfred@ualberta.ca

module load StdEnv/2023 gcc/12.3 gdal/3.9.1 udunits/2.2.28 r/4.4.0

if [ -z "${SLURM_JOB_ID:-}" ]; then
  set -euo pipefail
  export OFFSETS=${OFFSETS:-matched}
  export TUNE=${TUNE:-0}
  if [ "$TUNE" = 1 ]; then TAG=retune; TT=48:00:00; else TAG=v5settings; TT=00:30:00; fi
  LOG=/home/mannfred/scratch/impact_assessment/offset_test/logs
  mkdir -p "$LOG"
  N=$(STEP=plan Rscript --vanilla 95CI_check_retune.R | tail -n 1)
  ARR=${ARRAY:-1-$N}
  T=$(STEP=tune sbatch --parsable --export=ALL --array=$ARR --cpus-per-task=1 --mem=16G --time=$TT --job-name=95CI_tune --output=$LOG/95CI_${TAG}_${OFFSETS}_tune_%A_%a.out "$0")
  F=$(STEP=fit sbatch --parsable --export=ALL --array=$ARR --cpus-per-task=16 --mem=64G --time=06:00:00 --job-name=95CI_fit --dependency=aftercorr:$T --kill-on-invalid-dep=yes --output=$LOG/95CI_${TAG}_${OFFSETS}_fit_%A_%a.out "$0")
  S=$(STEP=summary sbatch --parsable --export=ALL --cpus-per-task=1 --mem=8G --time=00:30:00 --job-name=95CI_summary --dependency=afterany:$F --output=$LOG/95CI_${TAG}_${OFFSETS}_summary_%A.out "$0")
  echo "95CI_CHECK tune=$TUNE offsets=$OFFSETS tasks=$ARR (of $N) tune_job=$T fit_job=$F summary_job=$S logs=$LOG"
  exit 0
fi

Rscript --vanilla 95CI_check_retune.R
