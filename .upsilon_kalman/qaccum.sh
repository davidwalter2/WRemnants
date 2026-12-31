#!/bin/bash
set -eu
cd /work/submit/david_w/WRemnants
samples=(pt0to8 pt8to13 pt13toInf dy2to10 dy10to50)
exec bash .upsilon_kalman/quantiles.sh accumulate "${samples[$SLURM_ARRAY_TASK_ID]}"
