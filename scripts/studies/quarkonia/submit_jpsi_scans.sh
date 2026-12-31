#!/bin/bash
# Submit sharded J/psi unfolding scans (Charmonium data, JPsiToMuMu MC, DY2to10 v9)
# and CMSSW_10_6_30_patch1 unfiltered Pythia8 reference to Slurm.
set -euo pipefail

REPO=/work/submit/david_w/WRemnants
OUT=${1:-/ceph/submit/data/user/d/david_w/Unfolding/histmaker_results/261210_jpsi}
PART=${2:-tier3}

mkdir -p "$OUT/logs" "$OUT/gen"

# 1. Charmonium data (285 files -> 16 shards, max 10 concurrent)
J_DATA=$(sbatch --parsable -p "$PART" -c 2 --mem=6G -t 04:00:00 \
  --array=0-15%10 -J jpsi_data \
  -o "$OUT/logs/data_%a.out" -e "$OUT/logs/data_%a.err" <<EOF
#!/bin/bash
set -euo pipefail
cd "$REPO"
scripts/ci/run_with_singularity.sh bash -c "source setup.sh && python3 scripts/histmakers/jpsi_unfolding.py data $OUT --shards 16 --shard \${SLURM_ARRAY_TASK_ID} --threads 2 --max-dxybs 0.05"
EOF
)

# 2. JPsiToMuMu_Pt8toInf MC (798 files -> 32 shards, max 10 concurrent)
J_PT8=$(sbatch --parsable -p "$PART" -c 2 --mem=6G -t 06:00:00 \
  --array=0-31%10 -J jpsi_pt8 \
  -o "$OUT/logs/pt8_%a.out" -e "$OUT/logs/pt8_%a.err" <<EOF
#!/bin/bash
set -euo pipefail
cd "$REPO"
scripts/ci/run_with_singularity.sh bash -c "source setup.sh && python3 scripts/histmakers/jpsi_unfolding.py pt8toInf $OUT --shards 32 --shard \${SLURM_ARRAY_TASK_ID} --threads 2 --max-dxybs 0.05 --muon-prefiring-map"
EOF
)

# 3. JPsiToMuMu_Pt0to8 MC (14 files -> 2 shards)
J_PT0=$(sbatch --parsable -p "$PART" -c 2 --mem=6G -t 02:00:00 \
  --array=0-1 -J jpsi_pt0 \
  -o "$OUT/logs/pt0_%a.out" -e "$OUT/logs/pt0_%a.err" <<EOF
#!/bin/bash
set -euo pipefail
cd "$REPO"
scripts/ci/run_with_singularity.sh bash -c "source setup.sh && python3 scripts/histmakers/jpsi_unfolding.py pt0to8 $OUT --shards 2 --shard \${SLURM_ARRAY_TASK_ID} --threads 2 --max-dxybs 0.05 --muon-prefiring-map"
EOF
)

# 4. DY 2-10 GeV NanoV9 (2356 files -> 32 shards, max 10 concurrent)
J_DY=$(sbatch --parsable -p "$PART" -c 2 --mem=6G -t 04:00:00 \
  --array=0-31%10 -J jpsi_dy \
  -o "$OUT/logs/dy_%a.out" -e "$OUT/logs/dy_%a.err" <<EOF
#!/bin/bash
set -euo pipefail
cd "$REPO"
scripts/ci/run_with_singularity.sh bash -c "source setup.sh && python3 scripts/histmakers/jpsi_dy.py scan dy2to10 $OUT --shards 32 --shard \${SLURM_ARRAY_TASK_ID} --threads 2 --max-dxybs 0.05"
EOF
)

# 5. Normalize DY shards once all 32 DY scan shards succeed
J_DY_NORM=$(sbatch --parsable -p "$PART" -c 1 --mem=8G -t 01:00:00 \
  --dependency=afterok:$J_DY -J jpsi_dynorm \
  -o "$OUT/logs/dy_norm.out" -e "$OUT/logs/dy_norm.err" <<EOF
#!/bin/bash
set -euo pipefail
cd "$REPO"
scripts/ci/run_with_singularity.sh bash -c "source setup.sh && python3 scripts/histmakers/jpsi_dy.py normalize dy2to10 $OUT"
EOF
)

# 6. Build & run standalone Pythia8 pre-FSR reference (CMSSW_10_6_30_patch1, 8 pTHat strata x 4 replicas = 32 tasks, 25k events/task)
J_GEN_BUILD=$(sbatch --parsable -p "$PART" -c 1 --mem=4G -t 00:30:00 \
  -J jpsi_genb -o "$OUT/logs/gen_build.out" -e "$OUT/logs/gen_build.err" <<EOF
#!/bin/bash
set -euo pipefail
cd "$REPO"
export APPTAINER_BIND="/ceph,/work,/scratch,/cvmfs"
/cvmfs/cms.cern.ch/common/cmssw-el7 --command-to-run bash scripts/studies/quarkonia/run_jpsi_prefsr.sh build "$OUT/gen"
EOF
)

J_GEN=$(sbatch --parsable -p "$PART" -c 1 --mem=4G -t 02:00:00 \
  --dependency=afterok:$J_GEN_BUILD --array=0-31%16 -J jpsi_gen \
  -o "$OUT/logs/gen_%a.out" -e "$OUT/logs/gen_%a.err" <<EOF
#!/bin/bash
set -euo pipefail
cd "$REPO"
export APPTAINER_BIND="/ceph,/work,/scratch,/cvmfs"
/cvmfs/cms.cern.ch/common/cmssw-el7 --command-to-run bash scripts/studies/quarkonia/run_jpsi_prefsr.sh run "$OUT/gen" "\${SLURM_ARRAY_TASK_ID}" 25000
EOF
)

echo "Submitted: DATA=$J_DATA PT8=$J_PT8 PT0=$J_PT0 DY=$J_DY DY_NORM=$J_DY_NORM GEN_BUILD=$J_GEN_BUILD GEN=$J_GEN"
