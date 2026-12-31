set -e
ulimit -c 0
export S=$PWD/scripts/studies/qspline_v15
export O=/ceph/submit/data/user/d/david_w/ZMass/qspline_261218/ideal
export R=/work/submit/david_w/ZMass/calibration_studies/resolution
cd ../WRemnants_wt/pr797-quantile-only
p=$(realpath ../261208_scaleJacobian)
b=/tmp,/home/submit,/work/submit,/ceph/submit,/scratch/submit,/cvmfs
for m in narf rabbit wums wremnants-data; do b=$b,$p/$m:$PWD/$m:ro;done
exec singularity exec --bind "$b" /cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:latest env PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=$R bash -c 'source ./setup.sh; export OPENBLAS_NUM_THREADS=1; exec "$@"' bash "$@"
