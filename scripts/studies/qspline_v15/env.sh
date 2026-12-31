cd /work/submit/david_w/WRemnants
export O=/ceph/submit/data/user/d/david_w/ZMass/qspline_261218/ideal
export S=scripts/studies/qspline_v15
export R=/work/submit/david_w/ZMass/calibration_studies/resolution
exec singularity exec --bind /tmp,/home/submit,/work/submit,/ceph/submit,/scratch/submit,/cvmfs /cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:latest env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=$PWD:$PWD/wums:$PWD/narf:$R "$@"
