#export SINGULARITYENV_PREPEND_PATH=/usr/local/cuda/bin
#export SINGULARITYENV_LD_LIBRARY_PATH=/usr/lib64:/usr/local/cuda/lib64
unset SINGULARITYENV_PREPEND_PATH
unset SINGULARITYENV_LD_LIBRARY_PATH
APPTAINER_BIND="/tmp,/home/submit,/work/submit,/scratch/submit,/ceph/submit,/cvmfs,/etc/grid-security,/run" singularity run --nv /cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling\:latest

eval "$(ssh-agent -s)"
ssh-add ~/.ssh/id_ed25519
