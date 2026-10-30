#!/bin/bash
# Run the WRemnants gen histmaker (minimal nominal_gen helicity mode) in the wmass container on submit82,
# restricted to CPUs ${CPUS:-64-127}; xrootd access to EOS with the user's grid proxy.
set -euo pipefail
WT=/work/submit/david_w/WRemnants_wt/261029_minnloRefHist
exec taskset -c ${CPUS:-64-127} nice -n 10 singularity exec \
  --bind /tmp,/work/submit,/home/submit,/ceph/submit/,/scratch/submit,/cvmfs \
  /cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:latest \
  bash -c "cd $WT && source setup.sh > /dev/null && \
    export X509_USER_PROXY=/home/submit/david_w/.x509up_dwalter \
      X509_CERT_DIR=/cvmfs/grid.cern.ch/etc/grid-security/certificates \
      X509_VOMS_DIR=/cvmfs/grid.cern.ch/etc/grid-security/vomsdir XrdSecPROTOCOL=gsi,unix && \
    python3 scripts/histmakers/w_z_gen_dists.py $*"
