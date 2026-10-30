#!/bin/bash
# Regenerate the NanoAOD reference inputs with the PDG lepton masses in define_prefsr_vars (#750), then combine.
R=/work/submit/david_w/minnlo_ref_hists/production
WT=/work/submit/david_w/WRemnants_wt/261029_minnloRefHist
export CPUS=576-639
$R/run_all.sh > $R/run_all_pdgmass.log 2>&1
$R/run_tautau.sh > $R/run_tautau_pdgmass.log 2>&1
singularity exec --bind /tmp,/work/submit,/home/submit,/ceph/submit/,/scratch/submit,/cvmfs \
  /cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:latest bash -c "
  cd $WT && source setup.sh >/dev/null 2>&1 && cd $R && \
  python3 combine.py --out minnlo_dy_helicity_ref_binB_NanoAOD.hdf5 && \
  python3 combine.py --withTauTau --out minnlo_dy_helicity_ref_binB_NanoAOD_mumutautau.hdf5" > $R/combine_pdgmass.log 2>&1
grep -h "done\|FAILED\|finished" $R/run_all_pdgmass.log $R/run_tautau_pdgmass.log | grep -v skip
grep "chi2\|sigma_UL\|wrote\|Error\|error" $R/combine_pdgmass.log
