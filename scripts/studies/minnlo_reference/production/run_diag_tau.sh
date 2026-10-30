#!/bin/bash
# Weight diagnostic for the Z -> tautau NanoAOD (4 datasets, all files): 4 chunks x 16 threads on CPUs 320-383.
D=/work/submit/david_w/minnlo_ref_hists/diag
WT=/work/submit/david_w/WRemnants_wt/261029_minnloRefHist
mkdir -p $D/out $D/logs
N=/scratch/submit/cms/wmass/NanoAOD
P=""
for s in PDF_ ""; do for t in NanoV9MCPostVFP_TrackFitV722_NanoProdv6 NanoV9MC2017_TrackFitV722_NanoProdv3 NanoV9MC2018_TrackFitV722_NanoProdv3; do
  d=$N/DYJetsToTauTau_M-50_AtLeastOneEorMuDecay_H2ErratumFix_${s}TuneCP5_13TeV-powhegMiNNLO-pythia8-photos/$t
  [ -d $d ] && P="$P $d"; done; done
run_one() {
  k=$1; out=$D/out/NanoAODTauTau_${k}of4.pkl; log=$D/logs/NanoAODTauTau_${k}of4.log
  [ -s "$out" ] && return 0
  for attempt in 1 2 3; do
    taskset -c 320-383 nice -n 10 singularity exec --bind /tmp,/work/submit,/home/submit,/ceph/submit/,/scratch/submit,/cvmfs \
      /cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:latest bash -c "
      cd $WT && source setup.sh >/dev/null 2>&1
      python3 $WT/scripts/studies/minnlo_reference/weight_diag.py --paths $P --chunk 4 $k --excludeFiles /scratch/submit/cms/wmass/NanoAOD/DYJetsToTauTau_M-50_AtLeastOneEorMuDecay_H2ErratumFix_PDF_TuneCP5_13TeV-powhegMiNNLO-pythia8-photos/NanoV9MC2018_TrackFitV722_NanoProdv3/260322_021958/0002/NanoV9MC2018_2560.root -j 16 --out $out.tmp" > $log.$attempt 2>&1 \
      && mv $out.tmp $out && return 0
    rm -f $out.tmp
  done
  return 1
}
export -f run_one; export D WT P
printf '%s\n' 0 1 2 3 | xargs -P 4 -I{} bash -c 'run_one {}'
ls -la $D/out/NanoAODTauTau_*
