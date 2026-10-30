#!/bin/bash
# Sign vs true weights diagnostic: full NanoAOD (6 datasets), 1/5 of the NanoGen mumu and ee files.
# 12 jobs, 4 in parallel with 16 threads each on cores 64-127; 3 attempts per job; skips finished outputs.
D=/work/submit/david_w/minnlo_ref_hists/diag
mkdir -p $D/out $D/logs
N=/scratch/submit/cms/wmass/NanoAOD
E=root://eoscms.cern.ch//eos/cms/store/cmst3/group/wmass/w-mass-13TeV/NanoGen
NG=TuneCP5_13TeV-powhegMiNNLO-pythia8-photos/RunIISummer20UL16wmLHENanoGENpruned-106X_mcRun2_asymptotic_v13-v1
AOD=""
for s in PDFExt_ ""; do for t in NanoV9MCPostVFP_TrackFitV722_NanoProdv6 NanoV9MC2017_TrackFitV722_NanoProdv3 NanoV9MC2018_TrackFitV722_NanoProdv3; do
  AOD="$AOD $N/DYJetsToMuMu_H2ErratumFix_${s}TuneCP5_13TeV-powhegMiNNLO-pythia8-photos/$t"; done; done
jobs=()
for k in 0 1 2 3; do
  jobs+=("NanoAOD|1|$k|$AOD")
  jobs+=("NanoGenMuMu|5|$k|$E/DYJetsToMuMu_H2ErratumFix_PDFExt_2WVars_$NG")
  jobs+=("NanoGenEE|5|$k|$E/DYJetsToEE_H2ErratumFix_PDFExt_2WVars_$NG")
done
run_one() {
  IFS='|' read -r name every k paths <<< "$1"
  out=$D/out/${name}_${k}of4.pkl; log=$D/logs/${name}_${k}of4.log
  [ -s "$out" ] && return 0
  for attempt in 1 2 3; do
    taskset -c 64-127 nice -n 10 singularity exec --bind /tmp,/work/submit,/home/submit,/ceph/submit/,/scratch/submit,/cvmfs \
      /cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:latest bash -c "
      cd /work/submit/david_w/WRemnants_wt/261029_minnloRefHist && source setup.sh >/dev/null 2>&1
      export X509_USER_PROXY=/home/submit/david_w/.x509up_dwalter X509_CERT_DIR=/cvmfs/grid.cern.ch/etc/grid-security/certificates \
             X509_VOMS_DIR=/cvmfs/grid.cern.ch/etc/grid-security/vomsdir XrdSecPROTOCOL=gsi,unix
      python3 $D/weight_diag.py --paths $paths --every $every --chunk 4 $k -j 16 --out $out.tmp" > $log.$attempt 2>&1 \
      && mv $out.tmp $out && return 0
    rm -f $out.tmp
  done
  return 1
}
export -f run_one; export D
printf '%s\n' "${jobs[@]}" | xargs -d '\n' -P 4 -I{} bash -c 'run_one "$@"' _ {}
ls -la $D/out
