#!/bin/bash
# Z -> tautau MiNNLO NanoAOD (mumu gridpack, vdecaymode 3) for the reference, same settings as run_all.sh;
# 4 chunks x 16 threads on CPUs 320-383 (64-127 busy at the time). Requires the tau-mass restoration in
# generator_level_definitions.define_prefsr_vars.
set -u
TOP=/work/submit/david_w/minnlo_ref_hists
source $TOP/binningB_edges.sh
export CPUS=${CPUS:-320-383}
# corrupt input file (basket index beyond EOF; 93958 events), skipped
EXCLUDE="/scratch/submit/cms/wmass/NanoAOD/DYJetsToTauTau_M-50_AtLeastOneEorMuDecay_H2ErratumFix_PDF_TuneCP5_13TeV-powhegMiNNLO-pythia8-photos/NanoV9MC2018_TrackFitV722_NanoProdv3/260322_021958/0002/NanoV9MC2018_2560.root"
COMMON="--excludeFiles $EXCLUDE --pdfs --addHelicityAxis --onlyNominalGen --noScaleToData -j 16 --massVgenEdges $MASS --absYVgenEdges $ABSY --ptVgenEdges $PT"
run_one() {
  read -r s n k <<< "$1"
  out=$TOP/production/$s/chunk_${k}of${n}; mkdir -p $out
  log=$TOP/production/logs/${s}_${k}of${n}.log
  [ -n "$(ls $out/*.hdf5 2>/dev/null)" ] && { echo "skip $s $k/$n (done)"; return 0; }
  for attempt in 1 2 3; do
    $TOP/run_histmaker.sh --filterProcs $s --fileSplit $n $k $COMMON -o $out --postfix ${s}_${k}of${n} > $log.$attempt 2>&1
    if [ $? -eq 0 ] && [ -n "$(ls $out/*.hdf5 2>/dev/null)" ]; then echo "done $s $k/$n (attempt $attempt)"; return 0; fi
    echo "FAILED $s $k/$n attempt $attempt"; sleep 30
  done
  return 1
}
export -f run_one; export TOP COMMON
printf '%s\n' "ZtautauNanoAOD_MiNNLO 4 0" "ZtautauNanoAOD_MiNNLO 4 1" "ZtautauNanoAOD_MiNNLO 4 2" "ZtautauNanoAOD_MiNNLO 4 3" | xargs -P 4 -I{} bash -c 'run_one "{}"'
echo "all jobs finished $(date)"
