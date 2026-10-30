#!/bin/bash
# References made of the 2016 postVFP analysis samples (mumu and tautau), same settings as run_all.sh.
set -u
TOP=/work/submit/david_w/minnlo_ref_hists
source $TOP/binningB_edges.sh
export CPUS=${CPUS:-576-639}
COMMON="--pdfs --addHelicityAxis --onlyNominalGen --noScaleToData -j 16 --massVgenEdges $MASS --absYVgenEdges $ABSY --ptVgenEdges $PT"
jobs=()
for k in 0 1 2 3; do jobs+=("Zmumu2016PostVFP_MiNNLO 4 $k" "Zmumu10to50_2016PostVFP_MiNNLO 4 $k"); done
for k in 0 1; do jobs+=("Ztautau2016PostVFP_MiNNLO 2 $k"); done
jobs+=("Ztautau10to50_2016PostVFP_MiNNLO 1 0")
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
export -f run_one; export TOP COMMON CPUS
printf '%s\n' "${jobs[@]}" | xargs -P 4 -I{} bash -c 'run_one "{}"'
echo "all jobs finished $(date)"
