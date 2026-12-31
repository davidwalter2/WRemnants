#!/bin/bash
# Run on an allocated CPU node inside cmssw-el7, after the exporter's prepare step.
set -eo pipefail
refdir=$(realpath "${1:?reference directory}")
workers=${2:?concurrency}
nev=${3:-25000}
nrep=${4:-4}
scriptdir=$(cd "$(dirname "$0")" && pwd)
export SCRAM_ARCH=slc7_amd64_gcc700
source /cvmfs/cms.cern.ch/cmsset_default.sh
cd /cvmfs/cms.cern.ch/slc7_amd64_gcc700/cms/cmssw-patch/CMSSW_10_6_30_patch1/src
eval "$(scram runtime -sh)"
base=$(scram tool info pythia8 | sed -n 's/^PYTHIA8_BASE=//p')
cd "$refdir"
g++ -std=c++14 -O2 -I"$base/include" "$scriptdir/generate_upsilon_prefsr.cc" -L"$base/lib" -lpythia8 -o generate
export nev
generate_one() {
    id=$1
    state=$((1 + id%3))
    bin=$((id/3%7))
    edges=(0 8 13 20 30 50 100 -1)
    name=ref_${id}.csv
    if [[ -s "$name.json" && -s "$name" ]]; then return; fi
    ./generate "Y${state}S.cmnd" "$name.part" "$((1240301+id))" "$nev" "${edges[bin]}" "${edges[bin+1]}" > "ref_${id}.log" 2>&1 || return
    mv "$name.part" "$name"
    mv "$name.part.json" "$name.json"
}
export -f generate_one
seq 0 $((21*nrep-1)) | xargs -n1 -P "$workers" bash -c 'generate_one "$1"' _
