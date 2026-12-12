#!/usr/bin/env bash
# Matched W unfolding comparison. Run from the WRemnants root in the
# analysis container after source setup.sh, once per mode on a worker.
# Use scripts/tests/check_histmaker_tensors.py to compare the two files.
set -eo pipefail
mode=${1:?use base, typed, opt or broad}
out=${2:?provide a directory for the HDF5 files and logs}
case "$mode" in
    base) rev=99822735; narf_rev=51ee1df ;;
    typed) rev=3e9e6261; narf_rev=6f67e7f ;;
    opt|broad) rev=3e9e6261; narf_rev=c3ffc8e ;;
    *) echo 'Expected base, typed, opt or broad' >&2; exit 2 ;;
esac
src=$(mktemp -d)
trap 'rm -rf -- "$src"' EXIT
git -C narf archive "$narf_rev" narf | tar -x -C "$src"
export PYTHONPATH="$src:$PYTHONPATH"
git archive "$rev" wremnants scripts | tar -x -C "$src"
ln -s "$PWD/wremnants-data" "$src/wremnants-data"
# Reuse the event-seeded Q/p draw and its matching truth and covariance guards.
# Both PR snapshots otherwise call gRandom, which depends on thread scheduling.
python3 - "$src" "$mode" <<'PY'
from pathlib import Path
import sys,subprocess
# Report ROOT's own JIT and processing intervals, including compilation
# deferred to RunGraphs. Limit instrumentation to these temporary snapshots.
root=Path(sys.argv[1])
graph=root/"narf/graph_builder.py"
graph.write_text(graph.read_text()+"""
ROOT.gInterpreter.ProcessLine("ROOT::Detail::RDF::RDFLogChannel().SetVerbosity(ROOT::ELogLevel::kInfo);")
""")
if sys.argv[2] == "broad":
    histutils=root/"narf/histutils.py"
    text=histutils.read_text()
    assert text.count("contiguous_tensor=False") == 1
    histutils.write_text(text.replace("contiguous_tensor=False","contiguous_tensor=True"))
def seeded(name):
    path="wremnants/production/"+name
    f=Path(sys.argv[1])/path
    return f,f.read_text(),subprocess.check_output(["git","show","5ae6705f0:"+path],text=True)
f,s,new=seeded("include/muon_calibration.hpp")
s=s[:s.index("double smearGenQop(")]+new[new.index("RVec<double> smearGenQop("):new.index("int getGoodGenMuons0IdxInReco(")]+s[s.index("int getGoodGenMuons0IdxInReco("):]
for func in ("filterRecoMuonsByGenTruth", "filterRecoMuonsByCovMat"):
    start="RVec<bool> "+func+"("
    s=s[:s.index(start)]+new[new.index(start):new.index("\n}",new.index(start))]+s[s.index("\n}",s.index(start)):]
f.write_text("#include <random>\n"+s)
f,s,new=seeded("muon_calibration.py")
a="def define_matched_genSmeared_muon_kinematics("
b='        f"{reco_sel}_genSmearedPt",'
f.write_text(s[:s.index(a)]+new[new.index(a):new.index(b,new.index(a))]+s[s.index(b,s.index(a)):])
PY
mkdir -p "$out"
python3 -u "$src/scripts/histmakers/mw_with_mu_eta_pt.py" \
    --filterProcs Wplusmunu_2016PostVFP --maxFiles "${FILES:-8}" --unfolding --poiAsNoi \
    --unfoldingBins 0 16 --pt 32 26 58 --unfoldingInclusive --noMtGenCut --mcStatFolds 2 \
    --muonScaleVariation smearingWeightsSplines --reweightPixelMultiplicity \
    --recoilUnc -j "${THREADS:-8}" -o "$out" --noScaleToData --postfix ${mode}_w > "$out/${mode}_w.log" 2>&1 || { tail -25 "$out/${mode}_w.log"; exit 1; }
grep -E 'narf (build graphs|event loop|build results)' "$out/${mode}_w.log"
