"""Relaunch selected production samples with a single unambiguous ROOT overload."""
import os
import inspect
from pathlib import Path
import runpy
import shlex
import sys

base = Path('/ceph/submit/data/user/d/david_w/WMassAnalysis/261221_rabbitVerusJax/wz8')
tag, label, threads, *samples = sys.argv[1:]
cmd, = [shlex.split(line[2:]) for line in (base/'logs'/f'{tag}.log').read_text().splitlines()
        if line.startswith('+ python3 -u scripts/histmakers/')]
cmd[cmd.index('-j')+1] = threads
cmd[cmd.index('-p')+1] = label
cmd += ['--filterProcs','SingleMuon_2016PostVFP',*[s+'_2016PostVFP' for s in samples]]
print(shlex.join(cmd),flush=True)
sys.argv = cmd[2:]
sys.path.insert(0,os.path.dirname(sys.argv[0]))
import narf
import ROOT

# cppyy can retry a different overload after an exception in a partial graph.
# Use only the RDataFrame overload and expose the first C++ error.
ROOT.gInterpreter.Declare(r'''
unsigned int wzRunOnce(std::vector<ROOT::RDataFrame> df, unsigned int n, unsigned int interval) {
    try {
        return narf::RunGraphsWithProgressBar(df,n,60);
    } catch (std::exception const& e) {
        std::cerr << "RDF exception " << e.what() << std::endl;
        throw;
    }
}
''')
ROOT.narf.RunGraphsWithProgressBar = ROOT.wzRunOnce
if label.endswith('EW'):
    # In these v9 samples MEParamWeightAltSet4 sometimes has 10 entries.
    # This setup uses only entries 0 and 2. Book the physical down, central
    # and up triplet, without filling in a missing scan point or cutting events.
    from wremnants.production import systematics
    from wremnants.utilities import theory_utils
    names = theory_utils.sin2thetaWeightNames
    assert names(proc='Z')[:3] == ['sin2thetaZ0p23151','sin2thetaZ0p23154','sin2thetaZ0p23157']
    theory_utils.sin2thetaWeightNames = lambda *a, **k: names(*a, **k)[:3]
    src = inspect.getsource(systematics.define_mass_width_sin2theta_weights)
    line = 'nweights_sin2theta = len(sin2thetavals)'
    assert src.count(line) == 1
    exec(src.replace(line,'nweights_sin2theta = min(3, len(sin2thetavals))'),vars(systematics))
    print("In-situ benchmark: booking the first 3 sin2theta weights only",flush=True)
runpy.run_path(sys.argv[0],run_name='__main__')
