import json
from pathlib import Path
from types import SimpleNamespace
import h5py
from wums import ioutils
from scripts.studies.quarkonia.validate_unfolded_mz import corrected_sample, BASE
work = Path(".upsilon_mz_validation").resolve()
s = "Zmumu2to10_2016PostVFP"
with h5py.File(BASE) as f:
    expected = ioutils.pickle_load_h5py(f[s])
    lumi = ioutils.pickle_load_h5py(f["SingleMuon_2016PostVFP"])["lumi"]*1000
    files = json.loads((work/"files.json").read_text())[s]
    result, info, producers = corrected_sample(s, SimpleNamespace(directory=work), expected, files, lumi, None)
    print(info, flush=True)
