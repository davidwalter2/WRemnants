"""UL16 postVFP TkAlUpsilonMuMu v1p2 inputs on SubMIT."""

from pathlib import Path


DEFAULT_BASE = Path("/ceph/submit/data/group/cms/store/group/zmass/NanoAOD")
SAMPLES = ("data", "pt0to8", "pt8to13", "pt13toInf")
# Unique certified run/LS from these MuOnia files × WRemnants bylsoutput.csv.
# Reproduce with check_upsilon_shards.data_luminosity.
LUMINOSITY_FB = 16.806804487

# Effective generator-filtered cross sections in pb divided by the sum of generator
# weights before ALCARECO skimming (Arne Reimers, nanov15_followup/provenance/
# stitching_factors.json; McM SMP-RunIISummer20UL16GEN-00026/00025/00027).
PB_PER_GEN_WEIGHT = {
    "pt0to8": 160112.49065438667 / 19948822,
    "pt8to13": 47452.59240046722 / 59813467,
    "pt13toInf": 37504.4351197165 / 120792837,
}

# CRAB task timestamps identify disjoint sets of processed lumisections. For
# Pt8to13 the second task recovered the sole missing job of the first task.
_MC_TASKS = {
    "pt0to8": (("261026_024943", 20),),
    "pt8to13": (("261026_180445", 90), ("261029_102601", 1)),
    "pt13toInf": (("261026_025103", 317),),
}
_DATA_TASKS = (
    ("F", "261026_024726", 1),
    ("G", "261026_024838", 12),
    ("H", "261028_125522", 14),
)


def discover(sample, base=DEFAULT_BASE):
    """Return validated, deterministic local ROOT filenames for a complete sample."""
    base = Path(base)
    if sample == "data":
        directories = [
            (base / "MuOnia" / f"NanoV15TkAlUpsilonMuMuRun2016{era}DataPostVFP_v1p2" / task, count)
            for era, task, count in _DATA_TASKS
        ]
        stem = "NanoV15TkAlUpsilonMuMuDataPostVFP_"
    else:
        if sample not in _MC_TASKS:
            raise ValueError(f"Unknown Upsilon sample {sample!r}, expected one of {SAMPLES}")
        production = base / f"Upsilon_MultiResonanceFilter_P{sample[1:]}-pythia8" / "NanoV15TkAlUpsilonMuMuMCPostVFP_v1p2"
        directories = [(production / task, count) for task, count in _MC_TASKS[sample]]
        stem = "NanoV15TkAlUpsilonMuMuMCPostVFP_"

    files = []
    for directory, count in directories:
        paths = sorted(directory.glob(f"[0-9][0-9][0-9][0-9]/{stem}*.root"),
                       key=lambda path: int(path.stem[len(stem):]))
        if len(paths) != count:
            raise RuntimeError(f"Expected {count} files in {directory}, found {len(paths)}")
        files.extend(str(path) for path in paths)
    return files
