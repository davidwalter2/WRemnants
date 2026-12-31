"""2016 post-VFP full-simulation inputs to the Υ background templates."""

from pathlib import Path
import runpy

BASE = Path("/scratch/submit/cms/wmass/NanoAOD")
TAG = "NanoV9MCPostVFP_TrackFitV722_NanoProdv6"

# Use the same cross sections, decay filters, samples and file locations as the
# mW histmaker. The datacard and compact-tree consumer need the catalog even
# in a pure uproot environment; importing wremnants.production initializes ROOT.
catalog_file = Path(__file__).parent / "production/datasets/datasetDict_2016PostVFP.py"
_catalog = runpy.run_path(str(catalog_file))["dataDict"]
_DY = {"dy2to10": "Zmumu2to10", "dy10to50": "Zmumu10to50"}
_group_names = {"Top", "Diboson", "Wmunu", "Wtaunu", "Ztautau", "PhotonInduced"}
BACKGROUND_GROUPS = {}
for name, entry in _catalog.items():
    group = entry["group"]
    if group not in _group_names or entry.get("auxiliary", False):
        continue
    name = name.removesuffix("_2016PostVFP")
    if group == "PhotonInduced":
        if not name.startswith(("GG", "QG")):
            raise ValueError(f"Unrecognized photon-induced process {name}")
        group += name[:2]
    BACKGROUND_GROUPS[name] = group

SAMPLES = {
    sample: _catalog[name + "_2016PostVFP"]
    for sample, name in {**_DY, **{k: k for k in BACKGROUND_GROUPS}}.items()
}


# The optional inclusive files restore the complement of the hard-muon
# partition in the photon-induced samples. Never sum them without stitching.
PHOTON_PAIRS = {
    "GGToLLMass5to50": "GGToMuMuMass5to50",
    "QGToDYQTo2L": "QGToDYQTo2Mu",
    "QGToWQToLNu": "QGToWQToMuNu",
}
PHOTON_COMPLEMENT_GROUPS = {inc: BACKGROUND_GROUPS[filt] for inc, filt in PHOTON_PAIRS.items()}
for sample in PHOTON_PAIRS:
    SAMPLES[sample] = _catalog[sample + "_2016PostVFP"]


def discover(sample, base=BASE):
    files = []
    for pattern in SAMPLES[sample]["filepaths"]:
        directory = Path(pattern.format(BASE_PATH=base, NANO_VERSION="V9", NANO_PROD_TAG="TrackFitV722_NanoProdv6"))
        paths = sorted(str(p) for p in directory.rglob("*.root"))
        if not paths:
            raise FileNotFoundError(f"No {sample} input files in {directory}")
        files.extend(paths)
    if len(files) != len(set(files)):
        raise ValueError(f"Duplicate {sample} inputs")
    return sorted(files)
