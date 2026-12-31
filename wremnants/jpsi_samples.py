"""UL16 postVFP TkAlJpsiMuMu v1p2 inputs on SubMIT."""

from pathlib import Path


DEFAULT_BASE = Path("/ceph/submit/data/group/cms/store/group/zmass/NanoAOD")
SAMPLES = ("data", "pt8toInf", "pt0to8")
BR_MUMU = 0.05961  # PDG BR(J/psi -> mu+ mu-)

# Pre-ALCARECO generated events (GEN-SIM-RECO completed_events in McM):
#   Pt8toInf: TRK-RunIISummer20UL16RECO-00006 (85,833,086)
#           + SMP-RunIISummer20UL16RECO-00332 (258,391,165) = 344,224,251
#   Pt0to8:   TRK-RunIISummer20UL16RECO-00005 (19,795,830)
#           + SMP-RunIISummer20UL16RECO-00331 (59,409,429)  = 79,205,259
# Both nominal and ext1 share identical Pythia8 + PHOTOS + filter fragments
# (TRK-RunIISummer20UL16GEN-00002 == SMP-RunIISummer20UL16GEN-00015).
PRE_ALCARECO_EVENTS = {
    "pt8toInf": 85833086 + 258391165,
    "pt0to8": 19795830 + 59409429,
}

# CRAB task timestamps identify disjoint sets of processed lumisections.
# For Pt8toInf, 261029_103152 recovered the 2 failed jobs of ext1.
_MC_TASKS = {
    "pt8toInf": (
        ("261023_111252", 197),
        ("261023_111327", 599),
        ("261029_103152", 2),
    ),
    "pt0to8": (
        ("261023_111142", 4),
        ("261023_111216", 10),
    ),
}
_DATA_TASKS = (
    ("F", "261023_110948", 8),
    ("G", "261023_111023", 129),
    ("H", "261023_111057", 148),
)


def discover(sample, base=DEFAULT_BASE):
    """Return validated, deterministic local ROOT filenames for a complete sample."""
    base = Path(base)
    if sample == "data":
        directories = [
            (
                base
                / "Charmonium"
                / f"NanoV15TkAlJpsiMuMuRun2016{era}DataPostVFP_v1p2"
                / task,
                count,
            )
            for era, task, count in _DATA_TASKS
        ]
        stem = "NanoV15TkAlJpsiMuMuDataPostVFP_"
    else:
        if sample not in _MC_TASKS:
            raise ValueError(
                f"Unknown J/psi sample {sample!r}, expected one of {SAMPLES}"
            )
        production = (
            base
            / f"JPsiToMuMu_P{sample[1:]}-pythia8"
            / "NanoV15TkAlJpsiMuMuMCPostVFP_v1p2"
        )
        directories = [(production / task, count) for task, count in _MC_TASKS[sample]]
        stem = "NanoV15TkAlJpsiMuMuMCPostVFP_"

    files = []
    for directory, count in directories:
        paths = sorted(
            directory.glob(f"[0-9][0-9][0-9][0-9]/{stem}*.root"),
            key=lambda path: int(path.stem[len(stem) :]),
        )
        if len(paths) != count:
            raise RuntimeError(
                f"Expected {count} files in {directory}, found {len(paths)}"
            )
        files.extend(str(path) for path in paths)
    return files
