"""Measure only finished fits. Internal numbers stay on Ceph. Publish paired differences only."""

from pathlib import Path
import json
import re
import sys
import h5py
import numpy as np
from rabbit import io_tools

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "low_mass_veto_fits"))
from report import covariance_status

root = Path("/ceph/submit/data/user/d/david_w/WMassAnalysis/rabbit_results/261221_v9PointDebias")


def maxpull(names, pulls, mask):
    idx = np.flatnonzero(mask)
    if not len(idx):
        return None
    i = idx[np.argmax(np.abs(pulls[idx]))]
    return [str(names[i]), float(pulls[i])]


def summarize(folder):
    poi = "massShiftZ100MeV" if folder.parent.name.startswith("z_") else "massShiftW100MeV"
    with h5py.File(folder / "fitresults.hdf5") as f:
        r, meta = io_tools.get_fitresult(f, meta=True)
        args = meta["meta_info"]["args"]
        par = r["parms"].get()[{"parms": poi}]
        names, p, err = io_tools.get_pulls_and_constraints(r)
        n0, p0, err0 = io_tools.get_pulls_and_constraints(r, prefit=True)
        assert np.array_equal(names, n0)
        constrained = (err0 > 0) & np.isfinite(err0)
        pulls = np.divide(p - p0, err0, out=np.zeros_like(p), where=constrained)
        imp, labels = io_tools.read_impacts_poi(
            r, poi, impact_type="global", grouped=True, add_total=False
        )
        status = r["minimizer_status"]
        groups = dict(
            scale="Scale_correction",
            resolution="Resolution_correction",
            closure="ScaleClos",
            fake="FakeParam",
            iso="effStat_iso",
            upsilon="CMS_Upsilon",
            dy="QCDscaleZmumuLowMass",
        )
        peaks = {
            k: maxpull(names, pulls, constrained & np.char.startswith(names.astype(str), v))
            for k, v in groups.items()
        }
        peaks["all"] = maxpull(names, pulls, constrained)
        peaks["nonfake"] = maxpull(
            names, pulls, constrained & ~np.char.startswith(names.astype(str), "FakeParam")
        )
        which = [
            "scaleCrctn",
            "resolutionCrctn",
            "scaleClosCrctn",
            "muonCalibration",
            "muon_eff_all",
            "QCDscaleZmumuLowMassMiNNLO",
        ]
        return dict(
            case=folder.parent.name,
            guard=folder.name,
            mass=float(100 * par.value),
            sigma=float(100 * np.sqrt(par.variance)),
            poi=poi,
            edm=float(r["edmval"]),
            cov=covariance_status(r),
            iterations=int(status["nit"]),
            status=int(status["status"]),
            message=str(status["message"]),
            impacts={str(g): float(100 * abs(i)) for g, i in zip(labels, imp) if g in which},
            max=peaks,
            src=args["filename"],
            weights=list(map(float, np.unique(err0[constrained]))),
            protections=[
                args[k] for k in ["mcStatFoldMinKstat", "mcStatFoldBound", "mcStatFoldMaxDeviation"]
            ],
            scope=args.get("preconditionParams"),
        )


for done in sorted(root.glob("*/*/exit")):
    folder = done.parent
    path = folder / "summary.json"
    if path.exists():
        continue
    exitcode = int(done.read_text())
    if folder.parent.name == "post-shared" and folder.name.startswith("off"):
        log = (folder / "run.log").read_text(errors="replace")
        if "Maximum number of iterations has been exceeded" in log:
            with h5py.File(folder / "fitresults_snapshot.hdf5") as f:
                names = f["parms"].asstr()[:]
                values = f["x"][:]
            with h5py.File(folder.parent / "input.hdf5") as f:
                systs = f["hsysts"].asstr()[:]
                np.testing.assert_array_equal(names[-len(systs):], systs)
                assert systs[0] == "massShiftW100MeV"
                assert np.all(f["hconstraintweights"][1:] == 1)
            constrained = values[-len(systs) + 1:]
            order = np.argsort(-np.abs(constrained))[:8]
            stats = dict(last_loss=float(re.findall(r"Iteration \d+: loss ([-+0-9.e]+)", log)[-1]),
                         maxiter=150, failed_cholesky="Cholesky decomposition was not successful" in log,
                         pulls={systs[i+1]:float(constrained[i]) for i in order})
            (folder / "failure.json").write_text(json.dumps(stats, indent=2))
            print("Rejected", folder.name, stats, flush=True)
            continue
    if exitcode:
        # A launcher edit during this run caused some shells to re-read the final
        # lines after Rabbit had exited successfully. Keep the original exit code.
        log = (folder / "run.log").read_text(errors="replace")
        if not (exitcode == 127 and "Results written in file " in log and "seconds for postfit" in log):
            continue
    print("Checking", folder.relative_to(root), flush=True)
    info = summarize(folder)
    info["launcher_status"] = exitcode
    print(
        info["edm"],
        info["cov"],
        info["max"]["all"],
        info["max"]["resolution"],
        info["sigma"],
        flush=True,
    )
    tmp = folder / "summary.tmp"
    tmp.write_text(json.dumps(info, indent=2))
    tmp.replace(path)
