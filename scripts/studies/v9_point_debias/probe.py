"""Replay the off minimum with the archived ABCD objective and isolate the leading cells."""

import json
from pathlib import Path
import re
import sys
from tempfile import TemporaryDirectory

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "low_mass_veto_fits"))
from fold_probe import diagnose

root = Path("/ceph/submit/data/user/d/david_w/WMassAnalysis/rabbit_results/261221_v9PointDebias")
for case in ("pre", "post", "gen_point", "gen_folded"):
    folder = root / case
    out = folder / "cell_audit.json"
    if out.exists():
        continue
    # The existing reader contracts two snapshots at once. Only use the
    # unprotected result so that the audit can run before the reference fit.
    with TemporaryDirectory() as tmp:
        paths = [
            f"inputs/WMass_eta_pt_charge_relIso_mt_{case}_abcd_debiased/WMass.hdf5",
            f"checks/fits/off/{case}_abcd_debiased/fitresults_snapshot.hdf5",
            f"fits/{case}_abcd_debiased/fitresults_snapshot.hdf5",
        ]
        for i, s in enumerate(paths):
            p = Path(tmp) / s
            p.parent.mkdir(exist_ok=True, parents=True)
            p.symlink_to(folder / ("off/fitresults_snapshot.hdf5" if i else "input.hdf5"))
        trial = diagnose(Path(tmp), case)["unprotected"]
    loss = float(
        re.findall(r"Iteration \d+: loss ([-+0-9.e]+)", (folder / "off/run.log").read_text())[-1]
    )
    diff = trial["guard_nll"]["off"] - loss
    print(case, "replay minus logged objective", diff, flush=True)
    leaders = trial["largest_nll_increases"]
    out.write_text(
        json.dumps(dict(loss_difference=diff, leaders=leaders), indent=2, default=lambda x: x.tolist())
    )
    for l in leaders[:2]:
        print(
            case,
            l["process"],
            l["region"],
            l["kstat"],
            l["nll_increase_sharing_this_cell"],
            [(x["name"], x["exponent_difference"]) for x in l["leading_terms"][:3]],
            flush=True,
        )
