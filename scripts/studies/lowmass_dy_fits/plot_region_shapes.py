#!/usr/bin/env python3
"""Plot six-region prefit/postfit pT stacks from the two completed ABCD fits.

The shape export must save Select mappings for every relIso=0,1 and mt=0,1,2,
with eta:sum, both retaining charge and adding charge:sum. A region prefix in
rabbit_plot_hists.py selects both mappings, producing three charge plots.
"""
import argparse
import json
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[3]
REGIONS = [("Bx", 0, 0), ("B", 0, 1), ("D", 0, 2),
           ("Ax", 1, 0), ("A", 1, 1), ("C", 1, 2)]
BASE = Path("/ceph/submit/data/user/d/david_w/WMassAnalysis/rabbit_results")
DEFAULT_WITH = BASE / "261115_RecoilCalibrationDileptonWide_Zmumu2to10/WMass_eta_pt_charge_relIso_mt_lowMassDY_x1p26/fitresults_x1p26_shapes.hdf5"
DEFAULT_WITHOUT = BASE / "261112_RecoilCalibrationDileptonWide/WMass_eta_pt_charge_relIso_mt_recoilWide/fitresults_bbLite_x1p26_shapes.hdf5"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--with-dy-shapes", default=str(DEFAULT_WITH))
    parser.add_argument("--without-dy-shapes", default=str(DEFAULT_WITHOUT))
    parser.add_argument("--outdir", default="/home/submit/david_w/public_html/WMass/261115_mw_lowMassDY")
    parser.add_argument("--plotter", default=str(REPO / "rabbit/bin/rabbit_plot_hists.py"))
    parser.add_argument("--python", default=sys.executable)
    parser.add_argument("--regions", nargs="*", choices=[r[0] for r in REGIONS])
    parser.add_argument("--samples", nargs="+", choices=["with", "without"], default=["with", "without"])
    parser.add_argument("--stages", nargs="+", choices=["prefit", "postfit"], default=["prefit", "postfit"])
    parser.add_argument("--prefit-range", type=float, nargs=2, default=[0.9, 1.1])
    parser.add_argument("--postfit-sr-range", type=float, nargs=2, default=[0.99, 1.01])
    parser.add_argument("--postfit-sideband-range", type=float, nargs=2, default=[0.95, 1.05])
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args()
    for sample, source, folder in [
        ("with", args.with_dy_shapes, "simultaneousFit_withDY2to10"),
        ("without", args.without_dy_shapes, "simultaneousFit_withoutDY2to10"),
    ]:
        if sample not in args.samples:
            continue
        if not args.dry_run and not Path(source).is_file():
            raise FileNotFoundError(source)
        out = Path(args.outdir) / folder
        commands = []
        for region, iso, mt in REGIONS:
            if args.regions and region not in args.regions:
                continue
            mapping = f"relIso:{iso},mt:{mt},eta:sum"
            for stage in args.stages:
                ratio_range = args.prefit_range if stage == "prefit" else (
                    args.postfit_sr_range if region == "D" else args.postfit_sideband_range)
                command = [args.python, args.plotter, source,
                           "-o", str(out), "--config", str(REPO / "wremnants/utilities/styles/styles.py"),
                           "--titlePos", "0", "--title", "CMS", "--processGrouping", "w_mass",
                           "--legCols", "2", "--yscale", "1.4", "--extraTextLoc", "0.02", "0.95",
                           "--rrange", *map(str, ratio_range), "--chisq", "none",
                           "-m", "Select", mapping, "--selectionAxes", "charge"]
                if stage == "prefit":
                    command.append("--prefit")
                commands.append(dict(region=region, stage=stage, argv=command))
                print(f"{sample} DY 2–10: region {region}, {stage}", flush=True)
                if args.dry_run:
                    import shlex
                    print(shlex.join(command), flush=True)
                else:
                    subprocess.run(command, check=True, cwd=REPO)
        if not args.dry_run:
            out.mkdir(parents=True, exist_ok=True)
            (out / "shape_plot_commands.json").write_text(json.dumps(commands, indent=2) + "\n")
            (out / "00_README.txt").write_text(
                "Six-region extended-ABCD fit, MC statistical uncertainties x1.26 for all simulated processes.\n"
                f"Sample: {sample} DY 2-10 GeV. Shape source: {source}\n"
                "Each region has prefit and postfit pT stacks, separately for both muon charges and charge-summed.\n"
                "Bx/B/D(SR): relIso<0.15, mT<20 / 20<=mT<40 / mT>=40 GeV.\n"
                "Ax/A/C: relIso>=0.15 without upper isolation limit, same mT intervals.\n"
                "Filename relIso0/1 and mt0/1/2 identify these selections.\n"
                "The grey band is the propagated total prediction uncertainty. No projected chi-square was calculated.\n"
                "PNG, PDF, and per-figure provenance logs are provided.\n")


if __name__ == "__main__":
    main()
