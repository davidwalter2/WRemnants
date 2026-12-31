"""Compute certified integrated luminosity for the UL16 postVFP Charmonium TkAlJpsiMuMu dataset."""

import argparse
import csv
import json
from pathlib import Path

import uproot
from uproot.source.file import MemmapSource

from wremnants.jpsi_samples import DEFAULT_BASE, discover


def data_luminosity(base=DEFAULT_BASE):
    datadir = Path(__file__).resolve().parents[3] / "wremnants-data/data"
    cert = json.loads(
        (
            datadir / "Cert_271036-284044_13TeV_Legacy2016_Collisions16_JSON.txt"
        ).read_text()
    )
    certified = {
        (int(run), ls)
        for run, ranges in cert.items()
        for lo, hi in ranges
        for ls in range(lo, hi + 1)
    }
    present = set()
    for path in discover("data", base):
        with uproot.open(path, handler=MemmapSource) as source:
            blocks = source["LuminosityBlocks"].arrays(
                ["run", "luminosityBlock"], library="np"
            )
            present.update(
                zip(blocks["run"].tolist(), blocks["luminosityBlock"].tolist())
            )
    selected = present & certified
    recorded = {}
    with (datadir / "bylsoutput.csv").open() as source:
        next(source)
        for row in csv.DictReader(source):
            if row["#run:fill"].startswith("#"):
                continue
            key = (int(row["#run:fill"].split(":")[0]), int(row["ls"].split(":")[0]))
            if key in selected:
                recorded[key] = float(row["recorded(/fb)"])
    return dict(
        unique_lumisections=len(present),
        certified=len(selected),
        certified_without_bril_entry=len(selected - recorded.keys()),
        recorded_fb=sum(recorded.values()),
        source="WRemnants bylsoutput.csv, recorded(/fb), unique certified Charmonium run/LS",
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    p.add_argument("--base", type=Path, default=DEFAULT_BASE)
    args = p.parse_args()
    info = data_luminosity(args.base)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(info, indent=2) + "\n")
    print(json.dumps(info, indent=2), flush=True)


if __name__ == "__main__":
    main()
