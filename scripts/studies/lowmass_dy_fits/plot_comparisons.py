#!/usr/bin/env python3
"""Reproduce the standard rabbit pulls/impacts plots for each manifest fit pair."""
import argparse
import json
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[3]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", required=True)
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--plotter", default=str(REPO / "rabbit/bin/rabbit_plot_pulls_and_impacts.py"))
    parser.add_argument("--python", default=sys.executable)
    parser.add_argument("--keys", nargs="*", help="Optional subset of manifest keys")
    args = parser.parse_args()
    for item in json.loads(Path(args.manifest).read_text()):
        if args.keys and item["key"] not in args.keys:
            continue
        out = Path(args.outdir) / item["key"]
        out.mkdir(parents=True, exist_ok=True)
        common = [args.python, args.plotter, item["reference"],
                  "--referenceFile", item["new"], "--name", "Without low-mass DY",
                  "--refName", "With low-mass DY", "--otherExtensions", "pdf", "png",
                  "-n", "50", "--oneSidedImpacts", "--grouping", "max",
                  "--config", str(REPO / "wremnants/utilities/styles/styles.py"),
                  "--scaleImpacts", "100", "--showNumbers", "--impactType", "global",
                  "--title", "CMS", "--subtitle", "Work in Progress", "-o", str(out)]
        if item["key"].startswith("abcd_"):
            # Show the full W A0 and Z-resummation pull intervals.
            common += ["--pullrange", "4"]
        subprocess.run(common, check=True, cwd=REPO)
        subprocess.run(common + ["--postfix", "absPullDiff", "-s", "abspull_diff", "--mode", "ungrouped"], check=True, cwd=REPO)


if __name__ == "__main__":
    main()
