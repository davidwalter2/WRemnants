#!/usr/bin/env python3
"""Replay the saved histogram selection on its exact low-mass DY input files.

Run inside the WRemnants environment on a compute host. This changes only
histogram bookkeeping and execution size, not the saved nominal selection.
"""

import argparse
import json
from pathlib import Path
import runpy
import sys


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", required=True, type=Path)
    parser.add_argument("--outdir", required=True, type=Path)
    parser.add_argument("--threads", type=int, default=16)
    parser.add_argument("--files", type=int, default=-1)
    parser.add_argument("--postfix", default="recoStudy")
    parser.add_argument("--snapshot", action="store_true")
    parser.add_argument("--snapshot-filter", default="")
    args = parser.parse_args()
    if args.files == 0 or args.files < -1 or args.threads < 1:
        parser.error("files must be -1 or positive; threads must be positive")

    inputs = json.loads(args.inputs.read_text())
    files = inputs["filepaths"]
    if args.files > 0:
        count = min(args.files, len(files))
        # Spread pilot files across the frozen list, without changing full runs.
        files = [files[i * len(files) // count] for i in range(count)]
    repo = Path(__file__).resolve().parents[3]
    histmaker = repo / "scripts/histmakers/mw_with_mu_eta_pt.py"
    args.outdir.mkdir(parents=True, exist_ok=True)
    selected_inputs = dict(inputs, filepaths=files)
    selected_inputs["execution"] = vars(args) | {
        "inputs": str(args.inputs), "outdir": str(args.outdir),
        "nominal_only_bookkeeping": True,
    }
    (args.outdir / f"inputs_{args.postfix}.json").write_text(
        json.dumps(selected_inputs, indent=2) + "\n"
    )

    sys.argv = [str(histmaker), "--filterProcs", inputs["dataset"],
                "--maxFiles", str(len(files)), "-j", str(args.threads),
                "-o", str(args.outdir), "--postfix", args.postfix,
                "--onlyMainHistograms", "--noAuxiliaryHistograms",
                "--mcStatFolds", "1", "--lowMassMuonRecoStudy", "--noScaleToData"]
    if args.snapshot:
        snapshot = args.outdir / f"reco_events_{args.postfix}.root"
        if snapshot.exists():
            raise FileExistsError(f"Refusing to replace existing event snapshot: {snapshot}")
        sys.argv += ["--lowMassMuonRecoSnapshot", str(snapshot)]
        if args.snapshot_filter:
            sys.argv += ["--lowMassMuonRecoSnapshotFilter", args.snapshot_filter]

    import narf
    from wremnants.production.datasets import dataset_tools
    from wremnants.utilities import parsing

    dataset = narf.Dataset(name=inputs["dataset"], filepaths=files,
                           xsec=inputs["xsec_pb"], group="Zmumu")
    dataset_tools.getDatasets = lambda **kwargs: [dataset]
    saved_defaults = dict(inputs["metadata_args"])
    saved_defaults.update(recoilUnc=False, appendOutputFile="",
                          sequentialEventLoops=False, forceDefaultName=False)
    original_common_parser = parsing.common_parser

    def replay_parser(analysis_label=""):
        configured, initargs = original_common_parser(analysis_label)
        original_parse = configured.parse_args

        def parse_saved_defaults(args=None, namespace=None):
            configured.set_defaults(**saved_defaults)
            return original_parse(args, namespace)

        configured.parse_args = parse_saved_defaults
        return configured, initargs

    parsing.common_parser = replay_parser
    print(f"Replaying {len(files)} frozen files with {args.threads} threads", flush=True)
    runpy.run_path(str(histmaker), run_name="__main__")


if __name__ == "__main__":
    main()
