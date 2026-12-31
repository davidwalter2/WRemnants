#!/usr/bin/env python3
"""Run the dilepton --zCompanionVeto mode, optionally with frozen shard inputs."""
import argparse
import json
import os
from pathlib import Path
import runpy
import sys


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--files-json", type=Path, help="JSON object mapping datasets to input files")
    idx = sys.argv.index("--") if "--" in sys.argv else len(sys.argv)
    args = parser.parse_args(sys.argv[1:idx])
    histmaker = Path(os.environ["WREM_BASE"]) / "scripts/histmakers/mz_dilepton.py"
    sys.argv = [str(histmaker), *sys.argv[idx+1:], "--zCompanionVeto", "--noScaleToData"]
    if args.files_json:
        from wremnants.production.datasets import dataset_tools
        inputs = json.loads(args.files_json.read_text())
        get_catalog = dataset_tools.getDatasets
        def get_shard(**kwargs):
            # Resolve central xsec, era and certified JSON/lumi files from the
            # same catalogue as the histmaker. The manifest owns the file list.
            datasets = get_catalog(**kwargs)
            selected = [d for d in datasets if d.name in inputs]
            if {d.name for d in selected} != set(inputs):
                raise ValueError("Manifest contains a sample missing from the selected catalogue")
            for dataset in selected:
                files = inputs[dataset.name]
                if not files or not isinstance(files, list) or len(set(files)) != len(files):
                    raise ValueError(f"Invalid input list for {dataset.name}")
                dataset.filepaths = files
            return selected
        dataset_tools.getDatasets = get_shard
    runpy.run_path(str(histmaker), run_name="__main__")


if __name__ == "__main__":
    main()
