"""Choose a reproducible limited Z sample, spaced over all available input files."""
import argparse
import json
from pathlib import Path


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path, help="Complete input-manifest directory")
    p.add_argument("output", type=Path)
    p.add_argument("--data", type=int, default=256)
    p.add_argument("--dy", type=int, default=40)
    args = p.parse_args()
    sizes = {"SingleMuon_2016PostVFP":args.data, "Zmumu_2016PostVFP":args.dy}
    inputs = {name:[] for name in sizes}
    for manifest in sorted(args.source.glob("*.json")):
        for name, files in json.loads(manifest.read_text()).items():
            if name in inputs:
                inputs[name].extend(files)
    frozen = {}
    for name, n in sizes.items():
        files = sorted(inputs[name])
        if len(files) != len(set(files)) or not (0 < n <= len(files)):
            raise ValueError(f"Invalid file coverage for {name}")
        frozen[name] = [files[(2*i+1)*len(files)//(2*n)] for i in range(n)]
    args.output.parent.mkdir(exist_ok=True, parents=True)
    args.output.write_text(json.dumps(frozen,indent=1)+"\n")


if __name__ == "__main__":
    main()
