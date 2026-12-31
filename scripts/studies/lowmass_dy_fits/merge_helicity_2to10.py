"""Combine raw w_z_gen_dists shards for the private low-mass DY helper.

Run in the PR worktree after sourcing setup.sh. The shard directory holds
'inputs' (absolute paths, one per line) and numbered folders with the
corresponding 'files' lists and unscaled histmaker outputs. For a pilot
supply a direct run on the same files via --reference.
"""

import argparse
import hashlib
from pathlib import Path

import h5py
import numpy as np

from wremnants.production import histmaker_tools, theory_corrections
from wums.ioutils import pickle_load_h5py as load

SAMPLE = "Zmumu2to10_2016PostVFP"
GEN = "w_z_gen_dists.hdf5"
HELPER = "w_z_helicity_xsecs.hdf5"
PREFIX = "nominal_gen_helicity_xsecs_scale"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("nshards", type=int)
    parser.add_argument("output", type=Path)
    parser.add_argument("--reference", type=Path)
    parser.add_argument("--events", type=int)
    args = parser.parse_args()
    manifest = args.directory / "inputs"
    files = manifest.read_text().splitlines()
    assert len(files) == len(set(files))
    seen = []
    total = None
    for i in range(args.nshards):
        folder = args.directory / str(i)
        paths = (folder / "files").read_text().splitlines()
        seen.extend(paths)
        with h5py.File(folder / GEN) as f:
            row = load(f[SAMPLE])
            meta = load(f["meta_info"])
            settings = meta["args"].copy()
            assert settings["noScaleToData"] and settings["maxFiles"] == -1
            assert settings["massZgenBins"] == [2, 10]
            for k in ("dataPath", "outfolder"):
                settings.pop(k)
            dataset = row["dataset"]
            stored = dataset.pop("filepaths")
            assert sorted(Path(p).name for p in stored) == sorted(
                Path(p).name for p in paths
            )
            print(i, len(paths), row["event_count"], row["weight_sum"])
            if total is None:
                total = row
                common_args = settings
                for h in total["output"].values():
                    h.get()
            else:
                assert settings == common_args and dataset == total["dataset"]
                assert row["output"].keys() == total["output"].keys()
                for k in ("event_count", "weight_sum"):
                    total[k] += row[k]
                for k, h in total["output"].items():
                    hist = h.get()
                    hist += row["output"][k].get()
    assert sorted(seen) == sorted(files)
    if args.events:
        assert total["event_count"] == args.events
    total["dataset"]["filepaths"] = files
    print("Full sample", len(files), total["event_count"], total["weight_sum"])
    inputs = {SAMPLE: total}
    histmaker_tools.scale_to_data(inputs)
    np.testing.assert_allclose(total["weight_sum"], 8514100.0)
    options = argparse.Namespace(
        **common_args,
        dataPath="/scratch/submit/cms/wmass/NanoAOD",
        outfolder=str(args.output),
        input_manifest_sha256=hashlib.sha256(manifest.read_bytes()).hexdigest(),
        merged_shards=args.nshards,
        merged_files=len(files),
        merged_events=int(total["event_count"]),
        histmaker_command=(
            "python3 scripts/histmakers/w_z_gen_dists.py --era 2016PostVFP "
            f"--filterProcs {SAMPLE} --massZgenBins 2 10 --maxFiles -1 "
            "-j 16 --forceDefaultName --noScaleToData --dataPath <shard> -o <out>"
        ),
    )
    options.noScaleToData = False
    histmaker_tools.write_analysis_output(inputs, GEN, options)
    moments = {
        "Z" + key[len(PREFIX) :]: proxy.get()
        for key, proxy in total["output"].items()
        if key.startswith(PREFIX)
    }
    assert set(moments) == {
        "Z",
        "Z_lhe",
        "Z_hardProcess",
        "Z_postShower",
        "Z_postBeamRemnants",
    }
    path = histmaker_tools.write_analysis_output(moments, HELPER, options)
    old = "wremnants-data/data/angularCoefficients/w_z_helicity_xsecs_Zmumu2to10_largeptscales.hdf5"
    with h5py.File(path) as new, h5py.File(args.reference or old) as ref:
        assert set(new) == set(ref)
        for k in moments:
            hist, orig = load(new[k]), load(ref[k])
            assert hist.axes == orig.axes
            assert hist.storage_type == orig.storage_type
            np.testing.assert_array_equal(hist.axes["massVgen"].edges, [2, 10])
            values, base = hist.values(flow=True), orig.values(flow=True)
            assert np.isfinite(values).all()
            print(k, "max difference", np.max(np.abs(values - base)))
            if args.reference:
                np.testing.assert_allclose(values, base, rtol=1e-10, atol=1e-8)
            else:
                assert not np.array_equal(values, base)
                # Check inclusive unpolarized normalization across the muR/muF grid.
                sums = (
                    lambda h: h[{"helicity": -1.0j}]
                    .values(flow=True)
                    .sum(axis=(0, 1, 2, 3))
                )
                print(k, "inclusive", sums(hist))
                np.testing.assert_allclose(sums(hist), sums(orig), rtol=0.01, atol=1e-8)
    if not args.reference:
        for edges in (None, [0.0, 10.0]):
            helper = theory_corrections.make_qcd_uncertainty_helper_by_helicity(
                is_z=True, filename=path, rebin_ptVgen=False, massVgen_edges=edges
            )
            print(edges, list(helper.tensor_axes[0]))
    print("Checked", path)


if __name__ == "__main__":
    main()
