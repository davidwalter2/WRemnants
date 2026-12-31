#!/usr/bin/env python3
"""Nominal prefit six-region yields, including the initialized ABCD fake model.

Reads only small nominal arrays and the cubic smoothing coefficients. The Fake
column of hnorm is a unit template with the nominal SR correction applied, so
its physical yield must be reconstructed by multiplying the model evaluated from
the saved initial_params_SmoothExtendedABCDIsoMT_Fake_ch0 bundle.
"""
import argparse
import csv
import json
from pathlib import Path

import h5py
import hdf5plugin  # noqa: F401
import numpy as np
from wums import ioutils

REGIONS = [("Bx", 0, 0), ("B", 0, 1), ("D (SR)", 0, 2),
           ("Ax", 1, 0), ("A", 1, 1), ("C", 1, 2)]
Z_COMPONENTS = {
    "DY 10–50 GeV": ["Zmumu10to50_2016PostVFP"],
    "Z >50 GeV": ["Zmumu_2016PostVFP", "Ztautau_2016PostVFP"],
    "DY 2–10 GeV": ["Zmumu2to10_2016PostVFP"],
}


def split_z_yields(output, filename):
    """Resolve the saved aggregate Z yields using the extended nominal histograms."""
    components = {}
    with h5py.File(filename, "r") as source:
        lumi = float(ioutils.pickle_load_h5py(source["SingleMuon_2016PostVFP"])["lumi"])
        available_z = {name for name in source if name.startswith(("Zmumu", "Ztautau"))}
        expected_z = {name for members in Z_COMPONENTS.values() for name in members}
        if available_z != expected_z:
            raise ValueError(f"Unexpected Z dataset membership: {available_z ^ expected_z}")
        for label, members in Z_COMPONENTS.items():
            values = np.zeros(len(REGIONS))
            for name in members:
                result = ioutils.pickle_load_h5py(source[name])
                nominal = result["output"]["nominal"].get().project("relIso", "mt")
                assert nominal.axes["relIso"].size == 2 and nominal.axes["mt"].size == 3
                for axis in nominal.axes:
                    expected_edges = [float(edge) for edge in output["axes"][axis.name]]
                    np.testing.assert_allclose(axis.edges, expected_edges, rtol=0, atol=0)
                scale = (lumi * 1000 * result["dataset"]["xsec"]
                         * result.get("gen_filter_eff", 1) / result["weight_sum"])
                values += np.array([nominal.values()[iso, mt] for _, iso, mt in REGIONS]) * scale
            components[label] = values.tolist()
    reference = dict(components, **{"DY 2–10 GeV": [0.] * len(REGIONS)})
    residuals = {}
    for sample, split in (("reference", reference), ("new", components)):
        total = np.sum(list(split.values()), axis=0)
        np.testing.assert_allclose(total, output[sample]["Z"], rtol=1e-11, atol=1e-7)
        residuals[sample] = float(np.max(np.abs(total - output[sample]["Z"])))
    np.testing.assert_allclose(components["DY 2–10 GeV"], output["low_mass_DY"], rtol=1e-11, atol=1e-7)
    output["z_mass_components"] = {"reference": reference, "new": components}
    output["z_mass_split_provenance"] = {
        "source_histograms": str(filename), "members": Z_COMPONENTS,
        "data_lumi_fb": lumi, "max_absolute_sum_residual": residuals,
        "definition": "Z >50 GeV includes the saved dimuon and ditau samples; DY 10–50 and DY 2–10 are dimuon samples.",
    }


def read(dataset):
    value = dataset[...]
    return value.reshape(dataset.attrs["original_shape"]) if "original_shape" in dataset.attrs else value


def yields(filename):
    with h5py.File(filename, "r") as source:
        meta = ioutils.pickle_load_h5py(source["meta"])
        axes = meta["channel_info"]["ch0"]["axes"]
        assert [a.name for a in axes] == ["eta", "pt", "charge", "relIso", "mt"]
        shape = tuple(a.size for a in axes)
        procs = [p.decode() if isinstance(p, bytes) else str(p) for p in source["hprocs"][...]]
        norm = read(source["hnorm"]).reshape(*shape, len(procs))
        data = read(source["hdata_obs"]).reshape(shape)
        fake_idx = procs.index("Fake")
        assert np.isfinite(norm[..., fake_idx]).all() and (norm[..., fake_idx] >= 0).all()
        bundle = source["auxiliary/initial_params_SmoothExtendedABCDIsoMT_Fake_ch0"]
        order = int(read(bundle["order"]))
        outer_shape = tuple(read(bundle["outer_shape"]))
        assert outer_shape == (shape[0], shape[2])
        pt = axes[1]
        xx = 2 * (pt.centers - pt.edges[0]) / (pt.edges[-1] - pt.edges[0]) - 1
        basis = np.polynomial.chebyshev.chebvander(xx, order).T
        params = read(bundle["params"]).reshape(5, np.prod(outer_shape), order + 1)
        log_values = np.matmul(params, basis).reshape(5, *outer_shape, pt.size)
        a, b, c, ax, bx = log_values
        d = c + ax + 2*b - bx - 2*a
        model_logs = {"A": a, "B": b, "C": c, "Ax": ax, "Bx": bx, "D (SR)": d}
        for name, iso, mt in REGIONS:
            norm[:, :, :, iso, mt, fake_idx] *= np.exp(model_logs[name]).transpose(0, 2, 1)
        result = {p: [float(norm[:, :, :, iso, mt, i].sum()) for _, iso, mt in REGIONS]
                  for i, p in enumerate(procs)}
        result["Total prediction"] = [float(norm[:, :, :, iso, mt, :].sum()) for _, iso, mt in REGIONS]
        result["Data"] = [float(data[:, :, :, iso, mt].sum()) for _, iso, mt in REGIONS]
        return result, {
            a.name: [float(edge) if np.isfinite(edge) else ("+inf" if edge > 0 else "-inf")
                     for edge in a.edges]
            for a in axes
        }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--reference")
    p.add_argument("--new")
    p.add_argument("--existing-yields", type=Path, help="Reuse a saved nominal-yield calculation")
    p.add_argument("--histograms", type=Path, help="Extended histogram file used to split Z by mass")
    p.add_argument("--outdir", type=Path)
    args = p.parse_args()
    if args.existing_yields:
        if args.reference or args.new:
            p.error("Use --existing-yields or the --reference/--new pair")
        output = json.loads(args.existing_yields.read_text())
    else:
        if not args.reference or not args.new:
            p.error("Provide --existing-yields or both --reference and --new")
        old, axes = yields(args.reference)
        new, new_axes = yields(args.new)
        assert axes == new_axes
        output = {"regions": [n for n, _, _ in REGIONS], "axes": axes,
                  "definition": "Nominal prompt templates and saved initial ABCD smoothing parameters, before fitting; not the optimizer warm-start snapshot.",
                  "reference": old, "new": new,
                  "low_mass_DY": (np.array(new["Z"]) - old["Z"]).tolist(),
                  "source_reference": args.reference, "source_new": args.new}
    if args.histograms:
        split_z_yields(output, args.histograms)
    if args.outdir:
        args.outdir.mkdir(parents=True, exist_ok=True)
        (args.outdir / "prefit_region_yields.json").write_text(json.dumps(output, indent=2, allow_nan=False) + "\n")
        with (args.outdir / "prefit_region_yields.csv").open("w") as f:
            writer = csv.writer(f)
            writer.writerow(["sample", "process", *output["regions"]])
            for sample in ("reference", "new"):
                for proc, values in output[sample].items():
                    if proc == "Z" and "z_mass_components" in output:
                        for label, component in output["z_mass_components"][sample].items():
                            writer.writerow([sample, label, *component])
                    else:
                        writer.writerow([sample, proc, *values])
            writer.writerow(["difference", "DY 2-10 GeV", *output["low_mass_DY"]])
    for sample in ("reference", "new"):
        print(sample)
        print("Process | " + " | ".join(output["regions"]))
        for proc, values in output[sample].items():
            print(proc + " | " + " | ".join(f"{v:,.0f}" for v in values))
    print("DY 2-10 GeV | " + " | ".join(f"{v:,.0f}" for v in output["low_mass_DY"]))


if __name__ == "__main__":
    main()
