"""Plot the conditional closest-companion |Δdz| shape with the WRemnants stack CLI."""
import argparse
from pathlib import Path
from shutil import copyfile
import subprocess
import sys
import tempfile

import h5py
import hist
import numpy as np
from wums import ioutils

from measure_z_companion_mt import DATA, DY
from z_companion_mass_stacks import STACK


# The final bin includes baseline-vetoed legs with no finite pair separation.
# Integer positioning gives each bin the same display width, including overflow.
LABELS = ["[0,\n0.02)", "[0.02,\n0.05)", "[0.05,\n0.1)", "[0.1,\n0.2)",
          "[0.2,\n0.5)", "[0.5,\n1)", "≥1 or\nnonfinite"]


def conditional_shape(joint):
    if joint.axes.name != ("passIso", "dzOS", "dzSS") or joint.axes["dzOS"].size != 8:
        raise ValueError("Expected eight exclusive OS bins, with no original veto in bin 7")
    counts = joint[{"passIso": 1, "dzSS": hist.sum}]
    y, variance = counts.values()[:7], counts.variances()[:7]
    total = y.sum()
    if total <= 0:
        raise ValueError("Empty baseline OS veto sample")
    np.testing.assert_allclose(total + counts.values()[7], counts.sum(flow=True).value)

    f = y / total
    # Each exclusive numerator is contained in the common weighted denominator.
    sigma2 = ((1. - f)**2 * variance + f**2 * (variance.sum() - variance)) / total**2
    out = hist.Hist(hist.axis.Integer(0, len(LABELS), name="dzBin", flow=False),
                    storage=hist.storage.Weight())
    out.view().value[:] = 100. * f
    out.view().variance[:] = 100.**2 * sigma2
    return out


def prepare(source, dest):
    curves = {}
    with h5py.File(source, "r") as src, h5py.File(dest, "w") as dst:
        meta = ioutils.pickle_load_h5py(src["meta_info"])
        meta["shape_source"] = str(source.resolve())
        meta["shape_definition"] = ("Isolated, trigger-matched Z leg with at least one OS loose KF "
                                    "companion at dR<1 and m<12 GeV. Minimum |Δdz| in cm. "
                                    "Last interval includes nonfinite-only matches. Data raw, pole DY "
                                    "nominal, normalized independently to 100% of baseline-vetoed legs.")
        for sample in (DATA, DY):
            raw = ioutils.pickle_load_h5py(src[sample])
            record = dict(dataset=dict(raw["dataset"], xsec=None), weight_sum=raw["weight_sum"],
                          event_count=raw["event_count"], output={})
            if sample == DATA:
                record["lumi"] = raw["lumi"]
            for charge in ("plus", "minus"):
                name = f"zcomp_{charge}_dz"
                joint = raw["output"][name].get()
                if sample == DATA:
                    np.testing.assert_array_equal(joint.values(), raw["output"][name + "_raw"].get().values())
                    np.testing.assert_array_equal(joint.values(), joint.variances())
                h = conditional_shape(joint)
                curves[sample, charge] = h
                record["output"][name] = ioutils.H5PickleProxy(h)
            ioutils.pickle_dump_h5py(sample, record, dst)
        ioutils.pickle_dump_h5py("meta_info", meta, dst)
    return curves


def render(source, folder):
    folder.mkdir(parents=True, exist_ok=True)
    normalized = folder / "mz_dilepton_dz_shapes.hdf5"
    curves = prepare(source, normalized)
    for charge, symbol in (("plus", "+"), ("minus", "-")):
        data, mc = (curves[sample, charge] for sample in (DATA, DY))
        if (mc.values() <= 0.).any():
            raise ValueError(f"{charge} has an empty DY denominator for the shape ratio")
        ratio = data.values() / mc.values()
        ratio_sigma = np.sqrt(data.variances() + ratio**2 * mc.variances()) / mc.values()
        ymax = max(np.max(h.values() + np.sqrt(h.variances())) for h in (data, mc))
        # Allow room for the framework's asymmetric bars in sparsely populated bins.
        rmin = max(0., min(.8, np.min(ratio - 1.6 * ratio_sigma) - .07))
        rmax = max(1.2, np.max(ratio + 1.6 * ratio_sigma) + .07)
        name = f"zcomp_{charge}_dz"
        xlabel = rf"Minimum $|\Delta d_z|$ [cm], isolated $\mu^{symbol}$, OS companion"
        with tempfile.TemporaryDirectory() as tmp:
            subprocess.run([sys.executable, str(STACK), str(normalized), "-o", tmp, "-f", "plots",
                            "-n", name, "--hists", "dzBin", "--selection", "none",
                            "--procFilters", "Data", "Zmumu", "--fineGroups",
                            "--binLabels", *LABELS, "--customXlabel", xlabel,
                            "--customYlabel", "Vetoed Z legs / bin [%]",
                            "--rlabel", "Data / Z MC", "--noBinWidthNorm",
                            "--customFigureWidth", "1.5", "--logoPos", "0", "--cmsDecor", "Internal",
                            "--legSize", "16", "--extraTextLoc", ".04", ".94",
                            "--ylim", "0", str(1.3*ymax), "--rrange", str(rmin), str(rmax)], check=True)
            for ext in ("pdf", "png", "log"):
                [out] = (Path(tmp) / "plots").glob("*." + ext)
                copyfile(out, folder / f"dz_{charge}_OS.{ext}")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("input", type=Path)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    render(args.input, args.output)
