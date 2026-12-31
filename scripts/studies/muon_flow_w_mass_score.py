"""Project matched W resolution templates onto the archived W mass-shape direction.

The W object study has a simpler selection than the full W analysis. The score
is an external, fixed direction, centered separately in each eta/charge bin
on the common 26–56 GeV range. Its projection is a template diagnostic.
"""

import argparse
import json
from pathlib import Path

import h5py
import hdf5plugin  # noqa: F401
import numpy as np
from wums import ioutils

from muon_flow_w_object_cdf import PT, ETA


REFERENCE = Path("/ceph/submit/data/user/d/david_w/WMassAnalysis/rabbit_results/261203_mwSplines/"
                 "WMass_eta_pt_charge_mcStatFolds2/WMass.hdf5")
METHODS = ("flow", "onnx", "hybrid", "object", "object10", "cdf", "cdf10")


def load_score(path):
    with h5py.File(path) as f:
        channels = ioutils.pickle_load_h5py(f["meta"])["channel_info"]
        ch, = channels.values()
        axes = ch["axes"]
        if [a.name for a in axes] != ["eta", "pt", "charge"] or ch["flow"]:
            raise ValueError("Unexpected axes or flow bins in W signal tensor")
        np.testing.assert_allclose(axes[0].edges, ETA, atol=1e-12)
        np.testing.assert_allclose(axes[1].edges[:len(PT)], PT)
        np.testing.assert_allclose(axes[2].edges, [-2., 0., 2.])
        shape = tuple(a.size for a in axes)
        w = f["hprocs"].asstr()[...].tolist().index("W")
        m = f["hsysts"].asstr()[...].tolist().index("massShiftW100MeV")
        nb, nproc, nsyst = f["hlogk"].attrs["original_shape"]
        if nb != np.prod(shape):
            raise ValueError("Binning of W tensor differs from the metadata")
        raw = f["hlogk"][w*nsyst + m::nproc*nsyst].reshape(shape)[:, :len(PT)-1, :]
        norm = f["hnorm"][w::nproc].reshape(shape)[:, :len(PT)-1, :]
    score = raw - ((raw * norm).sum(axis=1) / norm.sum(axis=1))[:, None, :]
    return score.transpose(2, 0, 1)


def file_sums(path, cdf, score, extras):
    with np.load(path) as h, np.load(cdf) as c:
        if str(h["source_uuid"]) != str(c["source_uuid"]):
            raise ValueError(f"Wrong CDF template for {path}")
        nom = h["nominal"].sum(axis=0)
        widths = {"cdf": "delta", "cdf10": "amp_delta"}
        numer = {k: 100 * np.einsum("abp,abpv->v", score,
                 (c[widths[k]] if k in widths else h[k]).sum(axis=0)) for k in METHODS}
        for method in extras:
            with np.load(path.parent.parent / method / path.name) as extra:
                if str(extra["source_uuid"]) != str(h["source_uuid"]):
                    raise ValueError(f"Wrong {method} template for {path}")
                numer[method] = 100 * np.einsum("abp,abpv->v", score, extra["delta"].sum(axis=0))
        denom = float(np.sum(nom * score**2))
        nominal_agreement = float(100 * np.sum(score * (c["nominal"].sum(axis=0) - nom)))
        return dict(denom=denom, numer=numer, nominal_agreement=nominal_agreement,
                    uuid=str(h["source_uuid"]), events=int(h["selected"]))


def rms(x):
    return float(np.sqrt(np.mean(np.square(x))))


def summary(parts):
    denom = sum(p["denom"] for p in parts)
    proj = {k: sum(p["numer"][k] for p in parts) / denom for k in parts[0]["numer"]}
    metrics = {}
    for group, sl in (("c", slice(0, 24)), ("mostly_a", slice(24, 48)),
                       ("mostly_b", slice(48, 72)), ("all", slice(None))):
        ref = proj["cdf"][sl]
        metrics[group] = {"reference_rms": rms(ref)}
        for k in proj:
            x = proj[k][sl]
            metrics[group][k] = {"rms": rms(x), "rms_error": rms(x-ref),
                                 "correlation": float(np.corrcoef(ref,x)[0,1])}
        metrics[group]["hybrid_minus_onnx_rms_error"] = (metrics[group]["hybrid"]["rms_error"] -
                                                         metrics[group]["onnx"]["rms_error"])
        if "binavg" in proj:
            metrics[group]["binavg_minus_onnx_rms_error"] = (metrics[group]["binavg"]["rms_error"] -
                                                             metrics[group]["onnx"]["rms_error"])
    return dict(projections={k: v.tolist() for k,v in proj.items()}, groups=metrics,
                nominal_cdf_minus_observed_MeV=sum(p["nominal_agreement"] for p in parts)/denom)


def aggregate(parts):
    result = summary(parts)
    deletes = [summary(parts[:i]+parts[i+1:]) for i in range(len(parts))]

    def se(vals):
        return np.std(vals, axis=0) * np.sqrt(len(parts)-1)

    result["nominal_cdf_minus_observed_se_MeV"] = float(se([d["nominal_cdf_minus_observed_MeV"] for d in deletes]))
    methods = result["projections"]
    result["per_mode_se_MeV"] = {k: se([d["projections"][k] for d in deletes]).tolist() for k in methods}
    result["per_mode_residual_se_MeV"] = {k: se([np.subtract(d["projections"][k],d["projections"]["cdf"])
                                                  for d in deletes]).tolist() for k in methods}
    for group, metrics in result["groups"].items():
        for k in methods:
            metrics[k]["rms_error_se"] = float(se([d["groups"][group][k]["rms_error"] for d in deletes]))
        metrics["hybrid_minus_onnx_rms_error_se"] = float(se([d["groups"][group]["hybrid_minus_onnx_rms_error"]
                                                               for d in deletes]))
        if "binavg" in methods:
            metrics["binavg_minus_onnx_rms_error_se"] = float(se([d["groups"][group]["binavg_minus_onnx_rms_error"]
                                                                 for d in deletes]))
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--study", type=Path, required=True)
    p.add_argument("--tensor", type=Path, default=REFERENCE)
    p.add_argument("--files", type=int, default=4)
    p.add_argument("--extra", choices=("binavg","splines"), action="append", default=[])
    args = p.parse_args()
    if args.files < 2:
        p.error("at least two independent files per charge are needed for the jackknife")
    score = load_score(args.tensor)
    out = {"tensor": str(args.tensor), "pt_edges": PT.tolist(), "unit": "MeV per unit resolution nuisance"}
    for charge in ("plus", "minus"):
        base = args.study / "w" / charge
        parts = []
        for i in range(1, args.files+1):
            path, = (base / "folds").glob(f"NanoV9MCPostVFP_{i}_*.npz")
            parts.append(file_sums(path, base/"cdf"/path.name, score, args.extra))
        if len(set(p["uuid"] for p in parts)) != len(parts):
            raise ValueError("Duplicate W source UUID")
        out[charge] = dict(aggregate(parts), files=[p["uuid"] for p in parts],
                           selected=sum(p["events"] for p in parts))
    output = args.study / "w" / "mass_score.json"
    output.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
    print(output, flush=True)


if __name__ == "__main__":
    main()
