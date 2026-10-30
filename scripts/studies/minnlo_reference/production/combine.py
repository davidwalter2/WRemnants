"""Combine the per-sample MiNNLO DY helicity reference histograms (raw sums, --noScaleToData) into one
reference histogram for make_theory_corr.py.

The m > 50 GeV range uses the NanoAOD samples only (by default mumu; Z -> tautau with --withTauTau): they are
produced with the same gridpack as the analysis samples. All default inputs are the local custom NanoAOD, which stores
the GenPart kinematics at full precision; the DAS samples (official NanoAOD, 8-bit mantissa) are only added with
--withDAS10to50 / --withEE10to50, for studies. The NanoGen PDFExt_2WVars samples come from a separately
integrated gridpack whose sign-weighted spectra differ by 0.1-0.3% (upper-bound excess weights dropped by the sign
weights, plus residual generator-level differences); --withNanoGen adds them for studies only.

Within a generator mass range the samples have identical generator settings and share one normalization:
H_g = sum_k H_k, W_g = sum_k weight_sum_k. The mass ranges are stitched:
    H = H_50 + sum_{g != 50} H_g * (xsec_g / W_g) * (W_50 / xsec_50),
stored as 'Zmumu_13TeVGen' with weight_sum W_50 and xsec xsec_50, so that the reader of make_theory_corr.py
(hist * xsec / weight_sum) returns the cross section per bin directly. The pre-FSR boson distributions are lepton
flavour independent, so the ee and mumu samples are combined.

Checks: complete file chunks per sample, processed events equal to the generator event counts, and the
consistency of the m > 50 samples (NanoGen mumu, NanoGen ee, NanoAOD mumu) with each other.
Run in the WRemnants environment:  python3 combine.py --out minnlo_dy_helicity_ref.hdf5 [--withEE10to50]
"""

import argparse
import glob
import json
import os
import re

import h5py
import hist
import numpy as np

from wums import ioutils

TOP = "/work/submit/david_w/minnlo_ref_hists/production"
EXPECTED_EVENTS = {
    "Zmumu_NanoGenPDFExt2WVars": 4861591667,
    "Zee_NanoGenPDFExt2WVars": 4805407636,
    "ZmumuNanoAOD_MiNNLO": 973369631,
    "Zmumu10to50local_MiNNLO": 745407295,
    "Zmumu10to50DAS_MiNNLO": 77650428,
    "Zee10to50DAS_MiNNLO": 160610961,
    "Zmumu2to10_MiNNLO": 106438822,
    "ZtautauNanoAOD_MiNNLO": 1169399228
    - 93958,  # one corrupt file skipped (run_tautau.sh)
    "Zmumu2016PostVFP_MiNNLO": 297324977,
    "Zmumu10to50_2016PostVFP_MiNNLO": 688802757,
    "Ztautau2016PostVFP_MiNNLO": 148941820,
    "Ztautau10to50_2016PostVFP_MiNNLO": 19995909,
}
NANOGEN_M50 = ["Zmumu_NanoGenPDFExt2WVars", "Zee_NanoGenPDFExt2WVars"]
# sample sets of the references made of exactly the events of the 2016 postVFP analysis samples
SETS_2016 = {
    "2016mumu": {
        "m50": ["Zmumu2016PostVFP_MiNNLO"],
        "m10to50": ["Zmumu10to50_2016PostVFP_MiNNLO"],
        "m2to10": ["Zmumu2to10_MiNNLO"],
    },
    # the private 10-50 GeV tautau sample (Ztautau10to50_2016PostVFP_MiNNLO) is not used in the analysis for now
    "2016tautau": {"m50": ["Ztautau2016PostVFP_MiNNLO"]},
}
GROUPS = {
    "m50": ["ZmumuNanoAOD_MiNNLO"],
    "m10to50": ["Zmumu10to50local_MiNNLO"],
    "m2to10": ["Zmumu2to10_MiNNLO"],
}


def load_sample(sample):
    dirs = sorted(glob.glob(f"{TOP}/{sample}/chunk_*of*"))
    if not dirs:
        raise RuntimeError(f"no output for {sample}")
    nchunks = {int(re.search(r"of(\d+)$", d).group(1)) for d in dirs}
    if len(nchunks) != 1:
        raise RuntimeError(f"{sample}: mixed chunkings {nchunks}")
    n = nchunks.pop()
    found = sorted(int(re.search(r"chunk_(\d+)of", d).group(1)) for d in dirs)
    files = [glob.glob(f"{d}/*.hdf5") for d in dirs]
    missing = [k for k, f in zip(found, files) if len(f) != 1] + sorted(
        set(range(n)) - set(found)
    )
    if missing:
        raise RuntimeError(f"{sample}: missing chunks {missing} of {n}")
    h = None
    wsum = 0.0
    nev = 0.0
    xsec = None
    for (f,) in files:
        with h5py.File(f, "r") as fh:
            r = ioutils.pickle_load_h5py(fh[sample])
            hh = r["output"]["nominal_gen"].get()
        h = hh if h is None else h + hh
        wsum += r["weight_sum"]
        nev += r["event_count"]
        x = r["dataset"]["xsec"]
        if xsec is not None and x != xsec:
            raise RuntimeError(f"{sample}: inconsistent xsec {x} vs {xsec}")
        xsec = x
    return dict(hist=h, weight_sum=wsum, event_count=nev, xsec=xsec, nchunks=n)


def norm(s):
    """cross section per bin in pb"""
    return s["hist"] * (s["xsec"] / s["weight_sum"])


# consistency windows per generator mass group: (lo, hi) of the pT, |Y| and A_i comparisons, (lo, hi) of the mass
# spectrum (None: no upper limit)
CONSISTENCY_WINDOWS = {
    "m50": ((60, 120), (50, None)),
    "m10to50": ((10, 50), (10, 50)),
    "m2to10": ((2, 10), (2, 10)),
}


def consistency_projections(window, mrange):
    lo, hi = window
    mlo, mhi = mrange
    mwin = slice(hist.loc(lo), hist.loc(hi), sum)
    return {
        f"UL pT spectrum {lo}<m<{hi} |Y|<2.5": {
            "massVgen": mwin,
            "absYVgen": slice(None, hist.loc(2.5), sum),
            "chargeVgen": sum,
        },
        f"UL |Y| spectrum {lo}<m<{hi} pT<60": {
            "massVgen": mwin,
            "ptVgen": slice(None, hist.loc(60), sum),
            "chargeVgen": sum,
        },
        f"UL mass spectrum {mlo}<m<{mhi or 'inf'} |Y|<2.5": {
            "massVgen": slice(hist.loc(mlo), hist.loc(mhi) if mhi else None),
            "absYVgen": slice(None, hist.loc(2.5), sum),
            "ptVgen": sum,
            "chargeVgen": sum,
        },
    }


def consistency(samples, names, window=(60, 120), mrange=(50, None)):
    """chi2 between the normalized samples: UL pT, |Y| and mass spectra, and inclusive A_i in the mass window"""
    out = {}
    hs = {n: norm(samples[n]) for n in names}
    for label, sel in consistency_projections(window, mrange).items():
        proj = {n: h[sel] for n, h in hs.items()}  # projected axis x helicity
        for i, a in enumerate(names):
            for b in names[i + 1 :]:
                va, vb = proj[a].values()[:, 0], proj[b].values()[:, 0]
                ea, eb = proj[a].variances()[:, 0], proj[b].variances()[:, 0]
                ok = (ea > 0) & (eb > 0)
                chi2 = float(np.sum((va[ok] - vb[ok]) ** 2 / (ea[ok] + eb[ok])))
                out[f"{a} vs {b}: {label}"] = dict(chi2=chi2, ndf=int(ok.sum()))
    incl = {}
    lo, hi = window
    for n, h in hs.items():
        t = h[
            {
                "massVgen": slice(hist.loc(lo), hist.loc(hi), sum),
                "absYVgen": sum,
                "ptVgen": sum,
                "chargeVgen": sum,
            }
        ]
        v, e = t.values(), t.variances()
        incl[n] = dict(
            sigma_UL_pb=float(v[0]),
            rel_err=float(np.sqrt(e[0]) / v[0]),
            A=[float(x) for x in v[1:] / v[0]],
            A_err=[
                float(x) for x in np.sqrt(e[1:] + (v[1:] / v[0]) ** 2 * e[0]) / v[0]
            ],
        )
    out[f"inclusive {lo}<m<{hi}"] = incl
    return out


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--out", required=True)
    p.add_argument(
        "--set",
        default="run2",
        choices=["run2", *SETS_2016],
        help="run2: the Run 2 NanoAOD samples (options below); 2016mumu / 2016tautau: exactly the 2016 "
        "postVFP analysis samples",
    )
    p.add_argument(
        "--name",
        default="Zmumu_13TeVGen",
        help="dataset name of the combined histogram in the output",
    )
    # The DAS samples are official NanoAOD, which stores GenPart pt, eta and phi with an 8-bit mantissa; the local
    # custom NanoAOD has full precision. Their pre-FSR boson is therefore smeared, and they are for studies only.
    p.add_argument(
        "--withDAS10to50",
        action="store_true",
        help="include the mumu 10-50 GeV DAS samples (studies only)",
    )
    p.add_argument(
        "--withEE10to50",
        action="store_true",
        help="include the ee 10-50 GeV DAS samples (studies only)",
    )
    p.add_argument(
        "--withTauTau",
        action="store_true",
        help="include the Z -> tautau NanoAOD samples (m > 50)",
    )
    p.add_argument(
        "--withNanoGen",
        action="store_true",
        help="include the NanoGen PDFExt_2WVars samples (m > 50; different gridpack, studies only)",
    )
    a = p.parse_args()
    if a.set != "run2" and (
        a.withDAS10to50 or a.withEE10to50 or a.withTauTau or a.withNanoGen
    ):
        raise ValueError("the --with* options only apply to --set run2")
    groups = {
        k: list(v) for k, v in (GROUPS if a.set == "run2" else SETS_2016[a.set]).items()
    }
    if a.withEE10to50:
        groups["m10to50"].append("Zee10to50DAS_MiNNLO")
    if a.withDAS10to50:
        groups["m10to50"].append("Zmumu10to50DAS_MiNNLO")
    if a.withTauTau:
        groups["m50"].append("ZtautauNanoAOD_MiNNLO")
    if a.withNanoGen:
        groups["m50"] += NANOGEN_M50
    samples = {s: load_sample(s) for g in groups.values() for s in g}
    report = {"samples": {}, "groups": {}}
    bad = []
    for s, d in samples.items():
        exp = EXPECTED_EVENTS[s]
        report["samples"][s] = dict(
            event_count=d["event_count"],
            expected=exp,
            weight_sum=d["weight_sum"],
            xsec=d["xsec"],
            nchunks=d["nchunks"],
        )
        if int(round(d["event_count"])) != exp:
            bad.append(f"{s}: processed {d['event_count']:.0f} events, expected {exp}")
    if bad:
        raise RuntimeError("event count check failed:\n" + "\n".join(bad))
    g = {}
    for name, members in groups.items():
        xs = {samples[s]["xsec"] for s in members}
        if len(xs) != 1:
            raise RuntimeError(f"group {name}: different xsec {xs}")
        h = samples[members[0]]["hist"].copy()
        for s in members[1:]:
            h = h + samples[s]["hist"]
        g[name] = dict(
            hist=h,
            weight_sum=sum(samples[s]["weight_sum"] for s in members),
            xsec=xs.pop(),
            event_count=sum(samples[s]["event_count"] for s in members),
        )
        report["groups"][name] = dict(
            members=members,
            weight_sum=g[name]["weight_sum"],
            xsec=g[name]["xsec"],
            event_count=g[name]["event_count"],
        )
    ref = g["m50"]
    H = ref["hist"].copy()
    for name, d in g.items():
        if name == "m50":
            continue
        H = H + d["hist"] * (
            (d["xsec"] / d["weight_sum"]) * (ref["weight_sum"] / ref["xsec"])
        )
    report["consistency"] = {
        name: consistency(samples, members, *CONSISTENCY_WINDOWS[name])
        for name, members in groups.items()
        if len(members) > 1
    }
    entry = dict(
        dataset=dict(
            name=a.name,
            xsec=ref["xsec"],
            is_data=False,
            group=a.name.split("_")[0],
            combined_from={k: v for k, v in groups.items()},
        ),
        weight_sum=ref["weight_sum"],
        event_count=sum(d["event_count"] for d in g.values()),
        output={"nominal_gen": H},
    )
    with h5py.File(a.out, "w") as f:
        ioutils.pickle_dump_h5py(a.name, entry, f)
        ioutils.pickle_dump_h5py(
            "meta_info", dict(description=__doc__, report=report), f
        )
    json.dump(report, open(os.path.splitext(a.out)[0] + "_report.json", "w"), indent=1)
    print(json.dumps(report["samples"], indent=1))
    for group, res in report["consistency"].items():
        for k, v in res.items():
            if k.startswith("inclusive"):
                for n, x in v.items():
                    print(
                        f"[{group}] {n}: sigma_UL({k.split()[1]}) = {x['sigma_UL_pb']:.3f} pb +- "
                        f"{100*x['rel_err']:.3f}%, A0 {x['A'][0]:.5f}+-{x['A_err'][0]:.5f}, "
                        f"A4 {x['A'][4]:.5f}+-{x['A_err'][4]:.5f}"
                    )
            else:
                print(f"[{group}] {k}: chi2/ndf = {v['chi2']:.1f}/{v['ndf']}")
    print("wrote", a.out)


if __name__ == "__main__":
    main()
