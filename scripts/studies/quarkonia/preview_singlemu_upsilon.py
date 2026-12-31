"""Audit the archived single-muon dimuon mass–pT histogram before the four-process unfolding."""

import argparse
import csv
from pathlib import Path

import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mplhep as hep
import numpy as np
from wums import ioutils, output_tools, plot_tools

from plot_upsilon_unfolding import REPO, source_diff
from validate_unfolded_mz import BASE


STEM = "prefit_reco_pt"
GROUPS = ["Other", "DY", "Upsilon3S", "Upsilon2S", "Upsilon1S"]
LABELS = ["Other MC", "Drell–Yan", "Υ(3S)", "Υ(2S)", "Υ(1S)"]
COLORS = ["#a4a6a8", "#6393af", "#e3b060", "#c67e54", "#a74e57"]


def group(sample):
    if sample.startswith("Upsilon"):
        return sample.split("ToMuMu")[0]
    if sample.startswith(("Zmumu2to10", "Zmumu10to50")):
        return "DY"
    return "Other"


def extract(args):
    groups = {}
    metadata = {}
    with h5py.File(args.literature) as original, h5py.File(args.corrected) as archive:
        data_sample = "SingleMuon_2016PostVFP"
        lumi = ioutils.pickle_load_h5py(archive[data_sample])["lumi"]
        for sample in sorted(set(archive) - {"meta_info"}):
            # Start the new measurement independently of the previous unfolding.
            source = original if sample.startswith("Upsilon") else archive
            r = ioutils.pickle_load_h5py(source[sample])
            h = r["output"]["nominal"].get()
            assert h.axes.name == ("mll", "ptll")
            mass, pt = h.axes
            idx = [np.argmin(np.abs(mass.edges - x)) for x in (8.8, 10.8)]
            np.testing.assert_allclose(mass.edges[idx], [8.8, 10.8], atol=1e-10, rtol=0)
            m0, m1 = np.asarray(idx) + int(mass.traits.underflow)
            assert pt.traits.overflow and pt.edges[0] == 0.
            start = int(pt.traits.underflow)
            area = (slice(m0, m1), slice(start, None))
            if sample == data_sample:
                scale = 1.
                name = "data"
            else:
                name = group(sample)
                scale = lumi * 1000 * r["dataset"]["xsec"] * r.get("gen_filter_eff", 1.) / r["weight_sum"]
            weighted = np.stack([h.values(flow=True)[area].sum(0) * scale,
                                 h.variances(flow=True)[area].sum(0) * scale**2])
            if start:
                assert not h.values(flow=True)[m0:m1, 0].any()
            if name in groups:
                np.testing.assert_array_equal(edges, pt.edges)
                groups[name] += weighted
            else:
                groups[name] = weighted
            edges = pt.edges
            metadata[sample] = {"source": str(source.filename), "MC_scale_or_data_unit_weight": scale,
                                "xsec_pb": r["dataset"].get("xsec"), "sumw": r.get("weight_sum")}
    return np.r_[edges, np.inf], groups, lumi, metadata


def write_csv(path, edges, groups):
    mu, var = sum(groups[k] for k in GROUPS)
    with path.open("w") as f:
        out = csv.writer(f)
        out.writerow(["pt_low_GeV", "pt_high_GeV", "observed", "expected", "mc_variance",
                      "mc_effective_events", *GROUPS])
        for i in range(len(mu)):
            out.writerow([edges[i], edges[i+1], int(groups["data"][0,i]), mu[i], var[i],
                          mu[i]**2 / var[i] if var[i] else "", *(groups[k][0,i] for k in GROUPS)])


def report(args, edges, groups, lumi, sources):
    args.out.mkdir(parents=True, exist_ok=True)
    write_csv(args.out / f"{STEM}.csv", edges, groups)
    # Compress only the contiguous run of empty physical bins in the figure and table.
    first = np.flatnonzero((groups["data"][0] + sum(np.abs(groups[k][0]) for k in GROUPS)) > 0)[0]
    if first:
        edges = np.r_[edges[0], edges[first:]]
        groups = {k: np.c_[v[:,:first].sum(1),v[:,first:]] for k,v in groups.items()}
    n, var = sum(groups[k] for k in GROUPS)
    obs = groups["data"][0]
    assert np.all(obs == np.rint(obs))
    x = np.arange(len(n))
    ticks = [f"{a:g}–{b:g}" if np.isfinite(b) else f"≥{a:g}" for a,b in zip(edges[:-1], edges[1:])]
    hep.style.use(hep.style.ROOT)
    fig, (ax, ratio) = plt.subplots(2, 1, sharex=True, figsize=(8.3, 6.8),
                                    gridspec_kw={"height_ratios":[3.2,1], "hspace":0.05})
    bottom = np.zeros_like(n)
    for k, label, color in zip(GROUPS, LABELS, COLORS):
        ax.bar(x, groups[k][0], bottom=bottom, width=.87, label=label, color=color, lw=0)
        bottom += groups[k][0]
    mask = n > 0
    ax.errorbar(x[mask], obs[mask], yerr=np.sqrt(obs[mask]), color="black", fmt="o", ms=4.5, label="Data")
    ax.set_yscale("log")
    ax.set_ylim(max(1, min(n[mask].min(), obs[mask].min()) / 3), max(obs.max(), n.max()) * 9)
    ax.set_ylabel("Events / bin", fontsize=15)
    ax.set_title(fr"SingleMuon,  $8.8 \leq m_{{\mu\mu}} < 10.8$ GeV",loc="left",fontsize=15)
    ax.set_title(fr"{lumi:.2f} fb$^{{-1}}$ (13 TeV)", loc="right", fontsize=14)
    ax.legend(ncol=3, loc="upper center", fontsize=11.5, frameon=False)
    ratio.axhline(1, color="#545454", lw=.85)
    ratio.bar(x[mask], 2*np.sqrt(var[mask])/n[mask], bottom=1-np.sqrt(var[mask])/n[mask],
              width=.87, color="#c1c4c4", lw=0, label="MC stat.")
    ratio.errorbar(x[mask], obs[mask]/n[mask], yerr=np.sqrt(obs[mask])/n[mask],
                   fmt="o", color="black", ms=4)
    ratio.set_ylabel("Data / MC", fontsize=14)
    ratio.set_xlabel(r"Reconstructed $p_{\mathrm{T}}^{\mu\mu}$ interval [GeV]", fontsize=14)
    ratio.set_xticks(x, labels=ticks)
    ratio.set_xlim(-.55, len(n)-.45)
    ratio.legend(frameon=False, loc="best", fontsize=10)
    ratio.tick_params(axis="x", labelsize=10.5)
    ratio.minorticks_off()
    for panel in [ax, ratio]:
        panel.tick_params(axis="y", labelsize=11)
    plot_tools.save_pdf_and_png(str(args.out), STEM, fig)
    plt.close(fig)
    output_tools.write_logfile(str(args.out), STEM, args=argparse.Namespace(**{k: str(v) for k,v in vars(args).items()}), wd=str(REPO),
                               meta_info={"per_sample":sources, "source_diff":source_diff([Path(__file__)])})
    rows = [f"<tr><td>{t}</td><td>{o:,.0f}</td><td>{e:,.1f}</td><td>{np.sqrt(v):,.1f}</td>"
            f"<td>{o/e:.3f}</td></tr>" if e else
            f"<tr><td>{t}</td><td>{o:,.0f}</td><td>0</td><td>0</td><td>—</td></tr>"
            for t,o,e,v in zip(ticks,obs,n,var)]
    rows.append(f"<tr><th>Total</th><th>{obs.sum():,.0f}</th><th>{n.sum():,.1f}</th>"
                f"<th>{np.sqrt(var.sum()):,.1f}</th><th>{obs.sum()/n.sum():.3f}</th></tr>")
    (args.out / "summary.html").write_text(f"""<!doctype html><html lang="en"><meta charset="utf-8">
<meta name="viewport" content="width=device-width"><title>SingleMuon dimuon pT before unfolding</title>
<style>body{{font:16px/1.5 system-ui,sans-serif;max-width:55rem;margin:2rem auto;padding:0 1rem;color:#26282b}}table{{border-collapse:collapse}}th,td{{padding:.38rem .75rem;text-align:right;border-bottom:1px solid #ddd}}img{{max-width:100%}}</style>
<h1>SingleMuon dimuon p<sub>T</sub> before unfolding</h1>
<p>The 2016 post-VFP SingleMuon selection yields {obs.sum():,.0f} observed dimuons in 8.8 ≤ m<sub>μμ</sub> &lt; 10.8 GeV, against {n.sum():,.0f} expected. This projection integrates the full accepted dimuon rapidity range and both angles. The trigger-matched muon has 26–60 GeV in p<sub>T</sub> and its partner has p<sub>T</sub> &gt; 3 GeV.</p>
<a href="{STEM}.pdf"><img src="{STEM}.png" alt="Observed dimuon counts and stacked event prediction per reconstructed transverse momentum bin"></a>
<p>The Υ(1S), Υ(2S), and Υ(3S) predictions use literature cross sections before applying any earlier unfolding. The continuum uses the archived vacuum-polarization-corrected DY samples. Other MC contributions and the observed data come from the archived validation. Simulation uses the nominal {lumi:.4f} fb<sup>−1</sup> integrated luminosity. The gray ratio band gives the statistical uncertainty of weighted MC.</p>
<table><thead><tr><th>Reco p<sub>T</sub> [GeV]</th><th>Observed</th><th>Expected</th><th>MC stat.</th><th>Data / MC</th></tr></thead><tbody>{''.join(rows)}</tbody></table>
<p>The table combines the contiguous empty intervals below the first populated bin. The CSV preserves every archived p<sub>T</sub> edge and the overflow, signed expected yields for each component, and the total MC variance.</p>
<p><a href="{STEM}.csv">Full bin table</a> · <a href="{STEM}.pdf">PDF</a> · <a href="{STEM}.log">Provenance</a></p></html>\n""")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--literature", type=Path, default=BASE)
    p.add_argument("--corrected", type=Path, default=REPO / ".upsilon_mz_validation/corrected.hdf5")
    p.add_argument("--out", type=Path, default=REPO / ".upsilon_singlemu/preview")
    args = p.parse_args()
    report(args, *extract(args))
