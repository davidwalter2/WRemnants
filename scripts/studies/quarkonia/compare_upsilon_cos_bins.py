"""Compare polar-angle quantile counts with fixed folded azimuth and pre-FSR binning."""

import argparse
from hashlib import sha256
import json
from math import gcd
from pathlib import Path

import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mplhep as hep
import numpy as np
from wums import output_tools, plot_tools

import compare_upsilon_folded as folding
from build_upsilon_barrel import FINE_PT, merge_pt
from plot_upsilon_unfolding import REPO, source_diff
from wremnants.upsilon_samples import LUMINOSITY_FB, PB_PER_GEN_WEIGHT


def split_response_diagnostic(directory):
    """Use the symmetrized cross-product between the two independent signal MC halves."""
    with h5py.File(directory / "barrel_response.hdf5") as f:
        edges, ul = f["gen_pt_edges"][:], f["reference_ul_pb"][:]
        fine_pt = np.array(f.get("fine_gen_pt_edges", FINE_PT))
        full = f["response_per_pb"][:]
        var = f["nominal_pb"][:].sum(axis=0) / (1000 * LUMINOSITY_FB) + f["sumw2_pb2"][:].sum(axis=0)
        map_hash = f.attrs["map_sha256"]
    halves = np.zeros((2, *full.shape))
    for sample in PB_PER_GEN_WEIGHT:
        with h5py.File(directory / f"fill_{sample}.hdf5") as f:
            if f.attrs["map_sha256"] != map_hash:
                raise ValueError(f"Different angular map in split response for {sample}")
            np.testing.assert_array_equal(f.attrs.get("fine_gen_pt_edges", FINE_PT), fine_pt)
            halves += merge_pt(f["response"][:], edges, axis=2, fine_pt=fine_pt) / ul[None,:,:,None,None]
    np.testing.assert_allclose(halves.sum(axis=0), full, rtol=1e-10, atol=1e-13)
    # Each half is normalized to its contribution to the full yield; hence
    # (R0 + R1) W (R0 + R1)^T – (R0 − R1) W (R0 − R1)^T = 2(R0 W R1^T + R1 W R0^T).
    full_design = full.reshape(-1,len(var))
    difference = (halves[0] - halves[1]).reshape(full_design.shape)
    cross_info = (full_design / var) @ full_design.T - (difference / var) @ difference.T
    cov = np.linalg.inv(cross_info)
    return folding.fit_observables(ul[...,None] * [1, 2/3, 0, 0], cov)


def check_common_bins(a, b, n_a, n_b):
    """Compare physical bin contents after grouping to the shared polar boundaries."""
    common = gcd(n_a, n_b)
    with h5py.File(a / "angular_map.hdf5") as ma, h5py.File(b / "angular_map.hdf5") as mb:
        for key in ("cells", "costheta_cdf", "abs_phi_edges_over_pi"):
            np.testing.assert_array_equal(ma[key], mb[key])
        nphi = len(ma["abs_phi_edges_over_pi"]) - 1
        ncell = len(ma["cells"])
    with h5py.File(a / "barrel_response.hdf5") as ra, h5py.File(b / "barrel_response.hdf5") as rb:
        for key in ("data", "nominal_pb", "sumw2_pb2", "response_per_pb"):
            groups = []
            for r, n in ((ra, n_a), (rb, n_b)):
                values = r[key][:]
                groups.append(values.reshape(*values.shape[:-1], ncell, common, n // common, nphi).sum(axis=-2))
            np.testing.assert_allclose(*groups, rtol=1e-10, atol=1e-13)


def draw(out, args, layouts, edges):
    hep.style.use(hep.style.ROOT)
    plt.rcParams.update({"xtick.labelsize": 12, "ytick.labelsize": 12, "axes.labelsize": 14})
    fig, axs = plt.subplots(2, 2, figsize=(10.4, 7.3), layout="constrained", sharex=True)
    ptbin = list(edges[:-1]).index(20)
    ncos = [d["ncos"] for d in layouts]
    for s, (color, marker) in enumerate(zip(("#155788", "#bb5325", "#087568"), ("o", "s", "^"))):
        style = dict(color=color, marker=marker, ms=6, lw=1.5, label=f"Υ({s+1}S)")
        x = np.array(ncos) + (s - 1) * 0.09
        for ax, stage, key in [(axs[0, 0], "expected", "rho_UL_H2"), (axs[0, 1], "observed", "rho_UL_A2")]:
            ax.plot(x, [d[stage][key][s, ptbin] for d in layouts], **style)
        for ax, h in ((axs[1, 0], 2), (axs[1, 1], 3)):
            errs = np.array([d["expected"]["error_pb"][s, ptbin, h] for d in layouts])
            ax.plot(x, errs / errs[0], **style)
    for ax, title in zip(axs.flat, (r"Expected $\rho(H_{\rm UL},H_2)$",
                                     r"Observed $\rho(\sigma_{\rm UL},A_2)$",
                                     r"Expected $H_1$ uncertainty", r"Expected $H_2$ uncertainty")):
        ax.set_title(title, loc="left", fontsize=15)
        ax.grid(axis="y", color="0.90", lw=.7)
        ax.set_xticks(ncos)
        ax.set_xlim(min(ncos)-.45, max(ncos)+.45)
        ax.ticklabel_format(useOffset=False, axis="y")
    for ax in axs[0]:
        ax.set_ylabel("Correlation")
    for ax in axs[1]:
        ax.axhline(1, ls="--", c="0.55", lw=1)
        ax.set_ylabel("Error / 4-bin error")
        ax.set_xlabel(r"Signed $\cos\theta^*$ bins per $|\phi^*|$ band")
    handles, labels = axs[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="outside lower center", ncol=3, frameon=False, fontsize=12)
    fig.suptitle(rf"Barrel $|Y|<1.4$   ·   Pre-FSR $p_{{T}}$ {folding.pt_label(*edges[ptbin:ptbin+2])} GeV",
                 fontsize=17)
    name = "polar_binning_comparison"
    plot_tools.save_pdf_and_png(str(out), name, fig)
    files = ("angular_map.hdf5", "barrel_response.hdf5", "barrel_observed.hdf5", "fitresults_asimov.hdf5")
    hashes = {str(p): sha256(p.read_bytes()).hexdigest() for path in args.layouts
              for p in (Path(path)/filename for filename in files)}
    output_tools.write_logfile(str(out), name, args=args, wd=str(REPO),
                               meta_info={"git_diff": source_diff([Path(__file__), Path(folding.__file__)]),
                                          "input_sha256": hashes})
    plt.close(fig)


def table(headers, rows):
    heads = "".join(f"<th>{t}</th>" for t in headers)
    body = "".join("<tr>" + "".join(f"<td>{t}</td>" for t in row) + "</tr>" for row in rows)
    return f"<section><table><thead><tr>{heads}</tr></thead><tbody>{body}</tbody></table></section>"


def report(out, layouts, edges):
    labels = [f'{m["ncos"]} bins' for m in layouts]
    h = ['<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width">',
         '<title>Υ unfolding with finer polar-angle bins</title><style>body{font:16px/1.5 system-ui,sans-serif;'
         'max-width:66em;margin:2em auto;padding:0 1em;color:#182c3d}table{border-collapse:collapse}'
         'td,th{padding:.3em .65em;text-align:right;border-bottom:1px solid #ccd4da;font-variant-numeric:tabular-nums}'
         'td:first-child,th:first-child{text-align:left}section{overflow:auto}a{color:#155787}img{max-width:100%}</style>',
         '<main><h1>Υ unfolding with finer polar-angle bins</h1>',
         '<p>2016 post-VFP MuOnia, 16.8 fb⁻¹ at 13 TeV, barrel |Y| &lt; 1.4. The three fits use 4, 6 or 8 signed '
         'cos θ* quantiles inside each of four fixed |φ*|/π bands with edges 0, ¼, ½, ¾ and 1. '
         'Every layout uses the same physical angles, MC conditional distributions, 190 reconstructed p<sub>T</sub>–mass '
         'cells, selected events and 48 generator parameters. Adjacent 8-bin pairs exactly recover the 4-bin data counts. '
         'The process yields, variances and helicity derivatives agree when summed to shared boundaries.</p>']
    b20 = list(edges[:-1]).index(20)
    p20 = folding.pt_label(*edges[b20:b20+2])
    four,six,eight = layouts
    first_gain = 1 - six["expected"]["error_pb"][:,b20,3] / four["expected"]["error_pb"][:,b20,3]
    last_gain = 1 - eight["expected"]["error_pb"][:,b20,3] / six["expected"]["error_pb"][:,b20,3]
    last_delta = six["observed"]["rho_UL_A2"][:,b20] - eight["observed"]["rho_UL_A2"][:,b20]
    h.append(f'<p><strong>Six polar bins are a practical choice for this measurement.</strong> In the {p20} GeV '
             f'bin, going from four to six reduces the expected H₂ uncertainty by {first_gain.min():.1%}–{first_gain.max():.1%}. '
             f'Going from six to eight gains a further {last_gain.min():.1%}–{last_gain.max():.1%} and lowers the observed '
             f'rate–A₂ correlation by {last_delta.min():.4f}–{last_delta.max():.4f}. Across the measured channel, '
             f'the number of bins containing fewer than five data events grows from {six["data_bins_lt5"]} to '
             f'{eight["data_bins_lt5"]}, and the smallest effective MC count drops from {six["mc_neff_min"]:.0f} '
             f'to {eight["mc_neff_min"]:.0f}. The eight-bin fit provides a granularity check.</p>')
    h.extend([f'<h2>Rate and polarization at {p20} GeV</h2>',
              '<p>Expected correlations and marginal uncertainties use the nominal isotropic Asimov fit. '
              'Its A₂ is zero, so the rate correlations with H₂ and with A₂ coincide. Observed correlations use each '
              'data fit at its own optimum, propagating the full covariance through A₂ = H₂/H<sub>UL</sub>.</p>',
              '<a href="polar_binning_comparison.pdf"><img width="900" src="polar_binning_comparison.png" '
              'alt="Expected and observed rate and angular correlations and expected H1 and H2 errors by bin count"></a>'])
    rows = []
    for s in range(3):
        for d in layouts:
            exp, obs = d["expected"], d["observed"]
            rows.append([f'Υ({s+1}S)', d["ncos"],
                         f'{exp["rho_UL_H2"][s,b20]:+.4f}', f'{obs["rho_UL_A2"][s,b20]:+.4f}',
                         f'{exp["error_pb"][s,b20,2]:.3f}', f'{exp["error_pb"][s,b20,3]:.3f}',
                         f'{obs["A2"][s,b20]:+.3f} ± {obs["A2_error"][s,b20]:.3f}'])
    h.append(table(["State", "cos θ* bins", "Expected ρ(H<sub>UL</sub>, H₂)", "Observed ρ(σ<sub>UL</sub>, A₂)",
                    "Expected ΔH₁ [pb]", "Expected ΔH₂ [pb]", "Observed A₂"], rows))
    h += ['<h2>Changes across the nine bins above 20 GeV</h2>',
          '<p>The table gives the minimum and maximum change across three resonances and three pre-FSR p<sub>T</sub> bins. '
          'Correlation changes are absolute differences in ρ. Error changes are fractional. Each column uses the '
          'two layouts identified in its row.</p>']
    high = edges[:-1] >= 20
    def span(x, fmt):
        return f"{x.min():{fmt}} to {x.max():{fmt}}"
    rows = []
    for old,new in [(layouts[0],layouts[1]),(layouts[1],layouts[2]),(layouts[0],layouts[2])]:
        change = new["expected"]["error_pb"][:,high] / old["expected"]["error_pb"][:,high] - 1
        rows.append([f'{old["ncos"]} → {new["ncos"]}',
                     span((new["expected"]["rho_UL_H2"]-old["expected"]["rho_UL_H2"])[:,high],"+.4f"),
                     span((new["observed"]["rho_UL_A2"]-old["observed"]["rho_UL_A2"])[:,high],"+.4f"),
                     span(change[...,2],"+.1%"),span(change[...,3],"+.1%")])
    h.append(table(["cos θ* bins","Expected Δρ(H<sub>UL</sub>,H₂)","Observed Δρ(σ<sub>UL</sub>,A₂)",
                    "Change in H₁ error","Change in H₂ error"],rows))
    h.append('<h2>Split signal-template check</h2><p>This check forms the expected information from the '
             'symmetrized cross-product of the two independent signal-MC half-responses. The nominal data and '
             'MC variance weights stay fixed. Removing the squared half-difference tests how much positive '
             'information comes from fluctuations of the signal derivatives. The nominal fit uncertainties above '
             'come from Rabbit. The ranges below span the three states in the 20–26 GeV bin.</p>')
    rows = []
    for old,new in zip(layouts[:-1],layouts[1:]):
        row = [f'{old["ncos"]} → {new["ncos"]}']
        for stage in ("expected","cross_half"):
            e0,e1 = old[stage],new[stage]
            row += [span(e1["rho_UL_H2"][:,b20] - e0["rho_UL_H2"][:,b20], "+.4f"),
                    span(e1["error_pb"][:,b20,3] / e0["error_pb"][:,b20,3] - 1, "+.1%")]
        rows.append(row)
    h.append(table(["cos θ* bins","Nominal Δρ","Nominal ΔH₂ error","Cross-half Δρ","Cross-half ΔH₂ error"], rows))
    h.append('<h2>Detector bin populations and fit checks</h2>')
    rows = []
    for label,key,fmt in (
            ("Detector angular bins","nbin",",d"),("Total selected events","data",",d"),
            ("Smallest detector pT–mass cell","minimum_data_cell",",d"),
            ("Smallest data bin","minimum_data_bin","d"),("First percentile of data counts","data_p01",".1f"),
            ("Empty data bins","empty_data_bins","d"),("Data bins with fewer than 5 events","data_bins_lt5","d"),
            ("Smallest effective MC count","mc_neff_min",".1f"),
            ("First percentile of effective MC counts","mc_neff_p01",".1f"),
            ("Bins with effective MC count below 50","mc_neff_lt50","d"),
            ("Median held-out polar quantile RMS","median_conditional_holdout_rms",".2%"),
            ("Worst held-out polar quantile RMS","max_conditional_holdout_rms",".1%"),
            ("Response rank","rank","d"),("Normalized condition number","condition",".2f"),
            ("Largest relative template difference between MC halves","split_fraction",".2%"),
            ("Observed deviance","deviance",",.1f"),("Degrees of freedom","ndf",",d")):
        rows.append([label, *[f'{d[key]:{fmt}}' for d in layouts]])
    rows.extend([['Nonphysical fitted spin matrices (of 12)',*[len(d['observed']['nonphysical_bins']) for d in layouts]],
                 ['Largest nominal or injected closure pull [σ]',*[f'{max(d["closure_pulls"]):.2g}' for d in layouts]]])
    h.append(table(["Diagnostic",*labels],rows))
    h.append('<p>Effective MC counts are (Σw)²/Σw² for all nominal templates combined in each reconstructed bin. '
             'The held-out RMS is the root-mean-square fractional departure from uniform polar occupancy within one '
             'azimuth band and p<sub>T</sub>–mass cell. The fit includes data and template statistics with fixed DY '
             'and feed-in. Each deviance describes its own detector partition. All fits use the same events, so assessing '
             'the significance of central-value differences would require cross-fit covariances.</p>')
    h.append('<h2>Spectra and 48-bin postfit matrices</h2>')
    rows=[]
    for d in layouts:
        n=d["ncos"]
        prefix='../261130_upsilon_folded/' if n==4 else f'c{n}/'
        row=[n]+[f'<a href="{prefix}spectra_Y{s}S.pdf">Υ({s}S)</a>' for s in (1,2,3)]
        for basis in ("coefficients","helicity"):
            row.append(' · '.join(f'<a href="{prefix}postfit_{basis}_{typ}.pdf">{typ}</a>'
                                  for typ in ("correlation","covariance")))
        rows.append(row)
    h.append(table(["cos θ* bins","Υ(1S)","Υ(2S)","Υ(3S)","Rate and Aᵢ","Helicity cross sections"],rows))
    h.append('<p>Detector angular boundaries and observed occupancies at reconstructed p<sub>T</sub> 20–20.5 GeV '
             'and dimuon mass 9.4–9.6 GeV. <a href="c6/folded_angular_bins.pdf">Six polar bins</a> · '
             '<a href="c8/folded_angular_bins.pdf">Eight polar bins</a></p>')
    h.append('</main></html>')
    (out/"cos_scan.html").write_text("\n".join(h))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("layouts",nargs=3,help="Folded fits with 4, 6 and 8 signed polar quantiles, in order")
    p.add_argument("--outdir",required=True,help="Study output directory")
    args=p.parse_args()
    paths=[Path(d) for d in args.layouts]
    layouts=[]
    for i,path in enumerate(paths):
        integrals,metrics=folding.read_layout(path)
        if (metrics["ncos"],metrics["nphi"]) != ((4,6,8)[i], 4):
            raise ValueError(f"Unexpected angular layout in {path}")
        folding.check_folded_mapping(path)
        metrics["cross_half"] = split_response_diagnostic(path)
        if i==0:
            reference=integrals
        else:
            for a,b in zip(reference,integrals):
                np.testing.assert_allclose(a,b,rtol=1e-10,atol=1e-10)
            check_common_bins(paths[0],path,4,metrics["ncos"])
        layouts.append(metrics)
    out=Path(args.outdir)
    plots=out/"plots"
    plots.mkdir(parents=True,exist_ok=True)
    edges=reference[0]
    draw(plots,args,layouts,edges)
    report(plots,layouts,edges)
    (out/"cos_scan.json").write_text(json.dumps({m["ncos"]:m for m in layouts},
        indent=2, allow_nan=False, default=lambda value:value.tolist())+"\n")


if __name__=="__main__":
    main()
