"""Report the simultaneous 8–12 GeV continuum and three-resonance unfolding."""
import argparse
import hashlib
import json
from pathlib import Path

import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mplhep as hep
import numpy as np
from wums import output_tools, plot_tools

from plot_upsilon_unfolding import REPO, source_diff
from report_upsilon_joint_fit import STEMS, TITLES, matrix_plot, assemble
from report_upsilon_phi_split import interval, table
from diagnose_upsilon_barrel import minimum_angular_density

NAMES = ("Y1S", "Y2S", "Y3S", "DY")
LABELS = ("Υ(1S)", "Υ(2S)", "Υ(3S)", "DY")
BASE = "https://submit.mit.edu/~david_w/CMS/Unfolding/261201_upsilon_prefire_lumi/spectra/joint_unfolding.html"


def sum_helicities(h, cov, state, use):
    """Integrate the four H's first, retaining their full covariance across bins."""
    positions = np.arange(h.size).reshape(h.shape)[state][use]
    result = h[state][use].sum(axis=0)
    subcov = cov[np.ix_(positions.ravel(), positions.ravel())]
    joint = subcov.reshape(len(positions), 4, len(positions), 4).sum(axis=(0, 2))
    projection = np.eye(4)
    projection[1:, 1:] /= result[0]
    projection[1:, 0] = -result[1:] / result[0]**2
    values = np.r_[result[0], result[1:] / result[0]]
    errors = np.sqrt(np.diag(projection @ joint @ projection.T))
    return values, errors


def fmt(value, error):
    if error == 0:
        return f"{value:.4g}"
    return f"{value:.{max(0, 1-int(np.floor(np.log10(error))))}f} ± {error:.2g}"


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("fit", type=Path)
    p.add_argument("study", type=Path)
    p.add_argument("--previous", type=Path, default=Path(".upsilon_barrel/prefire_lumi"))
    p.add_argument("--diagnostics", type=Path, help="Directory with the sideband Fisher test and observed precision study")
    a = p.parse_args()
    log_args = argparse.Namespace(**{name: str(value) if isinstance(value, Path) else value
                                      for name, value in vars(a).items()})
    out = a.study / "plots"
    out.mkdir(exist_ok=True, parents=True)
    hep.style.use(hep.style.ROOT)
    src = a.study / "observable_covariance.hdf5"
    with h5py.File(src) as f:
        if tuple(f["resonances"].asstr()[:]) != NAMES:
            raise ValueError("Expected all four unfolded processes")
        pt, y = f["gen_pt_edges"][:], f["gen_absy_edges"][:]
        pre, post = f["helicity/prefit"][:], f["helicity/postfit"][:]
        cov = f["helicity/covariance"][:]
        coefs = f["coefficients/postfit"][:]
        acov = f["coefficients/covariance"][:]
        corr = f["coefficients/correlation"][:]
    with h5py.File(a.previous / "barrel_observed.hdf5") as old:
        np.testing.assert_array_equal(old["gen_pt_edges"][:], pt)
        np.testing.assert_array_equal(old["gen_absy_edges"][:], y)
        old_h, old_cov = old["helicity_pb"][:], old["helicity_covariance_pb2"][:]
        previous_data = old["observed"][:]
        previous_detector = old["postfit"][:]
        previous_cells = old["detector_cells"][:]
    with h5py.File(a.fit / "barrel_observed.hdf5") as result:
        np.testing.assert_allclose(result["helicity_pb"][:], post)
        np.testing.assert_allclose(result["helicity_covariance_pb2"][:], cov)
        obs = result["observed"][:]
        np.testing.assert_array_equal(obs, previous_data)
        cells = result["detector_cells"][:]
        np.testing.assert_array_equal(cells, previous_cells)
        post_reco = result["postfit"][:]
        by_process = dict(zip(result["processes"].asstr()[:], result["postfit_by_process"][:]))
        processes = {k: v.sum() for k, v in by_process.items()}
    fit = json.loads((a.fit / "masked_observed.json").read_text())["tests"]["observed"]
    asimov = json.loads((a.fit / "masked_asimov.json").read_text())["tests"]
    rank = json.loads((a.fit / "identifiability.json").read_text())
    previous = json.loads((a.previous / "masked_observed.json").read_text())["tests"]["observed"]
    for V in (cov, acov):
        np.testing.assert_allclose(V, V.T, rtol=1e-8, atol=1e-9)
        np.linalg.cholesky(V)
    npt, ny = len(pt)-1, len(y)-1
    if post.shape != (4, npt, ny, 4):
        raise ValueError(f"Unexpected fitted dimensions {post.shape}")
    above = np.broadcast_to(pt[:-1, None] >= 20, (npt, ny))
    if np.any(post[..., 0] == 0):
        raise ValueError("A zero cross section makes the corresponding angular coefficients undefined")
    order = np.arange(post.size).reshape(post.shape).transpose(0, 2, 1, 3)
    meta = dict(input_sha256=hashlib.sha256(src.read_bytes()).hexdigest(),
                git_diff=source_diff([Path(__file__), Path(__file__).with_name("report_upsilon_joint_fit.py")]))
    matrix_files = []
    for basis, mat, comp in (("coefficients", acov, None), ("helicity", cov, None), ("coefficients", acov, 0)):
        stem = "postfit_sigmaUL_correlation" if comp == 0 else f"postfit_{basis}_correlation"
        fig = matrix_plot(mat, order, pt, y, basis, comp, LABELS)
        plot_tools.save_pdf_and_png(str(out), stem, fig)
        output_tools.write_logfile(str(out), stem, args=log_args, wd=str(REPO), meta_info=meta)
        plt.close(fig)
        matrix_files.append(out / (stem + ".pdf"))
    assemble(matrix_files, out / "correlations.pdf")
    h = ['<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width">',
         '<title>Simultaneous DY and Υ unfolding</title><style>body{font:16px/1.5 system-ui,sans-serif;max-width:72rem;margin:2rem auto;padding:0 1rem}.scroll{overflow:auto}table{border-collapse:collapse}td,th{padding:.3rem .65rem;text-align:right;border-bottom:1px solid #ccc}a{color:#155681}</style><main>',
         '<h1>Simultaneous unfolding of DY and Υ(1S, 2S, 3S)</h1>',
         f'<p>The two MuOnia selections contribute {obs.sum():,.0f} dimuons in {obs.size:,} detector bins. The ten reconstructed mass bins span 8.8–10.8 GeV. A separate masked channel measures the continuum in one 8 ≤ m<sub>μμ</sub><sup>pre-FSR</sup> &lt; 12 GeV bin. Three rapidity bins and nine p<sub>T</sub> bins each carry σ<sub>UL</sub>, H₀, H₁ and H₂ for each process. All 432 helicity cross sections float together.</p>',
         '<p>The fit uses the continuum simulation to interpolate in mass and kinematics within each generator bin and to describe H₃ through H₇. DY migrating into the detector sample from outside the measurement remains in the predicted background. Both DY mass samples use the production PDF and the SCETLib vacuum-polarization correction. The 10–50 GeV sample uses the large-p<sub>T</sub> scale choice. The PDF, α<sub>s</sub> and scale variations describe the residual shift in the detector prediction at fixed fitted generator moments. This changes the nuisance model relative to the previous fit.</p>',
         '<p><b>First p<sub>T</sub> bin.</b> The 2–10 GeV MiNNLO production has a 10 GeV cut on the underlying Born p<sub>T</sub>. For the 8–10 GeV part of the continuum, the [0,20) result describes the phase space represented by that sample. The reconstruction starts at 13 GeV. An inclusive 8–12 GeV rate down to zero would also require the missing generation region.</p>',
         f'<p>The saturated deviance including nuisance constraints is {fit["deviance"]:,.1f} for {fit["ndof"]:,} degrees of freedom. The previous fit with DY treated as background gave {previous["deviance"]:,.1f} for {previous["ndof"]:,}. The joint fit assigns {processes["DY"]:,.0f} selected events to in-domain DY and {processes["DYFeedIn"]:,.0f} to continuum feed-in.</p>',
         f'<p>The nominal profiled Fisher matrix has rank {rank["rank"]} of {rank["n_coordinates"]}. For nominal and shifted Asimov data, the largest absolute difference between a fitted helicity cross section and its injected value was {asimov["nominalAsimov"]["max_abs_injection_pull"]:.2g} and {asimov["injectedAsimov"]["max_abs_injection_pull"]:.2g} fitted standard deviations, respectively.</p>',
         '<h2>Integrated observables for p<sub>T</sub> ≥ 20 GeV and |Y| &lt; 2.4</h2>']
    rows, integrated = [], {}
    for s, name in enumerate(NAMES):
        val, err = sum_helicities(post, cov, s, above)
        model_h = pre[s][above].sum(axis=0)
        ref = model_h[0]
        old_rate = None if s == 3 else sum_helicities(old_h, old_cov, s, above)[0][0]
        rows.append([LABELS[s], f"{ref:.2f}", '—' if old_rate is None else f"{old_rate:.2f}", *map(fmt, val, err)])
        integrated[name] = dict(prefit_pb=ref, prefit_Ai=(model_h[1:]/ref).tolist(),
                                postfit=val.tolist(), errors=err.tolist(), previous_pb=old_rate)
    h.append(table(["Process","Prefit σUL [pb]","Previous unfolded σUL [pb]","Joint σUL [pb]","A₀","A₁","A₂"], rows))
    h.append('<p>The integrated angular coefficients are ratios of summed helicity cross sections. Their errors and the rate error include the covariances between generator bins. The Υ rates include the dimuon branching fractions.</p>')
    dy_ai = integrated["DY"]["prefit_Ai"]
    h.append(f'<p>In the same generator region, the prefit DY simulation has A₀ = {dy_ai[0]:.3f}, A₁ = {dy_ai[1]:.3f} and A₂ = {dy_ai[2]:.3f}.</p>')
    h.append('<p>The final p<sub>T</sub> bin integrates all momenta above 48 GeV. For a transfer to the single-muon selection, the simulation still supplies the spectrum within that open bin.</p>')
    h.append('<h2>Observed spectra and generator-bin correlations</h2>')
    rows, files = [], []
    for s, name in enumerate(NAMES):
        for iy in range(ny):
            stems = [f"spectra_{name}_y{iy+1}_{q}" for q in STEMS]
            files.extend(out / (stem + ".pdf") for stem in stems)
            rows.append([LABELS[s], interval(y[iy], y[iy+1]),
                         *[f'<a href="{stem}.pdf">{label}</a>' for stem, label in zip(stems, TITLES["coefficients"])]])
    assemble(files, out / "spectra.pdf")
    h.append(table(["Process","|Y|",*TITLES["coefficients"]], rows))
    ix = np.arange(post.size).reshape(post.shape)
    ids_y = ix[:3,1:,:,0].ravel()
    ids_dy = ix[3,1:,:,0].ravel()
    arr = corr[np.ix_(ids_y, ids_dy)]
    i,j = np.unravel_index(np.argmax(abs(arr)),arr.shape)
    s,p1,y1,_ = np.unravel_index(ids_y[i], post.shape)
    _,p2,y2,_ = np.unravel_index(ids_dy[j], post.shape)
    astd = np.sqrt(np.diag(acov)).reshape(post.shape)
    frac = astd[3,1:,:,0] / abs(coefs[3,1:,:,0])
    h.append(f'<p>Above 20 GeV the DY rate uncertainties range from {100*frac.min():.1f}% to {100*frac.max():.1f}%. The largest absolute correlation between a DY and a Υ rate in this region is {arr[i,j]:+.3f}, for DY at p<sub>T</sub> {interval(pt[p2], pt[p2+1])} GeV, |Y| {interval(y[y2],y[y2+1])}, and {LABELS[s]} at p<sub>T</sub> {interval(pt[p1],pt[p1+1])} GeV, |Y| {interval(y[y1],y[y1+1])}.</p>')
    h.append('<p><a href="spectra.pdf">All 48 spectra</a> · <a href="correlations.pdf">Full correlation matrices and rate-only correlations</a></p><h2>DY measurements by generator bin</h2>')
    rows = []
    for yy in range(ny):
        for pp in range(npt):
            rows.append([interval(y[yy],y[yy+1]),interval(pt[pp],pt[pp+1]),
                         *map(fmt,coefs[3,pp,yy],astd[3,pp,yy])])
    h.append(table(["|Y|","pT [GeV]","σUL [pb]","A₀","A₁","A₂"],rows))
    h.append('<h2>Reconstructed mass in the two categories combined</h2>')
    rows = []
    mass_indices = np.repeat(cells[:,-1].astype(int),len(obs)//len(cells))
    with h5py.File(a.previous / "angular_map.hdf5") as angular_map:
        edges = angular_map["mass_edges"][:]
    np.testing.assert_array_equal(np.unique(mass_indices),np.arange(len(edges)-1))
    for i,(low,high) in enumerate(zip(edges,edges[1:])):
        mask = mass_indices == i
        d, m = obs[mask].sum(), post_reco[mask].sum()
        continuum = (by_process["DY"][mask]+by_process["DYFeedIn"][mask]).sum()
        rows.append([f"{low:.1f}–{high:.1f}",f"{d:,.0f}",f"{previous_detector[mask].sum()/d:.4f}",
                     f"{m/d:.4f}",f"{100*continuum/m:.1f}%"])
    h.append(table(["Reco mass [GeV]","Data","Previous fit / data","Joint fit / data","DY fraction of joint fit"],rows))
    if a.diagnostics:
        side = json.loads((a.diagnostics / "exact_sideband_fisher.json").read_text())
        loss = side["degradation_core_only_DY_pt_ge_20"]
        h.append(f'<p>The 8.8–9.2 and 10.6–10.8 GeV reconstructed mass bins contain {100*side["outer_selected_DY_fraction"]:.1f}% of the predicted in-domain continuum. Removing those bins increases the median expected uncertainties above 20 GeV by '
                 + ', '.join(f'{v["median"]:.2f}×' for v in loss)
                 + ' for σ<sub>UL</sub>, A₀, A₁ and A₂, respectively. Both calculations use the profiled nominal Fisher matrix.</p>')
        impact = json.loads((a.diagnostics / "joint_impact.json").read_text())
        changes = impact["new_over_old_Y_error_ratio_pt_ge_20_by_state_component"]
        h.append('<h2>Change in resonance precision</h2><p>The entries are median ratios of observed uncertainties from the joint fit to those in the previous three-resonance fit, over generator bins with p<sub>T</sub> ≥ 20 GeV.</p>')
        h.append(table(["Resonance","σUL","A₀","A₁","A₂"],
                       [[name,*[f'{x["median"]:.2f}' for x in row]] for name,row in zip(LABELS[:3],changes)]))
    with h5py.File(a.fit / "dy_response.hdf5") as response:
        angular_h = response["reference_all_moments_pb"][:]
    angular_h[...,:4] = post[3]
    minima = [minimum_angular_density(hs) for hs in angular_h.reshape(-1,9)]
    minimum = np.array([m for m, _ in minima]).reshape(npt,ny)
    directions = np.stack([b[:4] for _, b in minima]).reshape(npt,ny,4)
    negative = np.argwhere(minimum < 0)
    h.append('<h2>Angular-density check</h2>'
             '<p>The linear fit permits signed helicity changes. Combining the fitted continuum terms with '
             'the five higher helicity cross sections at their nominal values gives a negative angular density '
             f'in {len(negative)} of {npt*ny} generator cells when minimized over the full solid angle.</p>')
    if len(negative):
        details = []
        for pp, yy in negative:
            ids = ix[3,pp,yy]
            d = directions[pp,yy]
            error = np.sqrt(d @ cov[np.ix_(ids,ids)] @ d)
            details.append([interval(pt[pp],pt[pp+1]),interval(y[yy],y[yy+1]),
                            f"{minimum[pp,yy]/coefs[3,pp,yy,0]:.3f}",fmt(minimum[pp,yy],error)])
        h.append(table(["pT [GeV]","|Y|","Minimum / mean density","4π dσ/dΩ at minimum [pb]"],details))
    integrated["dy_angular_check"] = dict(negative_cells=negative.tolist(),
                                         minimum_relative_to_isotropic=(minimum/coefs[3,...,0]).tolist())
    h.append(f'<p><a href="{BASE}">Previous three-resonance measurement</a></p></main></html>')
    (out / "joint_dy.html").write_text("\n".join(h))
    (a.study / "integrated_observables.json").write_text(json.dumps(integrated,indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
