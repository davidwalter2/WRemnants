"""Build a masked J/psi card with an exponential heavy-flavor background.

The measured channel 'jpsi' has 4D axes (pt, absy, mass, angle) so Rabbit's
AxisExpModel floats an exponential background in mass on the 'HFBackground'
process:

  --paramModel AxisExpModel jpsi HFBackground mass pt,absy pt,absy

The masked channel 'JPsi_masked' has axes (ptVGen, absYVGen, helicitySig) in pb
(sigma * BR * [1, A0, A1, A2]).
"""

import argparse
import json
from pathlib import Path

import h5py
import hist
import numpy as np

from rabbit import tensorwriter
from scripts.studies.quarkonia.masked_quarkonia import (
    check_templates,
    detector_variations,
    staged_output,
    validate_edges,
)

COMPONENTS = ("UL", "0", "1", "2")
PREFIRE_RENAMES = {
    "ecalL1Prefire": "CMS_l1prefiring_ecal",
    "muonL1PrefireStat": "CMS_l1prefiring_muon_stat",
    "muonL1PrefireSyst": "CMS_l1prefiring_muon_syst",
}


def estimate_hf_seed(data_4d, jpsi_4d, dy_4d, mass_edges):
    """Estimate a flat HF mass density in each (pt, absy, angle) bin.

    Scaling each mass bin by its width dm ensures AxisExpModel's bin-wise multiplier
    exp(lnAmpl + slope * x_m) represents a smooth exponential density in mass across
    variable-width mass bins. Scale J/psi to peak data before subtracting
    its sideband tails so the sideband angular shape is unbiased.
    """
    dm = np.diff(mass_edges)
    centers = 0.5 * (mass_edges[:-1] + mass_edges[1:])
    sideband = (centers < 2.98) | (centers > 3.22)
    peak = (centers > 3.04) & (centers < 3.15)
    if not np.any(peak):
        raise ValueError("No J/psi peak bins between 3.04 and 3.15 GeV")
    if not np.any(sideband):
        raise ValueError("No mass sideband bins found outside [2.98, 3.22] GeV")
    sb_width = float(np.sum(dm[sideband]))

    # Rough per-(pt, absy) signal scale from peak region
    pk_data = data_4d[:, :, peak, :].sum(axis=(2, 3))
    pk_jpsi = jpsi_4d[:, :, peak, :].sum(axis=(2, 3))
    sig_scale = np.where(pk_jpsi > 0, pk_data / np.maximum(pk_jpsi, 1.0), 1.0)

    excess = (
        data_4d[:, :, sideband, :]
        - dy_4d[:, :, sideband, :]
        - sig_scale[:, :, None, None] * jpsi_4d[:, :, sideband, :]
    )
    density = np.sum(excess, axis=2) / sb_width  # counts per GeV, shape (npt, ny, nang)
    # Per-(pt, absy) mean HF density (floored to positive value)
    cell_mean = np.maximum(
        np.mean(density, axis=2),
        np.maximum(
            0.10
            * np.mean(np.sum(data_4d[:, :, sideband, :], axis=2) / sb_width, axis=2),
            1.0 / float(np.mean(dm)),
        ),
    )
    floor = 0.20 * cell_mean[:, :, None]
    seed_density = np.where(density > floor, density, floor)
    return seed_density[:, :, None, :] * dm[None, None, :, None]


def load_systematics(src, processes, omitted_scales):
    targets = {}
    for proc, name, key, up, down in detector_variations(
        src, processes, PREFIRE_RENAMES, omitted_scales=omitted_scales
    ):
        group = "prefire" if "prefir" in name.lower() else "DYtheory"
        if key in ("CMS_JPsiFeedIn_norm", "CMS_DY2to10_norm"):
            raise ValueError(f"Duplicate normalization {key}")
        targets.setdefault(key, {})[proc] = (up, down, group)
    return targets


def build(
    directory,
    dy_norm_unc=1.15,
    feedin_norm_unc=1.50,
    trim_mass_edges=True,
    *,
    cell_axes="pt,absy",
    slope_axes="pt,absy",
):
    from wremnants.postprocessing.datagroups.datagroups import Datagroups

    cells, slopes = cell_axes.split(","), slope_axes.split(",")
    if (
        not set(slopes) <= set(cells) <= {"pt", "absy", "angle"}
        or len(set(cells)) != len(cells)
        or len(set(slopes)) != len(slopes)
    ):
        raise ValueError("Use distinct pt, absy or angle axes and a subset for slopes")
    directory = Path(directory)
    lumi_factor = Datagroups.lumi_uncertainties["2016PostVFP"]

    with h5py.File(directory / "jpsi_response.hdf5") as src:
        lumi = float(src.attrs["luminosity_pb_inverse"])
        processes = tuple(json.loads(src.attrs["processes"]))
        if processes != ("JPsi", "JPsiFeedIn", "DY2to10") or tuple(
            json.loads(src.attrs["helicity_order"])
        ) != ("UL", "A0", "A1", "A2"):
            raise ValueError("Unexpected J/psi process or helicity order")
        if not np.isfinite(lumi) or lumi <= 0:
            raise ValueError("The J/psi luminosity must be positive and finite")
        det_pt = src["det_pt_edges"][:]
        det_absy = src["det_absy_edges"][:]
        det_mass_full = src["det_mass_edges"][:]
        gen_pt = src["gen_pt_edges"][:]
        gen_absy = src["gen_absy_edges"][:]
        nang = int(src.attrs["n_costheta_bins"]) * int(src.attrs["n_phi_bins"])
        data_full = src["data"][:]
        nominal_full = src["nominal_pb"][:]
        sumw2_full = src["sumw2_pb2"][:]
        ul = src["reference_ul_pb"][:]
        response_full = src["response_per_pb"][:]  # (ngpt, ny, 4, nreco_full)
        omitted_scales = []
        systematics_full = load_systematics(src, processes, omitted_scales)

    validate_edges("det_pt", det_pt, open_pt=True)
    validate_edges("det_absy", det_absy)
    validate_edges("det_mass", det_mass_full)
    validate_edges("gen_pt", gen_pt, open_pt=True)
    validate_edges("gen_absy", gen_absy)
    full_shape = (len(det_pt) - 1, len(det_absy) - 1, len(det_mass_full) - 1, nang)
    if (
        nang <= 0
        or data_full.shape != (int(np.prod(full_shape)),)
        or ul.shape != (len(gen_pt) - 1, len(gen_absy) - 1)
    ):
        raise ValueError("J/psi bin edges disagree with the response")
    check_templates(
        data_full, processes, nominal_full, sumw2_full, ul, response_full, 1
    )

    # Trim outermost mass bins [2.90, 2.94] and [3.26, 3.30] where HLT_Dimuon20_Jpsi
    # online mass-window thresholds (2.9--3.3 GeV) cause a ~20% turn-on/turn-off drop
    # that is absent in a pure exponential HF background model.
    if trim_mass_edges:
        if len(det_mass_full) <= 5 or not np.allclose(
            det_mass_full[[0, 1, -2, -1]], [2.90, 2.94, 3.26, 3.30], rtol=0, atol=2e-7
        ):
            raise ValueError("Check the trigger-edge bins or use --keep-mass-edges.")
        mslice = slice(1, -1)
        det_mass = det_mass_full[1:-1]
    else:
        mslice = slice(None)
        det_mass = det_mass_full

    reco_shape = (len(det_pt) - 1, len(det_absy) - 1, len(det_mass) - 1, nang)
    nreco = int(np.prod(reco_shape))

    def trim_reco(arr):
        return arr.reshape((*arr.shape[:-1], *full_shape))[..., mslice, :].reshape(
            (*arr.shape[:-1], nreco)
        )

    data = trim_reco(data_full)
    nominal = trim_reco(nominal_full)
    sumw2 = trim_reco(sumw2_full)
    response = trim_reco(response_full)
    systematics = {
        sname: {
            proc: (trim_reco(up), trim_reco(down), grp)
            for proc, (up, down, grp) in affected.items()
        }
        for sname, affected in systematics_full.items()
    }

    # Isotropic reference in pb: (H_UL, H_0, H_1, H_2) = sigma_UL * (1, 2/3, 0, 0)
    ref = ul[:, :, None] * np.array([1.0, 2.0 / 3.0, 0.0, 0.0])
    scale = np.broadcast_to(ul[:, :, None], ref.shape).copy()

    # Exact closure check against nominal JPsi
    np.testing.assert_allclose(
        np.einsum("k,kr->r", ref.ravel(), response.reshape(-1, nreco)),
        nominal[0],
        rtol=1e-8,
        atol=1e-10,
    )

    data_4d = data.reshape(reco_shape).astype(np.float64)
    mc_counts_4d = (lumi * nominal).reshape((len(processes), *reco_shape))
    mc_var_4d = (lumi**2 * sumw2).reshape((len(processes), *reco_shape))
    dy_idx = processes.index("DY2to10")
    feedin_idx = processes.index("JPsiFeedIn")
    jpsi_4d = mc_counts_4d[processes.index("JPsi")] + mc_counts_4d[feedin_idx]
    hf_seed_4d = estimate_hf_seed(data_4d, jpsi_4d, mc_counts_4d[dy_idx], det_mass)

    # Detector axes (finite upper edge for Variable axis if open-ended)
    det_pt_finite = det_pt.copy()
    if not np.isfinite(det_pt_finite[-1]):
        det_pt_finite[-1] = max(det_pt_finite[-2] * 1.5, 100.0)
    gen_pt_finite = gen_pt.copy()
    if not np.isfinite(gen_pt_finite[-1]):
        gen_pt_finite[-1] = max(gen_pt_finite[-2] * 1.5, 100.0)

    reco_axes = [
        hist.axis.Variable(det_pt_finite, name="pt", underflow=False, overflow=False),
        hist.axis.Variable(det_absy, name="absy", underflow=False, overflow=False),
        hist.axis.Variable(det_mass, name="mass", underflow=False, overflow=False),
        hist.axis.Integer(0, nang, name="angle", underflow=False, overflow=False),
    ]
    gen_axes = [
        hist.axis.Variable(
            gen_pt_finite, name="ptVGen", underflow=False, overflow=False
        ),
        hist.axis.Variable(gen_absy, name="absYVGen", underflow=False, overflow=False),
        hist.axis.Integer(-1, 3, name="helicitySig", underflow=False, overflow=False),
    ]

    writer = tensorwriter.TensorWriter(
        systematic_type="normal",
        allow_negative_expectation=True,
        allow_empty_bin_migrations=True,
    )
    writer.add_channel(reco_axes, "jpsi")
    writer.add_data(data_4d, "jpsi")

    # Add MC processes (JPsi, JPsiFeedIn, DY2to10) in event counts
    for i, proc in enumerate(processes):
        writer.add_process(
            mc_counts_4d[i],
            proc,
            "jpsi",
            variances=mc_var_4d[i],
        )
    # Add HFBackground process (no MC stat variance, controlled by AxisExpModel)
    writer.add_process(
        hf_seed_4d, "HFBackground", "jpsi", variances=np.zeros(reco_shape)
    )

    # Book luminosity via hmeasured_response as for Upsilon,
    # so L(theta) scales the full fitted measured expectation L(theta) * R * H cleanly.
    writer.book_systematic(
        "lumi", constrained=True, groups=["luminosity", "experiment"]
    )

    # JPsiFeedIn prior for pT_gen < 20 migrating into reco pT >= 20.
    fi_nom = mc_counts_4d[feedin_idx]
    writer.add_systematic(
        [fi_nom * (feedin_norm_unc - 1.0), fi_nom * (1.0 / feedin_norm_unc - 1.0)],
        "CMS_JPsiFeedIn_norm",
        "JPsiFeedIn",
        "jpsi",
        as_difference=True,
        symmetrize=None,
        groups=["signalFeedIn"],
        constrained=True,
    )

    # DY normalization uncertainty (15% prior on HLT-filtered NanoV9 DY2to10)
    dy_nom = mc_counts_4d[dy_idx]
    writer.add_systematic(
        [dy_nom * (dy_norm_unc - 1.0), dy_nom * (1.0 / dy_norm_unc - 1.0)],
        "CMS_DY2to10_norm",
        "DY2to10",
        "jpsi",
        as_difference=True,
        symmetrize=None,
        groups=["DYtheory"],
        constrained=True,
    )

    # Prefiring and DY theory systematics
    for sname, affected in systematics.items():
        for proc, (up, down, group) in affected.items():
            u = (lumi * up).reshape(reco_shape)
            d = (lumi * down).reshape(reco_shape)
            shape = u if np.array_equal(up, -down) else [u, d]
            writer.add_systematic(
                shape,
                sname,
                proc,
                "jpsi",
                as_difference=True,
                symmetrize=None,
                groups=[group],
                constrained=True,
            )

    # Masked generator channel in pb (sigma * BR * [1, A0, A1, A2])
    writer.add_channel(gen_axes, "JPsi_masked", masked=True)
    writer.add_process(ref, "JPsi", "JPsi_masked", variances=np.zeros_like(ref))

    names = []
    for idx in np.ndindex(ref.shape):
        ipt, iy, ih = idx
        pname = (
            f"JPsi_H{COMPONENTS[ih]}_pt{gen_pt[ipt]:g}_absy{gen_absy[iy]:g}".replace(
                ".", "p"
            )
        )
        names.append(pname)
        step = scale[idx]
        gen_var = np.zeros_like(ref)
        gen_var[idx] = step
        reco_var = (lumi * step * response[idx]).reshape(reco_shape)
        writer.add_systematic(
            gen_var,
            pname,
            "JPsi",
            "JPsi_masked",
            as_difference=True,
            noi=True,
            constrained=False,
        )
        writer.add_systematic(
            reco_var,
            pname,
            "JPsi",
            "jpsi",
            as_difference=True,
            noi=True,
            constrained=False,
        )

    # Inject helicity and rate shifts into the second Asimov dataset.
    nparams = ref.size
    displacements = (
        ((-1.0) ** (np.arange(nparams) // 3)) * (0.04 + 0.02 * (np.arange(nparams) % 4))
    ).reshape(ref.shape)
    injected = ref + displacements * scale
    # Use a falling exponential HF background in the injection.
    centers = 0.5 * (det_mass[:-1] + det_mass[1:])
    x_m = (centers - centers[0]) / max(float(centers[-1] - centers[0]), 1e-6)
    hf_inj_4d = hf_seed_4d * np.exp(-0.4 * x_m)[None, None, :, None]
    for label, target, hf_bkg in (
        ("nominalAsimov", ref, hf_seed_4d),
        ("injectedAsimov", injected, hf_inj_4d),
    ):
        sig_shift = ((target - ref).ravel() @ response.reshape(-1, nreco)).reshape(
            reco_shape
        )
        exp_4d = mc_counts_4d.sum(axis=0) + lumi * sig_shift + hf_bkg
        if not np.isfinite(exp_4d).all() or np.any(exp_4d <= 0):
            raise ValueError(f"Nonpositive expectation in {label}: min={exp_4d.min()}")
        writer.add_pseudodata(exp_4d, label, "jpsi")

    card_path = directory / "jpsi_masked.hdf5"
    with staged_output(card_path) as tmp:
        writer.write(
            str(tmp.parent),
            tmp.name,
            meta_data_dict={
                "meta_info": {
                    "luminosity_pb_inverse": lumi,
                    "luminosity_uncertainty_factor": lumi_factor,
                    "det_pt_edges": det_pt.tolist(),
                    "gen_pt_edges": gen_pt.tolist(),
                    "absy_edges": det_absy.tolist(),
                    "mass_edges": det_mass.tolist(),
                    "n_angle_bins": nang,
                    "masked_units": "pb per bin, sigma*BR times [1,A0,A1,A2]",
                    "param_model": (
                        "AxisExpModel jpsi HFBackground mass "
                        f"{cell_axes} {slope_axes}"
                    ),
                    "omitted_raw_dy_scales": omitted_scales,
                }
            },
        )
        with h5py.File(tmp, "r+") as f:
            mr = f.create_group("hmeasured_response")
            mr.attrs.update(exposure_parameter="lumi", exposure_up=lumi_factor)
            g = f.create_group("jpsi")
            g["names"] = np.array(names, dtype=h5py.string_dtype())
            g["components"] = np.array(COMPONENTS, dtype=h5py.string_dtype())
            g["reference_pb"] = ref
            g["step_pb"] = scale
            g["injected_pb"] = injected
            g["gen_pt_edges"] = gen_pt
            g["gen_absy_edges"] = gen_absy
            g["det_pt_edges"] = det_pt
            g["det_mass_edges"] = det_mass
            g.attrs["luminosity_pb_inverse"] = lumi

    print(
        f"Wrote Rabbit card: {card_path} ({nreco} reco bins, {nparams} helicity NOIs)",
        flush=True,
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory", type=Path)
    p.add_argument(
        "--cell-axes", default="pt,absy", help="HF amplitude axes used by the fit"
    )
    p.add_argument(
        "--slope-axes", default="pt,absy", help="HF slope axes used by the fit"
    )
    p.add_argument(
        "--keep-mass-edges",
        action="store_true",
        help="Retain all mass bins, including any trigger turn-on regions",
    )
    args = p.parse_args()
    build(
        args.directory,
        trim_mass_edges=not args.keep_mass_edges,
        cell_axes=args.cell_axes,
        slope_axes=args.slope_axes,
    )


if __name__ == "__main__":
    main()
