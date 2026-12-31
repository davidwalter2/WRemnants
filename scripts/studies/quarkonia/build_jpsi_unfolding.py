"""Build angular quantile map, pre-FSR Pythia prior, and 4D detector/truth response for J/psi unfolding.

Detector axes are a rectangular 4D grid (pt, absy, mass, angle) so Rabbit's
AxisExpModel can float per-(pt, absy, angle) exponential HF background directly
on the mass axis alongside the 4 parity-even helicity cross sections
(H_UL, H_0, H_1, H_2) in each (ptVGen, absYVGen) truth bin.
"""

import argparse
import hashlib
import json
from pathlib import Path

import h5py
import numpy as np
import uproot
from scipy import linalg

from wremnants.jpsi_samples import BR_MUMU, PRE_ALCARECO_EVENTS

PROCESSES = ("JPsi", "JPsiFeedIn", "DY2to10")
HELICITY = ("UL", "A0", "A1", "A2")

DEFAULT_DET_PT = np.array([20.0, 22.0, 24.0, 26.0, 28.0, 30.0, 33.0, 37.0, 42.0, 50.0, 65.0, np.inf])
DEFAULT_GEN_PT = np.array([20.0, 24.0, 28.0, 33.0, 42.0, 65.0, np.inf])
DEFAULT_ABSY = np.array([0.0, 0.6, 1.2, 1.8, 2.4])
DEFAULT_MASS = np.array(
    [2.90, 2.94, 2.98, 3.01, 3.04, 3.065, 3.085, 3.105, 3.125, 3.15, 3.18, 3.22, 3.26, 3.30]
)
DEFAULT_ABS_PHI_OVER_PI = np.array([0.0, 0.25, 0.50, 0.75, 1.0])
FINE_COS = 200
NCOS = 4


def basis(c, phi):
    """Normalized parity-even Collins-Soper angular basis for (H_UL, H_0, H_1, H_2)."""
    sin2 = np.maximum(0.0, 1.0 - c * c)
    mixed = 2.0 * c * np.sqrt(sin2) * np.cos(phi)
    transverse = sin2 * np.cos(2.0 * phi)
    return 0.75 * np.stack(
        (1.0 + c * c, 0.5 * (1.0 - 3.0 * c * c), mixed, 0.5 * transverse), axis=-1
    )


def projectors(c, phi):
    """Orthonormal csAngularMoments projectors for (UL, 0, 1, 2)."""
    sin2 = np.maximum(0.0, 1.0 - c * c)
    return np.stack(
        (
            np.ones_like(c),
            4.0 - 10.0 * c * c,
            10.0 * c * np.sqrt(sin2) * np.cos(phi),
            10.0 * sin2 * np.cos(2.0 * phi),
        ),
        axis=-1,
    )


def verify_angular_basis():
    c, weights = np.polynomial.legendre.leggauss(12)
    c, phi = np.meshgrid(c, np.arange(16) * 2.0 * np.pi / 16, indexing="ij")
    ang = basis(c, phi)
    resp = np.einsum("cpk,cpl,c->kl", projectors(c, phi), ang, weights / 32.0)
    np.testing.assert_allclose(resp, np.eye(4), atol=1e-13)
    np.testing.assert_allclose(ang[:, :, 0] + (2.0 / 3.0) * ang[:, :, 1], 1.0, atol=2e-15)
    return float(np.max(np.abs(resp - np.eye(4))))


def fold_hash(event):
    x = np.asarray(event, dtype=np.uint64)
    x = (x ^ (x >> np.uint64(30))) * np.uint64(0xBF58476D1CE4E5B9)
    x = (x ^ (x >> np.uint64(27))) * np.uint64(0x94D049BB133111EB)
    x = x ^ (x >> np.uint64(31))
    return (x & np.uint64(1)).astype(np.int64)


def load_pythia_prior(gen_dir, gen_pt_edges, absy_edges):
    """Aggregate stratified Pythia8 pre-FSR reference and exact Pt8toInf filter xsec."""
    gen_dir = Path(gen_dir)
    npt = len(gen_pt_edges) - 1
    ny = len(absy_edges) - 1
    strata_moments = {}
    strata_xsec = {}
    strata_filt_pt8 = {}
    strata_filt_pt0 = {}
    angular_sum = np.zeros(3)
    angular_var = np.zeros(3)
    total_accepted = 0

    files = sorted(gen_dir.glob("gen_*.csv.json"))
    if not files:
        raise FileNotFoundError(f"No gen_*.csv.json files in {gen_dir}")

    for meta_path in files:
        meta = json.loads(meta_path.read_text())
        key = tuple(meta["pthat"])
        sigma_pb = float(meta["sigma_pb"])
        sumw = float(meta["sumw"])
        total_accepted += int(meta["accepted"])
        strata_xsec.setdefault(key, []).append(sigma_pb)
        strata_filt_pt8.setdefault(key, []).append(
            sigma_pb * float(meta["pass_pt8toInf_sumw"]) / sumw
        )
        strata_filt_pt0.setdefault(key, []).append(
            sigma_pb * float(meta["pass_pt0to8_sumw"]) / sumw
        )

        csv_path = meta_path.with_suffix("")
        mom = np.zeros((npt, ny, 4))
        if int(meta["decays_written"]) > 0:
            arr = np.genfromtxt(csv_path, delimiter=",", names=True)
            if arr.ndim == 0:
                arr = arr.reshape(1)
            ipt = np.searchsorted(gen_pt_edges, arr["pt"], side="right") - 1
            iy = np.searchsorted(absy_edges, np.abs(arr["y"]), side="right") - 1
            good = (ipt >= 0) & (ipt < npt) & (iy >= 0) & (iy < ny)
            if np.any(good):
                w = arr["weight"][good] * (sigma_pb / sumw) * BR_MUMU
                proj = projectors(arr["costheta"][good], arr["phi"][good])
                for h in range(4):
                    np.add.at(mom[:, :, h], (ipt[good], iy[good]), w * proj[:, h])
                # Isotropy check: isotropic expectation is (A0, A1, A2) = (2/3, 0, 0)
                iso_dev = proj[:, 1:] - np.array([2.0 / 3.0, 0.0, 0.0])
                angular_sum += iso_dev.sum(axis=0)
                angular_var += (iso_dev ** 2).sum(axis=0)
        strata_moments.setdefault(key, []).append(mom)

    n_strata = len(strata_moments)
    rep_counts = {len(v) for v in strata_moments.values()}
    if len(rep_counts) != 1 or next(iter(rep_counts)) < 2:
        raise ValueError(f"Expected >=2 equal replicas per stratum, got {rep_counts}")
    n_rep = next(iter(rep_counts))

    mean_moments = sum(np.mean(v, axis=0) for v in strata_moments.values())
    sigma_ul = mean_moments[..., 0]
    cov_ul = np.zeros((npt * ny, npt * ny))
    for reps in strata_moments.values():
        mat = np.stack([r[..., 0].ravel() for r in reps], axis=0)
        cov_ul += np.cov(mat, rowvar=False) / n_rep

    sigma_total_pb = float(sum(np.mean(v) for v in strata_xsec.values()))
    sigma_filt_pt8_pb = float(sum(np.mean(v) for v in strata_filt_pt8.values()))
    sigma_filt_pt8_err = float(
        np.sqrt(sum(np.var(v, ddof=1) / n_rep for v in strata_filt_pt8.values()))
    )
    sigma_filt_pt0_pb = float(sum(np.mean(v) for v in strata_filt_pt0.values()))
    # Effective pb per generated MC event (including PDG BR(J/psi -> mu mu))
    pb_per_event = {
        "pt8toInf": sigma_filt_pt8_pb * BR_MUMU / PRE_ALCARECO_EVENTS["pt8toInf"],
        "pt0to8": sigma_filt_pt0_pb * BR_MUMU / PRE_ALCARECO_EVENTS["pt0to8"],
    }
    isotropy_pulls = (angular_sum / np.sqrt(np.maximum(angular_var, 1.0))).tolist()
    info = dict(
        n_strata=n_strata,
        n_replicas=n_rep,
        total_accepted_events=total_accepted,
        inclusive_pythia_xsec_pb=sigma_total_pb,
        pt8toInf_filtered_xsec_pb=sigma_filt_pt8_pb,
        pt8toInf_filtered_xsec_err_pb=sigma_filt_pt8_err,
        pt8toInf_filter_eff=sigma_filt_pt8_pb / sigma_total_pb,
        pt0to8_filtered_xsec_pb=sigma_filt_pt0_pb,
        pb_per_event=pb_per_event,
        grid_sigma_times_BR_pb=float(sigma_ul.sum()),
        isotropy_pulls_A0_A1_A2=isotropy_pulls,
    )
    return mean_moments, cov_ul, info


def shard_files(source, sample):
    paths = sorted(Path(source).glob(f"{sample}_*of*.root"))
    paths = [p for p in paths if "_raw_" not in p.name and ".part." not in p.name]
    if not paths:
        raise FileNotFoundError(f"No shards for {sample} in {source}")
    return paths


def iter_chunks(paths, branches, step_size=500000):
    for p in paths:
        with uproot.open(p) as f:
            tree = f["Events"]
            if tree.num_entries == 0:
                continue
            for arr in tree.iterate(branches, step_size=step_size, library="np"):
                yield arr


def train_angular_quantiles(source, det_pt, absy, mass, abs_phi_over_pi, pb_per_event):
    """Build conditional cos(theta*) quantile edges per (pt, absy, abs_phi_band) from MC."""
    npt = len(det_pt) - 1
    ny = len(absy) - 1
    nphi = len(abs_phi_over_pi) - 1
    # Fine cos(theta*) histograms in [-1, 1] per (fold, pt, absy, phi_band)
    fine = np.zeros((2, npt, ny, nphi, FINE_COS))
    c_edges = np.linspace(-1.0, 1.0, FINE_COS + 1)

    for sample in ("pt8toInf", "dy2to10"):
        is_sig = sample == "pt8toInf"
        branches = ["pt", "y", "mass", "costheta", "phi", "event", "weight", "prefireNom"]
        if is_sig:
            branches.append("matched")
        for a in iter_chunks(shard_files(source, sample), branches):
            w = a["weight"].astype(np.float64) * a["prefireNom"].astype(np.float64)
            if is_sig:
                m = a["matched"].astype(bool)
                a = {k: v[m] for k, v in a.items()}
                w = w[m] * pb_per_event[sample]
            ipt = np.searchsorted(det_pt, a["pt"], side="right") - 1
            iy = np.searchsorted(absy, np.abs(a["y"]), side="right") - 1
            im = np.searchsorted(mass, a["mass"], side="right") - 1
            aphi = np.abs((a["phi"] + np.pi) % (2.0 * np.pi) - np.pi) / np.pi
            iphi = np.clip(np.searchsorted(abs_phi_over_pi, aphi, side="right") - 1, 0, nphi - 1)
            ic = np.clip(np.searchsorted(c_edges, a["costheta"], side="right") - 1, 0, FINE_COS - 1)
            ok = (ipt >= 0) & (ipt < npt) & (iy >= 0) & (iy < ny) & (im >= 0) & (im < len(mass) - 1)
            if not np.any(ok):
                continue
            fl = fold_hash(a["event"][ok])
            np.add.at(fine, (fl, ipt[ok], iy[ok], iphi[ok], ic[ok]), w[ok])

    total = fine.sum(axis=0)
    # Build monotone quantile boundaries in [-1, 1] for each (pt, absy, phi_band)
    cos_edges = np.zeros((npt, ny, nphi, NCOS + 1))
    qs = np.linspace(0.0, 1.0, NCOS + 1)
    for ipt in range(npt):
        for iy in range(ny):
            for iphi in range(nphi):
                h = np.maximum(total[ipt, iy, iphi], 0.0)
                if h.sum() <= 0:
                    cos_edges[ipt, iy, iphi] = np.linspace(-1.0, 1.0, NCOS + 1)
                else:
                    cdf = np.concatenate([[0.0], np.cumsum(h) / h.sum()])
                    edges = np.interp(qs, cdf, c_edges)
                    edges[0] = -1.0
                    edges[-1] = 1.0
                    cos_edges[ipt, iy, iphi] = edges
    return cos_edges


def angle_bin(costheta, phi, ipt, iy, abs_phi_over_pi, cos_edges):
    nphi = len(abs_phi_over_pi) - 1
    aphi = np.abs((phi + np.pi) % (2.0 * np.pi) - np.pi) / np.pi
    iphi = np.clip(np.searchsorted(abs_phi_over_pi, aphi, side="right") - 1, 0, nphi - 1)
    # Vectorized lookup against per-(ipt, iy, iphi) cos(theta*) edges
    edges = cos_edges[ipt, iy, iphi]  # shape (N, NCOS+1)
    # Count how many interior edges costheta >= edge
    icos = np.sum(costheta[:, None] >= edges[:, 1:-1], axis=1)
    return icos * nphi + iphi


def to_2d_float64(arr):
    if arr.dtype == object:
        return np.vstack(arr).astype(np.float64)
    return np.asarray(arr, dtype=np.float64)


def read_syst_names(paths):
    names = None
    for p in paths:
        with uproot.open(p) as f:
            meta = json.loads(str(f["metadata"]))
        s = meta.get("syst_weight_names", [])
        if names is None:
            names = s
        elif names != s:
            raise ValueError(f"Mismatched syst_weight_names in {p}")
    return names or []


def build(source, outdir, gen_dir, det_pt, gen_pt, absy, mass, abs_phi_over_pi, include_pt0to8=False):
    basis_err = verify_angular_basis()
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    prior_moments, cov_ul, prior_info = load_pythia_prior(gen_dir, gen_pt, absy)
    sigma_ul = prior_moments[..., 0]  # shape (ngpt, ny)
    pb_per_event = prior_info["pb_per_event"]
    print("Pythia prior summary:", json.dumps(prior_info, indent=2), flush=True)

    cos_edges = train_angular_quantiles(source, det_pt, absy, mass, abs_phi_over_pi, pb_per_event)

    npt = len(det_pt) - 1
    ny = len(absy) - 1
    nm = len(mass) - 1
    nphi = len(abs_phi_over_pi) - 1
    nang = NCOS * nphi
    ngpt = len(gen_pt) - 1
    nreco = npt * ny * nm * nang
    reco_shape = (npt, ny, nm, nang)

    data_counts = np.zeros(nreco, dtype=np.int64)
    nominal_pb = np.zeros((2, len(PROCESSES), nreco), dtype=np.float64)
    sumw2_pb2 = np.zeros((2, len(PROCESSES), nreco), dtype=np.float64)
    signal_resp = np.zeros((2, ngpt, ny, 4, nreco), dtype=np.float64)

    # 1. Fill Data
    for a in iter_chunks(shard_files(source, "data"), ["pt", "y", "mass", "costheta", "phi"]):
        ipt = np.searchsorted(det_pt, a["pt"], side="right") - 1
        iy = np.searchsorted(absy, np.abs(a["y"]), side="right") - 1
        im = np.searchsorted(mass, a["mass"], side="right") - 1
        ok = (ipt >= 0) & (ipt < npt) & (iy >= 0) & (iy < ny) & (im >= 0) & (im < nm)
        if not np.any(ok):
            continue
        ia = angle_bin(a["costheta"][ok], a["phi"][ok], ipt[ok], iy[ok], abs_phi_over_pi, cos_edges)
        r = np.ravel_multi_index((ipt[ok], iy[ok], im[ok], ia), reco_shape)
        data_counts += np.bincount(r, minlength=nreco)

    # 2. Fill Signal MC (pt8toInf, optionally pt0to8) + prefiring variations
    sig_samples = ["pt8toInf", "pt0to8"] if include_pt0to8 else ["pt8toInf"]
    sig_syst_names = read_syst_names(shard_files(source, "pt8toInf"))
    sig_syst_delta = np.zeros((len(sig_syst_names), 2, nreco), dtype=np.float64)  # JPsi, JPsiFeedIn
    sig_unmatched_pb = 0.0
    sig_feedin_pb = np.zeros(2)  # [outside |Y|, pT < 20]

    for sample in sig_samples:
        branches = [
            "pt", "y", "mass", "costheta", "phi", "event", "weight",
            "matched", "angleStatus", "genpt", "geny", "gencostheta", "genphi",
            "prefireNom", "systWeights",
        ]
        scale_pb = pb_per_event[sample]
        for a in iter_chunks(shard_files(source, sample), branches):
            ipt = np.searchsorted(det_pt, a["pt"], side="right") - 1
            iy = np.searchsorted(absy, np.abs(a["y"]), side="right") - 1
            im = np.searchsorted(mass, a["mass"], side="right") - 1
            ok = (ipt >= 0) & (ipt < npt) & (iy >= 0) & (iy < ny) & (im >= 0) & (im < nm)
            if not np.any(ok):
                continue
            a = {k: v[ok] for k, v in a.items()}
            ipt, iy, im = ipt[ok], iy[ok], im[ok]
            ia = angle_bin(a["costheta"], a["phi"], ipt, iy, abs_phi_over_pi, cos_edges)
            r = np.ravel_multi_index((ipt, iy, im, ia), reco_shape)

            w_base = a["weight"].astype(np.float64) * scale_pb
            pf_nom = a["prefireNom"].astype(np.float64)
            w = w_base * pf_nom

            matched = a["matched"].astype(bool) & (a["angleStatus"] > 0)
            sig_unmatched_pb += float(w[~matched].sum())
            if not np.any(matched):
                continue

            r_m = r[matched]
            w_m = w[matched]
            w_base_m = w_base[matched]
            pf_nom_m = pf_nom[matched]
            ev_m = a["event"][matched]
            split = fold_hash(ev_m ^ np.uint64(0xDF900294D8F554A5))

            gpt = a["genpt"][matched]
            gy = np.abs(a["geny"][matched])
            gc = a["gencostheta"][matched]
            gphi = a["genphi"][matched]
            igpt = np.searchsorted(gen_pt, gpt, side="right") - 1
            igy = np.searchsorted(absy, gy, side="right") - 1
            in_dom = (igpt >= 0) & (igpt < ngpt) & (igy >= 0) & (igy < ny)

            proc = np.where(in_dom, 0, 1)  # 0=JPsi, 1=JPsiFeedIn
            idx_c = (split * len(PROCESSES) + proc) * nreco + r_m
            nominal_pb += np.bincount(idx_c, weights=w_m, minlength=nominal_pb.size).reshape(nominal_pb.shape)
            sumw2_pb2 += np.bincount(idx_c, weights=w_m**2, minlength=sumw2_pb2.size).reshape(sumw2_pb2.shape)

            if np.any(~in_dom):
                sig_feedin_pb[0] += float(w_m[~in_dom & (igpt >= 0)].sum())
                sig_feedin_pb[1] += float(w_m[~in_dom & (igpt < 0)].sum())

            if np.any(in_dom):
                ang = basis(gc[in_dom], gphi[in_dom])
                w_in = w_m[in_dom]
                idx_r = np.ravel_multi_index(
                    (split[in_dom], igpt[in_dom], igy[in_dom], r_m[in_dom]),
                    (2, ngpt, ny, nreco),
                )
                for h in range(4):
                    signal_resp[:, :, :, h, :] += np.bincount(
                        idx_r, weights=w_in * ang[:, h], minlength=2 * ngpt * ny * nreco
                    ).reshape(2, ngpt, ny, nreco)

            if sig_syst_names:
                varied = to_2d_float64(a["systWeights"][matched])
                for j in range(len(sig_syst_names)):
                    dw = w_base_m * (varied[:, j] - pf_nom_m)
                    idx_s = proc * nreco + r_m
                    sig_syst_delta[j] += np.bincount(idx_s, weights=dw, minlength=2 * nreco).reshape(2, nreco)

    # 3. Fill DY2to10 MC + systematics
    dy_paths = shard_files(source, "dy2to10")
    dy_syst_names = read_syst_names(dy_paths)
    dy_syst_delta = np.zeros((len(dy_syst_names), nreco), dtype=np.float64)
    dy_branches = ["pt", "y", "mass", "costheta", "phi", "event", "weight", "prefireNom", "systWeights"]
    for a in iter_chunks(dy_paths, dy_branches):
        ipt = np.searchsorted(det_pt, a["pt"], side="right") - 1
        iy = np.searchsorted(absy, np.abs(a["y"]), side="right") - 1
        im = np.searchsorted(mass, a["mass"], side="right") - 1
        ok = (ipt >= 0) & (ipt < npt) & (iy >= 0) & (iy < ny) & (im >= 0) & (im < nm)
        if not np.any(ok):
            continue
        a = {k: v[ok] for k, v in a.items()}
        ipt, iy, im = ipt[ok], iy[ok], im[ok]
        ia = angle_bin(a["costheta"], a["phi"], ipt, iy, abs_phi_over_pi, cos_edges)
        r = np.ravel_multi_index((ipt, iy, im, ia), reco_shape)

        w_base = a["weight"].astype(np.float64)
        pf_nom = a["prefireNom"].astype(np.float64)
        w = w_base * pf_nom
        split = fold_hash(a["event"] ^ np.uint64(0xDF900294D8F554A5))
        idx_c = (split * len(PROCESSES) + 2) * nreco + r
        nominal_pb += np.bincount(idx_c, weights=w, minlength=nominal_pb.size).reshape(nominal_pb.shape)
        sumw2_pb2 += np.bincount(idx_c, weights=w**2, minlength=sumw2_pb2.size).reshape(sumw2_pb2.shape)
        if dy_syst_names:
            varied = to_2d_float64(a["systWeights"])
            for j in range(len(dy_syst_names)):
                dw = w_base * (varied[:, j] - pf_nom)
                dy_syst_delta[j] += np.bincount(r, weights=dw, minlength=nreco)

    # Check exact isotropic closure: sum_g (R_UL + 2/3 R_0) == nominal JPsi
    np.testing.assert_allclose(
        (signal_resp[:, :, :, 0, :] + (2.0 / 3.0) * signal_resp[:, :, :, 1, :]).sum(axis=(1, 2)),
        nominal_pb[:, 0, :],
        rtol=1e-10,
        atol=1e-12,
    )

    nom_total = nominal_pb.sum(axis=0)  # (3, nreco)
    var_total = sumw2_pb2.sum(axis=0)
    resp_total = signal_resp.sum(axis=0)  # (ngpt, ny, 4, nreco)
    response_per_pb = resp_total / sigma_ul[:, :, None, None]

    # Split-MC & Fisher condition number diagnostics (signal-only Poisson metric)
    design = signal_resp.reshape(2, ngpt * ny * 4, nreco)
    mu_sig = np.maximum(nom_total.sum(axis=0), 1e-12)
    design_w = design / np.sqrt(mu_sig)
    mean_d = design_w.sum(axis=0)
    diff_d = design_w[0] - design_w[1]
    lengths = np.linalg.norm(mean_d, axis=1)
    mean_n = mean_d / np.maximum(lengths[:, None], 1e-30)
    diff_n = diff_d / np.maximum(lengths[:, None], 1e-30)
    gmat = mean_n @ mean_n.T
    eig = linalg.eigvalsh(gmat)
    split_val, _ = linalg.eigh(diff_n @ diff_n.T, gmat, subset_by_index=[len(gmat) - 1, len(gmat) - 1])

    # Load luminosity if available
    lumi_path = Path(source) / "luminosity.json"
    lumi_fb = json.loads(lumi_path.read_text())["recorded_fb"] if lumi_path.exists() else 16.8068

    out_h5 = outdir / "jpsi_response.hdf5"
    with h5py.File(out_h5.with_suffix(".part"), "w") as out:
        for k, v in (
            ("det_pt_edges", det_pt),
            ("det_absy_edges", absy),
            ("det_mass_edges", mass),
            ("abs_phi_edges_over_pi", abs_phi_over_pi),
            ("cos_quantile_edges", cos_edges),
            ("gen_pt_edges", gen_pt),
            ("gen_absy_edges", absy),
            ("reference_ul_pb", sigma_ul),
            ("reference_ul_cov_pb2", cov_ul),
            ("gen_moment_estimates_pb", prior_moments),
            ("response_per_pb", response_per_pb),
            ("nominal_pb", nom_total),
            ("sumw2_pb2", var_total),
            ("data", data_counts),
        ):
            out.create_dataset(k, data=v, compression="lzf")
        sgrp = out.create_group("detector_systematics_pb")
        if sig_syst_names:
            for iproc, pname in ((0, "JPsi"), (1, "JPsiFeedIn")):
                pg = sgrp.create_group(pname)
                for j, sname in enumerate(sig_syst_names):
                    pg.create_dataset(sname, data=sig_syst_delta[j, iproc], compression="lzf")
        if dy_syst_names:
            pg = sgrp.create_group("DY2to10")
            for j, sname in enumerate(dy_syst_names):
                pg.create_dataset(sname, data=dy_syst_delta[j], compression="lzf")
        out.attrs.update(
            processes=json.dumps(PROCESSES),
            helicity_order=json.dumps(HELICITY),
            n_costheta_bins=NCOS,
            n_phi_bins=nphi,
            luminosity_pb_inverse=float(lumi_fb * 1000.0),
            prior_info=json.dumps(prior_info),
            basis_error=basis_err,
            unmatched_signal_pb=sig_unmatched_pb,
            feedin_pb=json.dumps(sig_feedin_pb.tolist()),
        )
    out_h5.with_suffix(".part").replace(out_h5)

    data_4d = data_counts.reshape(reco_shape)
    report = dict(
        data_total=int(data_counts.sum()),
        luminosity_fb=float(lumi_fb),
        reco_shape=list(reco_shape),
        n_reco_bins=int(nreco),
        min_data_per_pt_y_mass=int(data_4d.sum(axis=3).min()),
        min_data_per_bin=int(data_counts.min()),
        n_zero_data_bins=int(np.sum(data_counts == 0)),
        total_nominal_pb={p: float(nom_total[i].sum()) for i, p in enumerate(PROCESSES)},
        unmatched_signal_pb=sig_unmatched_pb,
        feedin_pb={"outside_absy": float(sig_feedin_pb[0]), "pt_below_20": float(sig_feedin_pb[1])},
        gen_shape=[ngpt, ny, 4],
        n_helicity_params=int(ngpt * ny * 4),
        rank=int(np.sum(eig > eig[-1] * 1e-12)),
        condition_number=float(np.sqrt(eig[-1] / max(eig[0], 1e-30))),
        split_mc_fraction=float(np.sqrt(max(split_val[0], 0.0))),
        prior_info=prior_info,
    )
    (outdir / "jpsi_response.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2), flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path, help="Directory with scanned ROOT shards and luminosity.json")
    p.add_argument("outdir", type=Path, help="Output directory for jpsi_response.hdf5")
    p.add_argument("--gen-dir", type=Path, default=None, help="Directory with Pythia8 gen_*.csv.json")
    p.add_argument("--det-pt-edges", type=float, nargs="+", default=DEFAULT_DET_PT.tolist())
    p.add_argument("--gen-pt-edges", type=float, nargs="+", default=DEFAULT_GEN_PT.tolist())
    p.add_argument("--abs-y-edges", type=float, nargs="+", default=DEFAULT_ABSY.tolist())
    p.add_argument("--mass-edges", type=float, nargs="+", default=DEFAULT_MASS.tolist())
    p.add_argument("--include-pt0to8", action="store_true")
    args = p.parse_args()
    build(
        args.source,
        args.outdir,
        args.gen_dir or (args.source / "gen"),
        np.asarray(args.det_pt_edges, dtype=float),
        np.asarray(args.gen_pt_edges, dtype=float),
        np.asarray(args.abs_y_edges, dtype=float),
        np.asarray(args.mass_edges, dtype=float),
        DEFAULT_ABS_PHI_OVER_PI,
        include_pt0to8=args.include_pt0to8,
    )


if __name__ == "__main__":
    main()
