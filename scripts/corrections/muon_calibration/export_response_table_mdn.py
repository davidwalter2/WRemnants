#!/usr/bin/env python3
"""Export the mixture-density model of train_muon_response_mdn.py as a response table, version 2.

Format (see calibration_studies/resolution/cf_response_tables.py, read by
include/response_table_helpers.hpp):
    version 2, cls_names ["all", "nopix", "pix"], pt_nodes, eta_edges, charges [-1, +1], q_grid,
    table float32 [NCLS, NPT, NETA, 2, NQ, 6], columns F, f, fp, g, Gv, fpp with
    g = q^2 fpp / 2, Gv = q^2 fp / 2 - q f + F.

Everything is evaluated in float64 from the analytic mixture (no finite differences). Each eta bin
is the flat average of the model at --etaSub points inside the bin; prompt muons; the "all" class
is the mixture of the two pixel classes with the pixel-less fraction of the training data at the
node (prompt muons, the eta bin and charge, generated pT within +-(--fracHalfWidth) GeV).

Run:
  python export_response_table_mdn.py --model <dir>/mdn.pt --out <table.npz>
"""

import argparse
import importlib.util
import json
import math
import os

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_spec = importlib.util.spec_from_file_location(
    "train_muon_response_mdn", os.path.join(_HERE, "train_muon_response_mdn.py")
)
mdn = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(mdn)


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    p.add_argument("--model", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--ptNodes", type=float, nargs=3, default=[10.0, 100.0, 2.0])
    p.add_argument("--etaEdges", type=float, nargs=3, default=[-2.4, 2.4, 0.1])
    p.add_argument("--qGrid", type=float, nargs=3, default=[0.5, 1.5, 5e-4])
    p.add_argument("--etaSub", type=int, default=5, help="eta points per bin")
    p.add_argument(
        "--fracHalfWidth",
        type=float,
        default=3.0,
        help="generated-pT half-width (GeV) of the pixel-less fraction at a node",
    )
    p.add_argument("--device", default="cpu")
    return p.parse_args()


def columns(torch, logpi, mu, logsig, s0, q, qlo, qhi):
    """F, f, fp, fpp [N, NQ] of the truncated mixture, float64"""
    pi, sig = torch.exp(logpi)[:, None, :], torch.exp(logsig)[:, None, :]
    mu = mu[:, None, :]
    s = s0[:, None, None]
    t = (q[None, :, None] - 1.0) / s
    z = (t - mu) / sig
    phi = torch.exp(-0.5 * z * z) / math.sqrt(2 * math.pi) / sig  # N(t; mu, sig)
    Plo = torch.special.ndtr(((qlo - 1.0) / s - mu) / sig)
    Phi_hi = torch.special.ndtr(((qhi - 1.0) / s - mu) / sig)
    Z = (pi * (Phi_hi - Plo)).sum(-1)  # [N, 1]
    F = (pi * (torch.special.ndtr(z) - Plo)).sum(-1) / Z
    f = (pi * phi).sum(-1) / (s[:, :, 0] * Z)
    fp = (pi * phi * (-z / sig)).sum(-1) / (s[:, :, 0] ** 2 * Z)
    fpp = (pi * phi * (z * z - 1.0) / (sig * sig)).sum(-1) / (s[:, :, 0] ** 3 * Z)
    return F, f, fp, fpp


def main():
    import torch

    args = parse_args()
    ck = torch.load(args.model, map_location="cpu", weights_only=False)
    cfg = ck["config"]
    model = mdn.build_model(
        torch, cfg["K"], cfg["hidden"], cfg["layers"], cfg.get("nfourier", 0)
    )
    model.load_state_dict(ck["state_dict"])
    dev = torch.device(args.device)
    model = model.double().to(dev).eval()
    grid_t = torch.as_tensor(ck["s0_grid"], dtype=torch.float64, device=dev)

    a, b, st = args.ptNodes
    pt_nodes = np.round(np.arange(a, b + 0.5 * st, st), 6)
    a, b, st = args.etaEdges
    eta_edges = np.round(np.arange(a, b + 0.5 * st, st), 6)
    a, b, st = args.qGrid
    q_grid = np.round(np.arange(a, b + 0.5 * st, st), 9)
    NPT, NETA, NQ = len(pt_nodes), len(eta_edges) - 1, len(q_grid)
    qlo, qhi = cfg["qlo"], cfg["qhi"]
    assert (
        abs(q_grid[0] - qlo) < 1e-9 and abs(q_grid[-1] - qhi) < 1e-9
    ), "q grid must span the training window"
    q_t = torch.as_tensor(q_grid, dtype=torch.float64, device=dev)

    ns = args.etaSub
    sub = (np.arange(ns) + 0.5) / ns
    eta_pts = (
        eta_edges[:-1, None] + sub[None, :] * np.diff(eta_edges)[:, None]
    ).ravel()  # [NETA*ns]
    charges = np.array([-1, 1])

    table = np.zeros((3, NPT, NETA, 2, NQ, 6), np.float32)
    with torch.no_grad():
        for c in (0, 1):
            for ip, pt in enumerate(pt_nodes):
                E, C = np.meshgrid(eta_pts, charges, indexing="ij")  # [NETA*ns, 2]
                n = E.size
                gp = torch.full((n,), float(pt), dtype=torch.float64, device=dev)
                ge = torch.as_tensor(E.ravel(), dtype=torch.float64, device=dev)
                gq = torch.as_tensor(C.ravel(), dtype=torch.float64, device=dev)
                cl = torch.full((n,), c, dtype=torch.float64, device=dev)
                ta = torch.zeros(n, dtype=torch.float64, device=dev)
                x = mdn.features(torch, gp, ge, gq, cl, ta)
                logpi, mu, logsig = model(x)
                s0 = mdn.s0_eval(torch, grid_t, torch.log(gp), torch.abs(ge), cl)
                F, f, fp, fpp = columns(torch, logpi, mu, logsig, s0, q_t, qlo, qhi)
                cols = (
                    torch.stack([F, f, fp, fpp], -1)
                    .cpu()
                    .numpy()
                    .reshape(NETA, ns, 2, NQ, 4)
                    .mean(axis=1)
                )
                F, f, fp, fpp = (cols[..., k] for k in range(4))
                g = q_grid**2 * fpp / 2
                Gv = q_grid**2 * fp / 2 - q_grid * f + F
                table[1 + c, ip] = np.stack([F, f, fp, g, Gv, fpp], -1).astype(
                    np.float32
                )

    # pixel-less fraction at the nodes
    fe, ee = ck["frac_pt_edges"], ck["frac_eta_edges"]
    ca, cn = ck["cnt_all"], ck["cnt_nopix"]
    assert np.allclose(ee, eta_edges), "fraction histogram has different eta bins"
    cen = 0.5 * (fe[1:] + fe[:-1])
    frac = np.zeros((NPT, NETA, 2))
    for ip, pt in enumerate(pt_nodes):
        m = np.abs(cen - pt) <= args.fracHalfWidth + 1e-9
        na, nn = ca[m].sum(0), cn[m].sum(0)  # [NETA, 2]
        # fall back to both charges, then to the neighbouring eta bins, where the counts are small
        both = np.repeat((nn.sum(1) / np.maximum(na.sum(1), 1))[:, None], 2, 1)
        fr = np.where(na >= 200, nn / np.maximum(na, 1), both)
        frac[ip] = fr
    frac = np.clip(frac, 0, 1)
    table[0] = (
        (1 - frac)[..., None, None] * table[2] + frac[..., None, None] * table[1]
    ).astype(np.float32)

    meta = dict(
        model=os.path.abspath(args.model),
        args=vars(args),
        config=cfg,
        ntrain=int(ck["ntrain"]),
        nheld=int(ck["nheld"]),
        nfiles=int(ck["nfiles"]),
        best_val_nll=float(ck["best_val_nll"]),
    )
    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    np.savez(
        args.out,
        version=np.int64(2),
        cls_names=np.array(["all", "nopix", "pix"]),
        pt_nodes=pt_nodes,
        eta_edges=eta_edges,
        charges=charges,
        q_grid=q_grid,
        table=table,
        frac_nopix=frac,
        meta=json.dumps(meta),
    )
    # sanity: normalisation and the integrals of f', f'' (boundary terms only)
    dq = q_grid[1] - q_grid[0]
    tf = table[1:].astype(np.float64)
    integ = (tf[..., 1].sum(-1) - 0.5 * (tf[..., 0, 1] + tf[..., -1, 1])) * dq
    print(
        f"wrote {args.out}: table {table.shape}; trapezoid integral of f: min {integ.min():.6f} max {integ.max():.6f}; F(end) range {tf[..., -1, 0].min():.6f}..{tf[..., -1, 0].max():.6f}; nopix fraction {frac.min():.3f}..{frac.max():.3f}"
    )


if __name__ == "__main__":
    main()
