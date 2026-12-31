"""Prepare raw Z training shards or cache finite resolution ratios from a pre-smearing flow.

The cache is per input Nano file. Its MuonWeights tree is keyed by the original
entry and Muon index, so it can be reused across different selections.
"""
import argparse
import hashlib
import inspect
import json
import os
from pathlib import Path
import tempfile
import time
import numpy as np

from scripts.corrections.muon_calibration import train_muon_response_flow as trainer


def curvature(pt, eta, charge):
    return charge / (pt.astype(np.float64) * np.cosh(eta.astype(np.float64)))


def write_training_shard(data, output):
    import pyarrow as pa
    import pyarrow.ipc as ipc
    # Use the correction state BEFORE the nominal random smearing.
    columns = dict(
        eta_reco=data["eta"], phi_reco=data["phi"], eta_gen=data["gen_eta"],
        phi_gen=data["gen_phi"], kappa_reco=curvature(data["raw_pt"], data["eta"], data["charge"]),
        kappa_gen=curvature(data["gen_pt"], data["gen_eta"], data["gen_charge"]),
        nominal_weight=np.sign(data["gen_weight"]).astype(np.float32),
        source_id=np.full(len(data["pt"]), 100, dtype=np.int32), muon_source=data["muon_source"],
    )
    table = pa.table(columns)
    with pa.OSFile(str(output), "wb") as sink, ipc.new_file(sink, table.schema) as writer:
        writer.write_table(table, max_chunksize=2048)


def load_density(checkpoint, device):
    import torch
    payload = torch.load(checkpoint, map_location="cpu", weights_only=True)
    config = payload["flow_config"]
    stats = payload["preproc"]
    if stats["target_names"] != ["r_kappa", "dlambda", "dphi"]:
        raise ValueError(f"Unsupported target ordering {stats['target_names']}")
    flow = trainer.build_flow(**{k: v for k, v in config.items() if k in inspect.signature(trainer.build_flow).parameters})
    wrapper = trainer.FlowWrapper(flow, **{k: torch.tensor(stats[k]) for k in (
        "target_mean", "target_std", "cond_mean", "cond_std")}, cond_on_smear=config.get("cond_on_smear", False))
    state = payload["wrapper_state_dict"]
    flow_state = {k[5:]: v for k, v in state.items() if k.startswith("flow.")}
    restored = trainer._zuko_base_remap(flow_state, flow)
    wrapper.load_state_dict({**{k: v for k, v in state.items() if not k.startswith("flow.")},
                             **{"flow." + k: v for k, v in restored.items()}})
    return wrapper.eval().double().to(device), stats["cond_names"]


def prepare_inputs(data, cond_names):
    kgen = curvature(data["gen_pt"], data["gen_eta"], data["gen_charge"])
    kreco = curvature(data["pt"], data["eta"], data["charge"])
    targets, context = trainer.compute_targets_and_conditioning(
        data["eta"], data["phi"], data["gen_eta"], data["gen_phi"], kreco, kgen,
        muon_source=data["muon_source"])
    factor = np.abs(1 / kgen) / np.cosh(data["eta"].astype(np.float64))
    return kreco / kgen, factor, targets[:, 1:], np.column_stack([context[k] for k in cond_names])


def weights(data, checkpoint, device, order, batch_size, variation_scale, rows=None,
            full_boundaries=False, kernel_device=None, raw_bounds=None):
    import torch
    from muon_flow_resolution import flow_resolution_weights
    wrapper, cond_names = load_density(checkpoint, device)
    qopr, factor, angles, context = prepare_inputs(data, cond_names)
    eta = data["eta"]
    if rows is not None:
        qopr, factor, angles, context, eta = (v[rows] for v in (qopr, factor, angles, context, eta))
    tables = [data[k] for k in ("eta_edges", "data_params", "mc_params", "varied_data_params")]
    output = np.empty((len(eta), tables[-1].shape[-1]), dtype=np.float32)
    # Group by calibration bin to reuse integration boundaries and skip inactive modes.
    permutation = np.argsort(np.searchsorted(tables[0], eta), kind="stable")
    for start in range(0, len(eta), batch_size):
        sl = permutation[start : start + batch_size]
        angle = torch.as_tensor(angles[sl], device=device, dtype=torch.float64)
        cond = torch.as_tensor(context[sl], device=device, dtype=torch.float64)

        def logpdf(x):
            x = torch.as_tensor(np.ascontiguousarray(x), device=device, dtype=torch.float64)
            n, nodes = x.shape
            targets = torch.cat([(x - 1).unsqueeze(-1), angle[:, None, :].expand(-1, nodes, -1)], dim=-1)
            ctx = cond[:, None, :].expand(-1, nodes, -1)
            with torch.no_grad():
                result = wrapper.log_density(targets.reshape(n * nodes, 3), ctx.reshape(n * nodes, -1))
            return result.reshape(n, nodes).cpu().numpy()

        output[sl] = flow_resolution_weights(qopr[sl], factor[sl], eta[sl], *tables, logpdf,
                                             order=order, variation_scale=variation_scale,
                                             full_boundaries=full_boundaries, kernel_device=kernel_device,
                                             raw_bounds=raw_bounds)
    invalid = (output <= 0) if raw_bounds is None else (output < 0)
    if not np.isfinite(output).all() or np.any(invalid):
        raise ValueError("Invalid density ratio after float32 serialization")
    return output


def write_cache(data, path, args):
    import uproot
    t0 = time.monotonic()
    out = weights(data, args.checkpoint, args.device, args.order, args.batch_size, args.variation_scale,
                  full_boundaries=args.full_boundaries, kernel_device=args.kernel_device)
    meta = json.loads(str(data["metadata"]))
    meta.update(checkpoint=str(args.checkpoint.resolve()),
                checkpoint_sha256=hashlib.sha256(args.checkpoint.read_bytes()).hexdigest(),
                quadrature_order=args.order, full_boundaries=args.full_boundaries, kernel_device=args.kernel_device,
                variation_scale=args.variation_scale,
                density_state="before_nominal_smearing", method="multiplicative_curvature_convolution",
                calculation_seconds=time.monotonic()-t0)
    keys = {"entry": "uint64", "muon_index": "uint32", "run": "uint32", "lumi": "uint32", "event": "uint64"}
    with uproot.recreate(path) as f:
        tree = f.mktree("MuonWeights", {**keys, "weight": f"{out.shape[1]} * float32"})
        tree.extend({**{k: data[k].astype(v, copy=False) for k, v in keys.items()}, "weight": out})
        f["Meta"] = json.dumps(meta)
    print(f"{len(out)} muons, {out.shape[1]} variations; calculation took {meta['calculation_seconds']:.2f} s")


def check_quadrature(data, path, args):
    # A uniform draw tests typical tracks; include the response tails and
    # closest-to-zero smearing variances explicitly as harder cases.
    kreco = curvature(data["pt"], data["eta"], data["charge"])
    kgen = curvature(data["gen_pt"], data["gen_eta"], data["gen_charge"])
    n = len(kreco)
    sample = np.random.default_rng(42).choice(n, min(n, 1024), replace=False)
    tails = np.argsort(abs(kreco / kgen - 1))[-128:]
    boundary = np.argsort(abs(data["s2_nom"]))[:128]
    rows = np.unique(np.concatenate([sample, tails, boundary]))
    cfg = (data, args.checkpoint, args.device)
    a = weights(*cfg, args.order, args.batch_size, args.variation_scale, rows=rows, full_boundaries=args.full_boundaries, kernel_device=args.kernel_device)
    b = weights(*cfg, args.order * 2, args.batch_size, args.variation_scale, rows=rows, full_boundaries=args.full_boundaries, kernel_device=args.kernel_device)
    delta = np.abs(a.astype(float) - b)
    row, mode = np.unravel_index(delta.argmax(), delta.shape)
    output = dict(muons=len(rows), order=args.order, reference_order=2 * args.order,
                  max_abs=float(delta.max()), rms=float(np.sqrt(np.mean(delta ** 2))),
                  worst_mode=int(mode), worst_entry=int(data["entry"][rows[row]]),
                  worst_muon_index=int(data["muon_index"][rows[row]]),
                  worst_weights=[float(a[row, mode]), float(b[row, mode])])
    path.write_text(json.dumps(output, indent=2) + "\n")
    print(output)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    subs = p.add_subparsers(dest="action", required=True)
    train = subs.add_parser("training-shard")
    cache = subs.add_parser("cache")
    quad = subs.add_parser("quadrature-check", help="compare the nominal quadrature to doubled order")
    for sub in (train, cache, quad):
        sub.add_argument("input", type=Path)
        sub.add_argument("output", type=Path)
    for command in (cache, quad):
        command.add_argument("--checkpoint", type=Path, required=True, help="flow.pt trained before nominal smearing")
        command.add_argument("--device", default="cpu")
        command.add_argument("--batch-size", type=int, default=128)
        command.add_argument("--kernel-device", help="Torch device for batched kernel integrals (default: NumPy reference)")
        command.add_argument("--order", type=int, default=12)
        command.add_argument("--full-boundaries", action="store_true", help="split at all calibration roots, including far tails")
        command.add_argument("--variation-scale", type=float, default=1)
    args = p.parse_args()
    if args.action != "training-shard" and args.batch_size <= 0:
        p.error("--batch-size must be positive")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=args.output.parent, prefix=args.output.name + ".", delete=False) as f:
        tmp = Path(f.name)
    try:
        with np.load(args.input, allow_pickle=False) as data:
            if args.action == "cache":
                write_cache(data, tmp, args)
            elif args.action == "quadrature-check":
                check_quadrature(data, tmp, args)
            else:
                write_training_shard(data, tmp)
        os.replace(tmp, args.output)
    finally:
        tmp.unlink(missing_ok=True)


if __name__ == "__main__":
    main()
