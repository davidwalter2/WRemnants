"""Pre-smearing resolution support, common-draw object variations and a conditional weight cache.

Commands inside v72 after 'source setup.sh':
  python scripts/studies/muon_flow_hybrid_resolution.py bounds --study <Z-pilot> --out <followup/tails>
  python scripts/studies/muon_flow_hybrid_resolution.py cache --study <Z-pilot> --out <followup/tails> --first 4 --last 35 --device cuda

Only legs in support have a stored flow ratio; unsupported legs require varied
kinematics and analysis reselection. The row indices refer to the matched NPZ.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
from tempfile import NamedTemporaryFile

import numpy as np

from muon_flow_score_ensemble import write_json


def raw_qopr(d):
    reco_p = d["raw_pt"].astype(float) * np.cosh(d["eta"].astype(float))
    gen_p = d["gen_pt"].astype(float) * np.cosh(d["gen_eta"].astype(float))
    return (d["charge"] / d["gen_charge"]) * gen_p / reco_p


def gen_angular_mask(d):
    dphi = d["phi"].astype(float) - d["gen_phi"].astype(float)
    wrapped = np.arctan2(np.sin(dphi), np.cos(dphi))
    dr2 = (d["eta"].astype(float) - d["gen_eta"].astype(float))**2 + wrapped**2
    return ((d["gen_pt"] > 2) & (d["gen_pt"] < 200) &
            (np.abs(d["gen_eta"]) < 2.5) & (dr2 < 0.1**2))


def support_mask(d, bounds):
    ratio = raw_qopr(d)
    return gen_angular_mask(d) & (ratio >= bounds[0]) & (ratio <= bounds[1])


def varied_pt(raw_pt, nominal_pt, s2_nom, delta_s2):
    """Common-draw object variation, with broadcast-compatible track/mode shapes."""
    sigma = np.sqrt(np.maximum(s2_nom, 0))
    draw = np.divide(raw_pt / nominal_pt - 1, sigma, out=np.zeros_like(sigma, dtype=float), where=sigma > 0)
    new_pt = raw_pt / (1 + draw * np.sqrt(np.maximum(s2_nom + delta_s2, 0)))
    return np.where((sigma == 0) | (delta_s2 == 0), nominal_pt, new_pt)


def shard(study, number):
    path, = (study / "inputs").glob(f"NanoV9MCPostVFP_{number}_*.npz")
    return path


def read_bounds(study, out):
    kinematics, uuids = [], []
    for i in (1, 2, 3):
        with np.load(shard(study, i)) as data:
            d = {name: data[name] for name in ("raw_pt", "eta", "phi", "charge", "gen_pt",
                                                "gen_eta", "gen_phi", "gen_charge", "gen_weight")}
            valid = gen_angular_mask(d) & (d["gen_weight"] != 0)
            kinematics.append(raw_qopr(d)[valid])
            uuids.append(str(data["source_uuid"]))
    x = np.concatenate(kinematics)
    limits = np.quantile(x, [.001, .999])
    result = dict(raw_bounds=limits.tolist(), training_muons=len(x), training_source_uuids=uuids,
                  quantiles=[.001,.999], generator_pt_range=[2,200], abs_generator_eta_max=2.5,
                  ideal_delta_R_max=.1)
    write_json(out / "support.json", result)
    print(json.dumps(result), flush=True)


def make_cache(study, out, index, bounds, device, checkpoint=None):
    from muon_flow_cache import weights

    path = shard(study, index)
    target = out / "conditional_cache" / path.name
    target.parent.mkdir(exist_ok=True, parents=True)
    if checkpoint is None:
        checkpoint = study / "train/model/flow.pt"
    model_sha = hashlib.sha256(checkpoint.read_bytes()).hexdigest()
    with np.load(path) as source:
        metadata = json.loads(str(source["metadata"]))
        with NamedTemporaryFile(dir=target.parent, suffix=".npz", delete=False) as tmp:
            tempfile = Path(tmp.name)
        try:
            d = {key: source[key] for key in ("raw_pt","pt","eta","phi","charge","gen_pt","gen_phi",
                                              "gen_eta","gen_charge","muon_source","eta_edges",
                                              "data_params","mc_params","varied_data_params")}
            selected = np.flatnonzero(support_mask(d, bounds))
            ratios = weights(d, checkpoint, device, 24, 128, 1., rows=selected, kernel_device=device,
                             raw_bounds=bounds)
            with tempfile.open("wb") as f:
                np.savez_compressed(f, source_uuid=metadata["source_uuid"],
                                    entries=source["entry"][selected], muon_index=source["muon_index"][selected],
                                    rows=selected, weight=ratios, raw_bounds=bounds, checkpoint_sha256=model_sha)
            os.replace(tempfile, target)
            print(f"{index}: {len(ratios)} qualified / {len(d['pt'])} tracks", flush=True)
        finally:
            tempfile.unlink(missing_ok=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("action", choices=["bounds", "cache"])
    p.add_argument("--study", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--first", type=int, default=4)
    p.add_argument("--last", type=int, default=35)
    p.add_argument("--stride", type=int, default=1)
    p.add_argument("--device", default="cuda")
    args = p.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    if args.action == "bounds":
        read_bounds(args.study, args.out)
    else:
        bounds = json.loads((args.out / "support.json").read_text())["raw_bounds"]
        for i in range(args.first, args.last + 1, args.stride):
            make_cache(args.study, args.out, i, bounds, args.device)


if __name__ == "__main__":
    main()
