"""Audit support of finite flow weights, reporting all raw weights without clipping."""

import argparse
import json
from pathlib import Path

import numpy as np

from muon_flow_cache_closure import accepted, dimuon_mass, pair_indices
from muon_flow_score_ensemble import write_json


def kinematics(d, pt):
    ratio = ((d["charge"] / d["gen_charge"]) * d["gen_pt"].astype(float) *
             np.cosh(d["gen_eta"].astype(float)) / (d[pt] * np.cosh(d["eta"].astype(float))))
    theta = np.arctan(np.sinh(d["eta"])) - np.arctan(np.sinh(d["gen_eta"]))
    phi = d["phi"] - d["gen_phi"]
    return np.column_stack([ratio, theta, np.arctan2(np.sin(phi), np.cos(phi))])


def stats(weights):
    mx, mn = weights.max(axis=1), weights.min(axis=1)
    return {"muons_or_events": len(weights), "max": float(mx.max()), "min": float(mn.min()),
            "above": {str(x): int((mx > x).sum()) for x in (2, 10, 100, 1000, 1e10)},
            "below": {str(x): int((mn < x).sum()) for x in (0.5, 0.1, 0.01, 1e-3)}}


def merge(a, b):
    a["muons_or_events"] += b["muons_or_events"]
    a["max"] = max(a["max"], b["max"])
    a["min"] = min(a["min"], b["min"])
    for kind in ("above", "below"):
        for threshold, n in b[kind].items():
            a[kind][threshold] += n


def census(study, first, last):
    import uproot

    totals, top, min_rows = {}, [], []
    for i in range(first, last + 1):
        p = next((study / "inputs").glob(f"NanoV9MCPostVFP_{i}_*.npz"))
        track_keys = ("entry","muon_index","run","lumi","event","pt","raw_pt","gen_pt","eta","gen_eta",
                      "phi","gen_phi","charge","gen_charge","n_pixel_hits","closure_loose","object_mask",
                      "n_object_pt15","s2_nom","muon_source")
        with np.load(p) as f:
            d = {k: f[k] for k in track_keys}
            delta = f["delta_s2"]
        cache = study / "extended/cache" / (p.stem + ".root")
        with uproot.open(cache) as f:
            rows = f["MuonWeights"].arrays(["entry","muon_index","weight"], library="np")
            np.testing.assert_array_equal(rows["entry"], d["entry"])
            np.testing.assert_array_equal(rows["muon_index"], d["muon_index"])
            w = rows["weight"]
        onnx = study / "onnx_validation.npz" if i == 4 else study / "extended/onnx" / p.name
        with np.load(onnx) as f:
            for k in ("entry","muon_index"):
                np.testing.assert_array_equal(f[k], d[k])
            ow = f["weights"]
        loose = d["closure_loose"].astype(bool)
        pairs = pair_indices(d)
        pt, eta, phi = (d[k][pairs].astype(float) for k in ("pt","eta","phi"))
        pairs = pairs[accepted(pt, dimuon_mass(pt, eta, phi))]
        selected = np.zeros(len(w), bool)
        selected[pairs] = True
        for name, mat in (("flow", w), ("onnx", ow)):
            for sel, sub in (("all",mat), ("loose",mat[loose]), ("selected_legs",mat[selected]),
                             ("selected_pairs",mat[pairs[:,0]].astype(float)*mat[pairs[:,1]])):
                tag = name + "_" + sel
                accum = stats(sub)
                if tag in totals:
                    merge(totals[tag], accum)
                else:
                    totals[tag] = accum
        raw_kin = kinematics(d, "raw_pt")
        obs_kin = kinematics(d, "pt")
        for largest, records in ((True,top),(False,min_rows)):
            extr = w.max(axis=1) if largest else w.min(axis=1)
            indices = np.argsort(-extr if largest else extr, kind="stable")[:12]
            for j in indices:
                k = int(w[j].argmax() if largest else w[j].argmin())
                record = {key: d[key][j].item() for key in track_keys}
                record.update(file=i, row=int(j), mode=k, weight=float(w[j,k]),
                              onnx=float(ow[j,k]), selected=bool(selected[j]), raw_qopr=float(raw_kin[j,0]),
                              qopr=float(obs_kin[j,0]), dlambda=float(obs_kin[j,1]), dphi=float(obs_kin[j,2]),
                              delta_s2=float(delta[j,k]))
                records.append(record)
    return {"counts":totals, "largest":sorted(top,key=lambda r:-r["weight"])[:12],
            "smallest":sorted(min_rows,key=lambda r:r["weight"])[:6]}


def support(study, records):
    train, conditions = [], []
    for p in sorted((study/"inputs").glob("*.npz")):
        if int(p.stem.split("_")[1]) not in (1,2,3):
            continue
        with np.load(p) as f:
            d = {k:f[k] for k in ("eta","phi","raw_pt","charge","gen_pt","gen_eta","gen_phi","gen_charge")}
        use = (d["gen_pt"] > 2) & (d["gen_pt"] < 200) & (abs(d["gen_eta"]) < 2.5)
        train.append(kinematics(d, "raw_pt")[use] - [1,0,0])
        conditions.append(np.column_stack([d[k][use] for k in ("gen_pt","gen_eta","gen_charge")]))
    raw, cond = np.concatenate(train), np.concatenate(conditions)
    for rec in records:
        target = np.abs([rec["raw_qopr"] - 1, rec["dlambda"], rec["dphi"]])
        cond_match = ((abs(cond[:,1] - rec["gen_eta"]) < 0.4) & (cond[:,2] == rec["gen_charge"])
                      & (abs(np.log(cond[:,0]/rec["gen_pt"])) < np.log(2.0)))
        larger = np.abs(raw) >= target
        rec["training_support"] = {
            "all":len(raw), "local":int(cond_match.sum()),
            "all_at_least_as_extreme_each":larger.sum(axis=0).tolist(),
            "all_at_least_as_extreme_joint":int(larger.all(axis=1).sum()),
            "local_at_least_as_extreme_joint":int(larger[cond_match].all(axis=1).sum()),
            "in_generator_bounds":bool(2 < rec["gen_pt"] < 200 and abs(rec["gen_eta"]) < 2.5),
        }


def refine(study, records, device):
    from muon_flow_cache import weights

    model = study / "train/model/flow.pt"
    unique = {}
    for r in records:
        unique.setdefault(r["file"], []).append(r)
    for i, group in unique.items():
        p = next((study/"inputs").glob(f"NanoV9MCPostVFP_{i}_*.npz"))
        idx = np.array([r["row"] for r in group])
        with np.load(p) as d:
            for order in (24,48,96,192):
                # One row per call to the flow at high order prevents integration
                # regions for other extreme muons from altering the partition.
                w = weights(d,model,device,order,1,1.0,rows=idx,full_boundaries=True)
                for r, row in zip(group,w):
                    r.setdefault("full_order_checks",{})[str(order)] = float(row[r["mode"]])


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--study",type=Path,required=True)
    p.add_argument("--device",default="cpu")
    p.add_argument("--refine",action="store_true",help="run full-boundary integration to orders 48, 96, 192")
    p.add_argument("--refine-only",action="store_true",help="reuse existing census and run quadrature checks")
    args = p.parse_args()
    path = args.study / "extended/weight_tail_audit.json"
    if args.refine_only:
        result = json.loads(path.read_text())
    else:
        result = census(args.study,4,35)
        support(args.study,result["largest"]+result["smallest"])
        write_json(path,result)
    if args.refine or args.refine_only:
        refine(args.study,result["largest"][:4]+result["smallest"][:2],args.device)
        write_json(path,result)
    print(path, result["counts"]["flow_all"], result["largest"][0], flush=True)


if __name__ == "__main__":
    main()
