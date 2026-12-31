"""Evaluate the conditional flow probability ratio of the observed 1 GeV W pT bin.

Integrate the pre-smearing flow over its saved raw curvature interval and the
object kernel over the chosen bin. Other supported matched veto tracks retain
point ratios. Unsupported tracks use common-draw object variations and each
variation repeats single-muon selection. Run in WRemnants v72 after setup.sh.
"""
import argparse
import json
from pathlib import Path
from tempfile import NamedTemporaryFile

import numpy as np
import torch

from muon_flow_cache import load_density, prepare_inputs
from muon_flow_hybrid_resolution import varied_pt
from muon_flow_resolution import _legendre, _zero_curvatures
from muon_flow_w_folds import ETA, PT, SHAPE, load_rows


def unscaled_variance(x, momentum, params):
    """Absolute curvature variance x² V(pT), with fixed pT=momentum/abs(x)."""
    a, c, b, d = params
    return x**2 * (a + b / (1 + d * (x / momentum)**2)) + c * momentum**2


def transition_width(y, momentum, data, mc, varied):
    allp = np.column_stack([data, varied])
    s = unscaled_variance(y[:, None], momentum[:, None], allp)
    s -= unscaled_variance(y, momentum, mc)[:, None]
    widths = np.sqrt(np.maximum(s, 0))
    largest = widths.max(axis=1)
    smallest = np.min(np.where(widths > 0, widths, np.inf), axis=1)
    return np.where(np.isfinite(smallest), smallest, largest), largest


def grid(lo, hi, momentum, data, mc, varied, bounds, roots, order):
    # Split at each edge (the identity kernel is discontinuous there) and
    # resolve CDF transitions down to the narrowest positive kernel width.
    anchors = [lo[:, None], hi[:, None]]
    near = []
    for edge in (lo, hi):
        small, large = transition_width(edge, momentum, data, mc, varied)
        steps = np.column_stack([small, 4*small, .5*large, 2*large, 6*large, 14*large])
        anchors.extend([edge[:, None] - steps, edge[:, None] + steps])
        near.append(large)
    # Resolve the core of the raw density even for bins much wider than its
    # response. Include every variance sign crossing near a bin transition.
    fixed = np.r_[bounds[0], [.8, .9, .96, .985, 1., 1.015, 1.04, 1.1, 1.2], bounds[1]]
    anchors.append(np.broadcast_to(fixed, (len(lo), len(fixed))))
    roots = momentum[:, None] * np.asarray(roots)[None, :]
    if roots.shape[1]:
        close = ((abs(roots - lo[:, None]) <= 20 * near[0][:, None]) |
                 (abs(roots - hi[:, None]) <= 20 * near[1][:, None]))
        close &= (roots > bounds[0]) & (roots < bounds[1])
        count = close.sum(axis=1).max()
        anchors.append(np.sort(np.where(close, roots, bounds[1]), axis=1)[:, :count])
    edges = np.sort(np.clip(np.concatenate(anchors, axis=1), *bounds), axis=1)
    left, right = edges[:, :-1], edges[:, 1:]
    keep = np.any(right > left, axis=0)
    left, right = left[:, keep, None], right[:, keep, None]
    u, w = _legendre(order)
    # The cosine map resolves possible sharp derivatives at zero variance.
    t = (1 + np.sin(np.pi/2 * u))/2
    x = left + (right-left) * t
    dx = (right-left) * (np.pi/4 * np.cos(np.pi/2 * u) * w)
    return x.reshape(len(lo), -1), dx.reshape(len(lo), -1)


def log_bin_probability(x, lower, upper, variance):
    """Normal interval log probability, switching to the survival tail on the right."""
    smooth = variance > 0
    width = torch.sqrt(torch.where(smooth, variance, 1.))
    low, high = (lower-x)/width, (upper-x)/width
    # Form a difference of lower-tail probabilities for either tail.
    flip = low > 0
    a = torch.special.log_ndtr(torch.where(flip, -low, high))
    b = torch.special.log_ndtr(torch.where(flip, -high, low))
    continuous = a + torch.log(-torch.expm1(torch.minimum(b-a, torch.zeros_like(a))))
    identity = torch.where((x > lower) & (x <= upper), 0., -torch.inf)
    return torch.where(smooth, continuous, identity)


def integrals(x, dx, logpdf, lo, hi, momentum, data, mc, varied, device):
    # Inputs have dimensions [track, node], the mode dimension is inserted
    # only for kernel evaluation. One density evaluation serves all 72 modes.
    def tensor(v):
        return torch.as_tensor(v, dtype=torch.float64, device=device)
    xx, p = tensor(x), tensor(momentum)[:, None]
    raw_data = unscaled_variance(xx, p, tensor(data))
    nominal = raw_data - unscaled_variance(xx, p, tensor(mc))
    measure = tensor(logpdf) + torch.log(tensor(dx))
    lower, upper = tensor(lo)[:, None], tensor(hi)[:, None]
    nominal_log = torch.logsumexp(measure + log_bin_probability(xx, lower, upper, nominal), dim=1)
    if not torch.isfinite(nominal_log).all():
        raise ValueError("zero nominal supported density integrated in observed bin")
    xs, ps = xx[:, None, :], p[:, None, :]
    pars = tensor(varied)
    out = np.empty((len(lo), varied.shape[1]))
    block = max(1, 700_000 // x.size)
    for i in range(0, varied.shape[1], block):
        j = min(varied.shape[1], i + block)
        var = unscaled_variance(xs, ps, pars[:, None, i:j, None]) - (raw_data-nominal)[:, None, :]
        var = torch.where(nominal[:, None, :] > 0, var, 0.)
        k = log_bin_probability(xs, lower[:, None, :], upper[:, None, :], var)
        total = torch.logsumexp(measure[:, None, :] + k, dim=-1)
        out[:, i:j] = torch.exp(total-nominal_log[:, None]).cpu().numpy()
    out[:, np.all(varied == data[:, None], axis=0)] = 1.
    return out


def bin_ratios(d, selected, bounds, checkpoint, device, order, batch=64):
    wrapper, cond_names = load_density(checkpoint, device)
    # prepare_inputs computes the angular and generator features exactly as
    # for point weights. The measured curvature enters solely through its bin.
    _, momentum, angle, context = prepare_inputs(d, cond_names)
    eta_bin = np.searchsorted(d["eta_edges"], d["eta"], side="right")-1
    ibin = np.searchsorted(PT, d["pt"], side="right")-1
    result = np.empty((len(selected),72),dtype=np.float64)
    with torch.inference_mode():
        for ie in np.unique(eta_bin[selected]):
            loc = np.flatnonzero(eta_bin[selected] == ie)
            data = d["data_params"][ie]
            mc = d["mc_params"][ie]
            varied = d["varied_data_params"][ie]
            roots = set(_zero_curvatures(tuple(data), tuple(mc), tuple(data), 1.))
            for pars in varied.T:
                roots.update(_zero_curvatures(tuple(data),tuple(mc),tuple(pars),1.))
            for start in range(0,len(loc),batch):
                indices = loc[start:start+batch]
                rows = selected[indices]
                p = momentum[rows]
                low = p / PT[ibin[rows]+1]
                high = p / PT[ibin[rows]]
                raw, dx = grid(low,high,p,data,mc,varied,bounds,sorted(roots),order)
                xx = torch.as_tensor(raw, device=device, dtype=torch.float64)
                angular = torch.as_tensor(angle[rows], device=device, dtype=torch.float64)
                cond = torch.as_tensor(context[rows], device=device, dtype=torch.float64)
                n, m = raw.shape
                y = torch.cat([(xx-1).unsqueeze(-1),angular[:,None,:].expand(-1,m,-1)],dim=-1)
                logpdf = wrapper.log_density(y.reshape(-1,3),cond[:,None,:].expand(-1,m,-1).reshape(n*m,-1))
                result[indices] = integrals(raw,dx,logpdf.reshape(n,m),low,high,p,data,mc,varied,device)
    if not np.all(np.isfinite(result) & (result >= 0)):
        raise ValueError("Invalid bin response ratio")
    return result


def fill(d, core, point, selected, ratios):
    pt = d["pt"].astype(float)
    raw = d["raw_pt"].astype(float)
    good = d["w_good"].astype(bool) & (d["w_other_veto"]==0)
    starts = np.r_[0,1+np.flatnonzero(d["entry"][1:]!=d["entry"][:-1])]
    group = np.repeat(np.arange(len(starts)),np.diff(np.r_[starts,len(core)]))
    blocks = (d["fold"].astype(int)*2+(d["charge"]>0))*48 + np.searchsorted(ETA,d["eta"],side="right")-1
    signs = np.sign(d["gen_weight"]).astype(float)

    def select(momentum):
        veto = np.add.reduceat((momentum>15.).astype(int),starts)[group]
        rows = np.flatnonzero(good & (veto==1) & (momentum>=PT[0]) & (momentum<PT[-1]))
        bins = blocks[rows]*30 + np.searchsorted(PT,momentum[rows],side="right")-1
        return rows,bins

    def hist(bins, weights):
        return np.bincount(bins,weights=weights,minlength=np.prod(SHAPE)).reshape(SHAPE)

    nom_rows,b=select(pt)
    nominal=hist(b,signs[nom_rows])
    result=np.empty((*SHAPE,72))
    control=np.empty_like(result)
    for k in range(72):
        varied=varied_pt(raw,pt,d["s2_nom"],d["delta_s2"][:,k])
        rows,bins=select(np.where(core,pt,varied))
        w=point[:,k].astype(float)
        event=np.multiply.reduceat(w,starts)
        control[...,k]=hist(bins,signs[rows]*event[group[rows]])-nominal
        # Each selected event has one leg above 15 GeV. Therefore there can
        # be at most one supported 26–56 GeV candidate whose factor is replaced.
        w[selected]=ratios[:,k]
        event=np.multiply.reduceat(w,starts)
        result[...,k]=hist(bins,signs[rows]*event[group[rows]])-nominal
    return result,control,nominal


def run(study,charge,number,device,order):
    dest=study/"w"/charge
    path,=(dest/"inputs").glob(f"NanoV9MCPostVFP_{number}_*.npz")
    d,meta,_,_,point,core=load_rows(path,dest)
    with np.load(path) as f:
        for k in ("eta_edges","data_params","mc_params","varied_data_params","muon_source"):
            d[k]=f[k]
    bounds=json.loads((study/"tails/support.json").read_text())["raw_bounds"]
    ck=study.parent/"261204_flowPilot/train/model/flow.pt"
    selected=np.flatnonzero(core & d["w_good"].astype(bool) & (d["w_other_veto"]==0) &
                            (d["pt"]>=PT[0]) & (d["pt"]<PT[-1]))
    ratios=bin_ratios(d,selected,bounds,ck,device,order)
    delta,control,nom=fill(d,core,point,selected,ratios)
    with np.load(dest/"folds"/path.name) as f:
        assert str(f["source_uuid"])==meta["source_uuid"]
        np.testing.assert_allclose(f["hybrid"],control,rtol=0,atol=1e-10)
        np.testing.assert_array_equal(nom,f["nominal"])
    rng=np.random.default_rng(7531)
    # Uniform, extreme ratio, near zero width, high-pT, and bin-edge tracks.
    report_rows=np.unique(np.r_[rng.choice(len(selected),min(256,len(selected)),replace=False),
                    np.argsort(abs(ratios-1).max(axis=1))[-64:],
                    np.argsort(abs(d["s2_nom"][selected]))[:64],
                    np.argsort(d["gen_pt"][selected])[-64:],
                    np.argsort(abs(d["pt"][selected]-np.rint(d["pt"][selected])))[:64]])
    refined=bin_ratios(d,selected[report_rows],bounds,ck,device,2*order)
    difference=refined-ratios[report_rows]
    qa=dict(order=order,reference_order=order*2,candidates=len(selected),
            validation_tracks=len(report_rows),max_abs_weight_error=float(abs(difference).max()),
            rms_weight_error=float(np.sqrt(np.mean(difference**2))),
            min_ratio=float(ratios.min()),max_ratio=float(ratios.max()))
    output=dest/"binavg"/path.name
    output.parent.mkdir(parents=True,exist_ok=True)
    with NamedTemporaryFile(dir=output.parent,suffix=".npz",delete=False) as f:
        tmp=Path(f.name)
        np.savez_compressed(f,delta=delta,source_uuid=meta["source_uuid"],qa=json.dumps(qa))
    tmp.replace(output)
    print(charge,number,qa,flush=True)


def analytic_check(device):
    """Uniform raw density on a finite interval with constant Gaussian width."""
    from scipy.special import ndtr

    a, b = .93, 1.03
    lower = np.array([.906, .929, .98, 1.015, 1.031])
    upper = lower + .02
    p = np.full_like(lower, 40.)
    nominal_width = .012
    widths = np.array([0., .007, nominal_width, .02])
    mc = np.array([.0001, 0., 0., 1.])
    data = mc.copy()
    data[1] = (nominal_width/40)**2
    varied = np.repeat(data[:, None], len(widths), axis=1)
    varied[1] = (widths/40)**2

    def mass(width):
        if width == 0:
            return np.maximum(0., np.minimum(upper, b)-np.maximum(lower, a))
        def primitive(v):
            return v*ndtr(v/width) + width*np.exp(-.5*(v/width)**2)/np.sqrt(2*np.pi)
        return (primitive(upper-a)-primitive(upper-b)) - (primitive(lower-a)-primitive(lower-b))

    x, dx = grid(lower, upper, p, data, mc, varied, (a,b), [], 16)
    actual = integrals(x, dx, np.zeros_like(x), lower, upper, p, data, mc, varied, device)
    expected = np.stack([mass(w) / mass(nominal_width) for w in widths], axis=1)
    np.testing.assert_allclose(actual, expected, rtol=2e-10, atol=2e-12)
    print("Uniform raw support, identity and finite variances: maximum absolute error",
          float(abs(actual-expected).max()))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--study",type=Path)
    p.add_argument("--charge",choices=["plus","minus"])
    p.add_argument("--analytic-check",action="store_true")
    p.add_argument("--files",type=int,nargs="+",default=[1,2,3,4])
    p.add_argument("--order",type=int,default=16)
    p.add_argument("--device",default="cuda")
    args=p.parse_args()
    if args.analytic_check:
        analytic_check(args.device)
        return
    if args.study is None or args.charge is None:
        p.error("Supply --study with --charge, or use --analytic-check")
    for i in args.files:
        run(args.study,args.charge,i,args.device,args.order)


if __name__=="__main__":
    main()
