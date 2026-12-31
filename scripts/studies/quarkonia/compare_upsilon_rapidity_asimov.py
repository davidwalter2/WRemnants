"""Compare one- and two-rapidity nominal masked-channel Asimov fits on the same pT grid."""

import argparse
import json
from pathlib import Path

import h5py
import numpy as np

from compare_upsilon_phi_asimov import load_fit
from compare_upsilon_pt_asimov import OBS, correlation, write_csv
from export_upsilon_covariance import STATES, coefficient_covariance, ratios
from wremnants.upsilon_samples import LUMINOSITY_FB


def max_pair(corr, mask, pt, rapidity, names):
    indices = np.argwhere(np.triu(mask, k=1))
    if not len(indices):
        return None
    first, second = indices[np.argmax(np.abs(corr[tuple(indices.T)]))]
    shape = (len(STATES), len(pt)-1, len(rapidity)-1, len(names))
    def label(i):
        s, p, y, h = np.unravel_index(i, shape)
        return dict(state=STATES[s], pt_low=float(pt[p]), pt_high=float(pt[p+1]) if np.isfinite(pt[p+1]) else None,
                    y_low=float(rapidity[y]), y_high=float(rapidity[y+1]), component=names[h])
    return dict(rho=float(corr[first, second]), first=label(first), second=label(second))


def summarize_correlations(corr, shape, pt, rapidity, names):
    s, p, y, h = np.indices(shape).reshape(4, -1)
    same_s, same_p, same_y, same_h = (a[:,None] == a for a in (s,p,y,h))
    answer = {}
    for threshold in (0,20):
        inside = (pt[p,None] >= threshold) & (pt[p] >= threshold)
        summary = {key: max_pair(corr, mask & inside, pt, rapidity, names) for key, mask in
                   (("worst_cross_y", ~same_y), ("worst_cross_pt", ~same_p))}
        central = {}
        for component, title in enumerate(names):
            matched = inside & ~same_y & same_p & same_s & same_h & (h == component)
            vals = corr[np.triu(matched, k=1)]
            if len(vals):
                central[title] = dict(min=float(vals.min()), max=float(vals.max()),
                                      median_abs=float(np.median(np.abs(vals))))
        summary["cross_y_same_pt_state_component"] = central
        answer[f"pt_ge_{threshold}"] = summary
    return answer


def describe(directory, label, output):
    pt, helicity, covariances, edm, crosscheck = load_fit(directory, ncos=6, nphi=6)
    with h5py.File(directory / "barrel_response.hdf5") as f:
        yedges = f["gen_absy_edges"][:] if "gen_absy_edges" in f else np.array([0., 1.4])
        dy = f["response_per_pb"][:].reshape(helicity.size, -1)
        variance = f["sumw2_pb2"][:].sum(axis=0) + f["nominal_pb"][:].sum(axis=0)/(1000*LUMINOSITY_FB)
    helicity = helicity.reshape(len(STATES), len(pt)-1, len(yedges)-1, 4)
    coeffs = ratios(helicity)
    group = output.create_group(label)
    group["gen_pt_edges"] = pt
    group["gen_absy_edges"] = yedges
    group["states"] = np.asarray(STATES, dtype="S")
    closure = json.loads((directory / "masked_asimov.json").read_text())["tests"]
    whitened = dy / np.sqrt(variance)
    norm = np.linalg.norm(whitened, axis=1)
    if np.any(norm == 0):
        raise ValueError(f"Zero signal direction in {directory}")
    whitened /= norm[:,None]
    sv = np.linalg.svd(whitened, compute_uv=False)
    rank = np.count_nonzero(sv > sv[0] * np.finfo(float).eps * max(whitened.shape))
    if rank != helicity.size:
        raise ValueError(f"Singular response for {directory}")
    checks = dict(ndetector=len(variance), nparameters=helicity.size, rank=int(rank),
                  normalized_condition=float(sv[0]/sv[-1]), edm=edm, fisher_discrepancy_sigma_units=crosscheck,
                  closure={k:{key: v[key] for key in ("ndof","edm","deviance","max_abs_injection_pull")}
                           for k,v in closure.items()})
    for basis, values, components in (("helicity",helicity,("UL","H0","H1","H2")), ("coefficients",coeffs,OBS)):
        cg = group.create_group(basis)
        cg["values"] = values
        cg["components"] = np.asarray(components,dtype="S")
        cg["covariance"] = covariances[basis]
        corr = correlation(covariances[basis])
        cg["correlation"] = corr
        checks[basis] = summarize_correlations(corr, helicity.shape, pt, yedges, components)
    sigma = np.sqrt(covariances["coefficients"].diagonal()).reshape(helicity.shape)
    idx = np.arange(helicity.size).reshape(helicity.shape)
    rows = []
    for s,p,y,h in np.ndindex(helicity.shape):
        i=idx[s,p,y,h]
        rows.append(dict(layout=label, state=STATES[s], pt_low=pt[p], pt_high=pt[p+1],
                         y_low=yedges[y], y_high=yedges[y+1], component=OBS[h], value=coeffs[s,p,y,h],
                         error=sigma[s,p,y,h], relative_error_UL=sigma[s,p,y,0]/coeffs[s,p,y,0] if h==0 else "",
                         rho_UL=corr[i,idx[s,p,y,0]], rho_other_y=corr[i,idx[s,p,1-y,h]] if len(yedges)==3 else ""))
    # Sum the helicity integrals coherently with every cross-rapidity covariance before taking ratios.
    weights = np.kron(np.eye(len(STATES)*(len(pt)-1)), np.kron(np.ones((1,len(yedges)-1)),np.eye(4)))
    summed = helicity.sum(axis=2)
    inclusive_cov = coefficient_covariance(summed,weights @ covariances["helicity"] @ weights.T)
    ig = group.create_group("inclusive_coefficients")
    ig["values"] = ratios(summed)
    ig["covariance"] = inclusive_cov
    ig["correlation"] = correlation(inclusive_cov)
    return rows, checks, pt, summed, np.sqrt(inclusive_cov.diagonal()).reshape(summed.shape)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("one",type=Path)
    p.add_argument("two",type=Path)
    p.add_argument("out",type=Path)
    args = p.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    checks, all_rows, results = {}, [], {}
    with h5py.File(args.out/"expected_covariances.hdf5","w") as out:
        out.attrs["order"]="State, generator pT, generator absY, component (fastest)"
        for label, path in (("one", args.one),("two", args.two)):
            rows, checks[label], grid, central, errors = describe(path,label,out)
            results[label] = (grid, central, errors)
            all_rows.extend(rows)
    pt, old_central, old_err = results["one"]
    pt2, new_central, new_err = results["two"]
    np.testing.assert_array_equal(pt,pt2)
    np.testing.assert_allclose(old_central,new_central,rtol=1e-10,atol=1e-10)
    common = [dict(state=STATES[s], pt_low=pt[b], pt_high=pt[b+1], component=OBS[h], old_error=old_err[s,b,h],
                   new_error=new_err[s,b,h], error_ratio=new_err[s,b,h]/old_err[s,b,h])
              for s,b,h in np.ndindex(new_err.shape)]
    write_csv(args.out/"expected_bins.csv",all_rows)
    write_csv(args.out/"inclusive_comparison.csv",common)
    (args.out/"expected_fit_checks.json").write_text(json.dumps(checks,indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
