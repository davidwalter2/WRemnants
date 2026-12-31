"""Export the native masked and angular-coefficient Rabbit results in a common bin order."""

import argparse
from pathlib import Path

import h5py
import numpy as np
from rabbit import io_tools


STATES = ("Y1S", "Y2S", "Y3S")


def read_result(path, coefficients):
    """Return channels and joint covariance in resonance, pT, optional |Y|, component order."""
    with h5py.File(path, "r") as src:
        result, metadata = io_tools.get_fitresult(src, meta=True)
        info = metadata["meta_info_input"]["meta_info"]
        binning = dict(info.get("detector_angular_binning", {}))
        for key in ("dy_gen_mass_edges_GeV", "dy_phase_space"):
            if key in info:
                binning[key] = info[key]
        states = tuple(info.get("unfolded_states", STATES))
        m = result["mappings"]["CompositeMapping"]
        cov = m["hist_postfit_inclusive_cov"].get().values()
        size = 0
        channels = {}
        for name, channel in m["channels"].items():
            pre = channel["hist_prefit_inclusive"].get()
            post = channel["hist_postfit_inclusive"].get()
            np.testing.assert_array_equal(pre.axes.name, post.axes.name)
            idx = np.arange(size, size + post.values().size).reshape(post.values().shape)
            size += post.values().size
            channels[name] = (pre, post, idx)
        if cov.shape != (size, size):
            raise ValueError(f"Covariance shape {cov.shape} does not match {size} bins")

        prefit, postfit, order, errors2 = [], [], [], []
        reference = next(iter(channels.values()))[1]
        kinematic = ("ptVGen", "absYVGen") if "absYVGen" in reference.axes.name else ("ptVGen",)
        edges = {key: reference.axes[key].edges for key in kinematic}
        shape = tuple(len(edges[key]) - 1 for key in kinematic)
        for state in states:
            masked = f"{state}_masked"
            if coefficients:
                parts = [
                    (f"Select helicitySig:0 {masked}", ()),
                    (f"AngularCoefficients {masked} {masked}", ("ai",)),
                ]
            else:
                parts = [(f"Select {masked}", ("helicitySig",))]
            pre_values, post_values, indices, variances = [], [], [], []
            for name, component in parts:
                pre, post, idx = channels.pop(name)
                if tuple(post.axes.name) != kinematic + component:
                    raise ValueError(f"{name} has unexpected axes {post.axes.name}")
                for h in (pre, post):
                    for key in kinematic:
                        np.testing.assert_array_equal(h.axes[key].edges, edges[key])
                    if component:
                        first = 0 if coefficients else -1
                        np.testing.assert_array_equal(h.axes[-1].edges, np.arange(first, 4))
                pre_values.append(pre.values().reshape(*shape, -1))
                post_values.append(post.values().reshape(*shape, -1))
                variances.append(post.variances().reshape(*shape, -1))
                indices.append(idx.reshape(*shape, -1))
            prefit.append(np.concatenate(pre_values, axis=-1))
            postfit.append(np.concatenate(post_values, axis=-1))
            errors2.append(np.concatenate(variances, axis=-1))
            order.append(np.concatenate(indices, axis=-1))
        if channels:
            raise ValueError(f"Unexpected additional mapped channels {list(channels)}")
        order = np.ravel(order)
        cov = cov[np.ix_(order, order)]
        np.testing.assert_allclose(np.diag(cov), np.ravel(errors2), rtol=1e-9)
        np.testing.assert_allclose(cov, cov.T, atol=1e-12)
        np.linalg.cholesky(cov)
        return edges, np.stack(prefit), np.stack(postfit), cov, binning, states


def ratios(helicity):
    observables = helicity.copy()
    if np.any(helicity[..., 0] == 0):
        raise ValueError("Angular coefficients require nonzero sigmaUL")
    observables[..., 1:] /= helicity[..., :1]
    return observables


def coefficient_covariance(helicity, covariance):
    """Propagate joint masked-channel errors to sigmaUL and H_i/H_UL."""
    if np.any(helicity[..., 0] == 0):
        raise ValueError("Angular coefficients require nonzero sigmaUL")
    jac = np.eye(helicity.size)
    for i, (rate, *moments) in enumerate(helicity.reshape(-1, 4)):
        for j, h in enumerate(moments, start=1):
            row = 4 * i + j
            jac[row, row] = 1.0 / rate
            jac[row, 4 * i] = -h / rate**2
    return jac @ covariance @ jac.T


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("observed", type=Path, help="Original masked helicity result")
    parser.add_argument(
        "mapped", type=Path, help="Composite UL and angular-coefficient result"
    )
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    edges, h_pre, h_post, h_cov, binning, states = read_result(args.observed, False)
    a_edges, a_pre, a_post, a_cov, a_binning, a_states = read_result(args.mapped, True)
    if binning != a_binning or states != a_states:
        raise ValueError("Observed and mapped results refer to different detector angular binning")
    if edges.keys() != a_edges.keys():
        raise ValueError(f"Incompatible kinematic axes {list(edges)} and {list(a_edges)}")
    for key in edges:
        np.testing.assert_array_equal(edges[key], a_edges[key])
    np.testing.assert_allclose(a_pre, ratios(h_pre), rtol=1e-10, atol=1e-12)
    np.testing.assert_allclose(a_post, ratios(h_post), rtol=1e-10, atol=1e-12)

    propagated = coefficient_covariance(h_post, h_cov)
    np.testing.assert_allclose(a_cov, propagated, rtol=1e-9, atol=1e-12)
    residual = np.max(abs(a_cov - propagated))
    print(f"Maximum covariance residual |Rabbit - J C J^T| = {residual:.6g}")

    temporary = args.output.with_suffix(".part.hdf5")
    with h5py.File(temporary, "w") as out:
        out.attrs.update(binning)
        out["gen_pt_edges"] = edges["ptVGen"]
        if "absYVGen" in edges:
            out["gen_absy_edges"] = edges["absYVGen"]
        out["resonances"] = np.array(states, dtype="S")
        out.attrs["order"] = (
            "resonance, pT, " + ("|Y|, " if "absYVGen" in edges else "")
            + "component (C order, component varies fastest)"
        )
        out.attrs["rapidity"] = (
            f"|Y| < {edges['absYVGen'][-1]:g}" if "absYVGen" in edges else "|Y| < 1.4"
        )
        out.attrs["propagation"] = (
            "Rabbit postfit covariance; first derivatives at the observed fit for H_i/H_UL"
        )
        out.attrs["input_helicity"] = str(args.observed)
        out.attrs["input_coefficients"] = str(args.mapped)
        for group, names, units, pre, post, cov in [
            (
                "helicity", ["sigmaUL", "sigma0", "sigma1", "sigma2"],
                ["pb"] * 4, h_pre, h_post, h_cov,
            ),
            (
                "coefficients", ["sigmaUL", "A0", "A1", "A2"],
                ["pb", "1", "1", "1"], a_pre, a_post, a_cov,
            ),
        ]:
            g = out.create_group(group)
            g["components"] = np.array(names, dtype="S")
            g["units"] = np.array(units, dtype="S")
            g["prefit"] = pre
            g["postfit"] = post
            g["covariance"] = cov
            std = np.sqrt(np.diag(cov))
            g["correlation"] = cov / np.outer(std, std)
    temporary.replace(args.output)


if __name__ == "__main__":
    main()
