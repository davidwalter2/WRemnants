"""Integrate the W object re-smearing over reconstructed-pT bins at fixed raw track.

For pT' = pT_raw/(1+sigma*z) and z standard normal, each positive pT
bin has an analytic Gaussian probability. Integrating the extra MC smearing
gives the expectation of the common-random object templates over smearing
draws, separately for every original event. Other matched muons must also
fail the 15 GeV veto for the candidate to contribute. Unmatched vetoes
stay nominal, following the matched W object study.
"""

import argparse
import os
from pathlib import Path
from tempfile import NamedTemporaryFile

import numpy as np
from scipy.special import ndtr


PT = np.arange(26., 57.)
ETA = np.linspace(-2.4, 2.4, 49)


def probabilities(raw, variance):
    """Return the 30 pT-bin probabilities and the probability to pass the veto threshold."""
    sigma = np.sqrt(np.maximum(variance, 0.0))
    smooth = sigma > 0
    denom = np.where(smooth, sigma, 1.)
    cdf = ndtr((raw[:, None] / PT - 1.) / denom[:, None])
    cdf[~smooth] = raw[~smooth, None] >= PT
    # Passing the veto threshold requires a positive smeared curvature.
    above15 = ndtr((raw / 15. - 1.) / denom) - ndtr(-1. / denom)
    above15[~smooth] = raw[~smooth] > 15.
    return cdf[:, :-1] - cdf[:, 1:], above15


def other_legs_below(above15, group):
    """Probability all other matched veto legs in the event fail the threshold."""
    below = 1. - above15
    positive = np.where(below > 0, below, 1.)
    n = int(group.max()) + 1 if len(group) else 0
    nonzero_product = np.ones(n)
    np.multiply.at(nonzero_product, group, positive)
    zero_count = np.bincount(group, below == 0, minlength=n)
    return np.where(zero_count[group] == (below == 0), nonzero_product[group] / positive, 0.)


def histograms(data):
    raw = data["raw_pt"].astype(float)
    var0, shift = data["s2_nom"], data["delta_s2"]
    if shift.shape != (len(raw), 72):
        raise ValueError("Expected a full set of 72 variance shifts")
    group = np.unique(data["entry"], return_inverse=True)[1]
    eta = np.searchsorted(ETA, data["eta"], side="right") - 1
    if np.any((eta < 0) | (eta >= 48)) or np.any(~np.isin(data["charge"], [-1, 1])):
        raise ValueError("Unexpected charge or eta in matched W inputs")
    fold = data["fold"]
    if np.any((fold < 0) | (fold > 3)):
        raise ValueError("Expected four folds")
    key = (fold * 2 + (data["charge"] > 0)) * 48 + eta
    good = data["w_good"].astype(bool) & (data["w_other_veto"] == 0)
    weight = np.sign(data["gen_weight"][good])
    sort = key[good].argsort(kind="stable")
    occupied, start = np.unique(key[good][sort], return_index=True)

    def histogram(variance):
        h = np.zeros((4 * 2 * 48, len(PT) - 1))
        if len(start):
            bins, above15 = probabilities(raw, variance)
            contribution = bins[good] * (weight * other_legs_below(above15, group)[good])[:, None]
            h[occupied] = np.add.reduceat(contribution[sort], start, axis=0)
        return h.reshape(4, 2, 48, len(PT)-1)

    nom = histogram(var0)
    results = {"nominal": nom}
    for scale, name in ((1., "delta"), (10., "amp_delta")):
        arr = np.empty((*nom.shape, 72))
        for k in range(72):
            # The paired object control freezes tracks with no nominal draw.
            varied = np.where(var0 > 0., var0 + scale * shift[:, k], 0.)
            arr[..., k] = (histogram(varied) - nom) / scale
        results[name] = arr
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, nargs="+")
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    for source in args.source:
        with np.load(source) as d:
            result = histograms(d)
            result.update(source_uuid=str(d["source_uuid"]), pt_edges=PT, eta_edges=ETA)
        target = args.output_dir / source.name
        with NamedTemporaryFile(dir=target.parent, suffix=".npz", delete=False) as tmp:
            pending = Path(tmp.name)
        try:
            np.savez_compressed(pending, **result)
            os.replace(pending, target)
        finally:
            pending.unlink(missing_ok=True)
        print(target, flush=True)


if __name__ == "__main__":
    main()
