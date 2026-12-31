"""Check the unfiltered samples from run_upsilon_source_reference.sh.

Run from the WRemnants checkout with Python and NumPy. Prints an HTML report.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np

from export_upsilon_reweighting import PTHAT


def load_decays(directory, state):
    name = f"Y{state}S"
    source = json.loads((directory / "provenance.json").read_text())[name]
    if hashlib.sha256((directory / f"{name}.cmnd").read_bytes()).hexdigest() != source["cmnd_sha256"]:
        raise ValueError(f"Changed generator card for {name}")
    chunks = []
    for rep in range(4):
        for k, lower in enumerate(PTHAT[:-1]):
            if lower < 8:  # Match the private production threshold.
                continue
            idx = state - 1 + 3 * (k + (len(PTHAT) - 1) * rep)
            base = directory / f"ref_{idx}"
            meta = json.loads(base.with_suffix(".csv.json").read_text())
            if (meta["seed"] != 1240301 + idx or meta["pthat"] != [lower, PTHAT[k + 1]]
                    or "PYTHIA version 8.240" not in base.with_suffix(".log").read_text()):
                raise ValueError(f"Unexpected generator settings for {base}")
            data = np.loadtxt(base.with_suffix(".csv"), skiprows=1, delimiter=",", ndmin=2)
            if len(data) != meta["decays"] or not np.isfinite(data).all() or (data[:, 6] <= 0).any():
                raise ValueError(f"Incomplete or invalid events in {base}")
            chunks.append(data[data[:, 1] == state, 2:6])
    return np.concatenate(chunks)


def moments(c, phi):
    # csAngularMoments in theoryTools.hpp, without the constant UL.
    s = np.sqrt(1 - c**2)
    x, y = s * np.cos(phi), s * np.sin(phi)
    return np.column_stack([4 - 10*c*c, 10*c*x, 10*(x*x-y*y), 4*x, 4*c,
                            10*x*y, 10*c*y, 4*y])


# Under isotropy the eight projectors are orthogonal after centering.
# E[x^2] = 1/3, E[x^4] = 1/5, E[x^2 y^2] = 1/15 for a random unit vector.
NULL = np.array([2/3, 0, 0, 0, 0, 0, 0, 0])
VAR = np.array([80/9, 20/3, 80/3, 16/3, 16/3, 20/3, 20/3, 16/3])


def test_statistic(stat, dof):
    # Upper tail of chi-square for even degrees of freedom.
    t = stat / 2
    p = math.fsum(math.exp(k * math.log(t) - t - math.lgamma(k + 1))
                  for k in range(dof // 2)) if t else 1.
    return f"χ² = {stat:.2f} for {dof} degrees of freedom, p = {p:.3g}"


def table(label, rows):
    print(f"<h2>{label}</h2><table><tr><th>Υ</th><th>pT [GeV]</th><th>|Y|</th><th>Decays</th>")
    print("".join(f"<th>A{i}</th>" for i in range(8)) + "</tr>")
    stats = []
    for state, pt, y, values in rows:
        n = len(values)
        if n < 100:
            raise ValueError(f"Too few events in {state}, {pt}, {y}")
        mean, err = values.mean(axis=0), np.sqrt(VAR/n)
        stats.append(np.sum((mean - NULL)**2 / err**2))
        print(f"<tr><td>{state}S</td><td>{pt}</td><td>{y}</td><td>{n:,}</td>")
        print("".join(f"<td>{m:.4f} ± {e:.4f}</td>" for m, e in zip(mean, err)) + "</tr>")
    print("</table><p>" + test_statistic(sum(stats), 8*len(stats)) + "</p>")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference", type=Path, default=Path(".upsilon_mz_reweight/reference"))
    parser.add_argument("--payload", type=Path, default=Path(
        "wremnants-data/data/reweighting/upsilon_prefsr_2016postVFP.json"))
    args = parser.parse_args()
    bins = json.loads(args.payload.read_text())
    pt_edges, y_edges = bins["pt_edges_GeV"], bins["abs_y_edges"]
    pt_edges[-1] = np.inf
    inclusive, cells = [], []
    for state in (1, 2, 3):
        decays = load_decays(args.reference, state)
        pt, y, c, phi = decays[abs(decays[:, 1]) < y_edges[-1]].T
        values = moments(c, phi)
        inclusive.append((state, "All", f"0–{y_edges[-1]:g}", values))
        for lo, hi in zip(pt_edges, pt_edges[1:]):
            for a, b in zip(y_edges, y_edges[1:]):
                mask = (pt >= lo) & (pt < hi) & (abs(y) >= a) & (abs(y) < b)
                cells.append((state, f"{lo:g}–{hi:g}", f"{a:g}–{b:g}", values[mask]))

    print("""<!doctype html><meta charset="utf-8"><title>Υ generator isotropy check</title>
    <style>body{font:16px/1.45 system-ui;color:#182633;margin:2rem}
    p{max-width:85ch}th,td{white-space:nowrap;padding:.4em;text-align:right}
    table{border-collapse:collapse;font:14px monospace}tr:nth-child(even){background:#edf3fa}
    th{position:sticky;top:0;background:#174469;color:white}</style>
    <h1>Υ → μμ before the single-muon filter</h1>
    <p>PYTHIA 8.240 with the private 2016 post-VFP production cards, before PHOTOS.
    No cuts on either muon. The isotropic expectation in the Collins–Soper frame
    is A₀ = 2/3 and A₁ through A₇ = 0. Errors are one standard deviation under isotropy.</p>
    <p>Each decay has equal weight. The six hard-scattering slices above p̂T = 8 GeV
    are pooled to test a common decay law. This oversamples high pT relative to the
    production spectrum. The two tests use the same events and should be read separately.</p>""")
    table("All boson transverse momenta", inclusive)
    table("Bins of the Υ correction", cells)
    print("<p>Source in WRemnants <code>scripts/studies/quarkonia/check_upsilon_isotropy.py</code>. "
          "Inputs from <code>run_upsilon_source_reference.sh</code> with four seeds per slice.</p>")


if __name__ == "__main__":
    main()
