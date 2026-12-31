"""Check the plotted bands against the Upsilon fit's own basis and cell results."""

import numpy as np
import pytest

from scripts.studies.quarkonia import fit_upsilon_iso_efficiency as fit
from scripts.studies.quarkonia import plot_upsilon_iso_summary as plot


def _summary(axis="eta", mode="decorr", order=2, per_state=False):
    # Leave out the first and last pT bins. The fit still maps [20, 60] to
    # [-1, 1]. Use nonconsecutive eta indices and non-midpoint pT centers.
    cells = []
    for i, eta in [(1, (-1, 0) if axis == "eta" else (0, 1)), (3, (1, 2))]:
        for j, pt in enumerate([32, 46], start=1):
            cells.append(
                dict(
                    label=f"{axis}{i}_pt{j}",
                    coord=[i, j],
                    axis_names=[axis, "pt"],
                    centers={"pt": pt},
                    bounds={axis: eta, "pt": (20 + 10 * j, 30 + 10 * j)},
                    xtilde={"pt": (pt - 40) / 20},
                )
            )
    names, basis = fit.build_basis_matrix(
        [c["coord"] for c in cells],
        cells,
        "cheb_linear",
        eta_mode=mode,
        pt_order=order,
        per_state_sf=per_state,
    )
    n = len(names)
    theta = np.linspace(-0.04, 0.01, n)
    cov = (np.eye(n) + 0.3) * 1e-4
    rows = fit.compute_cell_results(
        "cheb_linear",
        np.full((3, len(cells)), 0.7),
        np.ones((3, len(cells), 2, 1)),
        basis,
        theta,
        cov,
        cells,
    )
    return dict(
        cells=rows[::-1],
        mode="cheb_linear",
        etaMode=mode,
        ptOrder=order,
        ptRange=[20, 60],
        perStateSF=per_state,
        param_names=names,
        theta=theta,
        cov_theta=cov,
    )


@pytest.mark.parametrize("axis", ["eta", "abseta"])
@pytest.mark.parametrize("mode", ["decorr", "additive"])
@pytest.mark.parametrize("order", range(4))
def test_iso_band(axis, mode, order):
    summary = _summary(axis, mode, order)
    name, groups = plot._eta_pt_groups(summary)
    assert name == axis
    # Re-evaluate the fit at both edges, including off-diagonal covariance.
    coords = [r["coord"] for rows in groups.values() for r in rows]
    meta = [
        dict(axis_names=[axis, "pt"], xtilde={"pt": x})
        for _ in groups
        for x in (-0.5, 0.5)
    ]
    _, basis = fit.build_basis_matrix(
        coords,
        meta,
        "cheb_linear",
        eta_mode=mode,
        pt_order=order,
    )
    for i, rows in enumerate(groups.values()):
        grid, sf, err = plot._iso_band(summary, axis, rows, (30, 50))
        np.testing.assert_allclose(grid[[0, -1]], [30, 50])
        b = basis[0][[2 * i, 2 * i + 1]]
        np.testing.assert_allclose(sf[[0, -1]], 1 + b @ summary["theta"])
        var = np.diag(b @ summary["cov_theta"] @ b.T)
        np.testing.assert_allclose(err[[0, -1]], np.sqrt(var))


def test_cell_fallback_and_legacy_range():
    s = _summary()
    axis, groups = plot._eta_pt_groups(s)
    rows = groups[(1, 2)]
    assert plot._iso_band(dict(s, perStateSF=True), axis, rows, (30, 50)) is None
    assert plot._iso_band(dict(s, cov_theta=[]), axis, rows, (30, 50)) is None
    del s["ptRange"]
    assert plot._iso_band(s, axis, rows, (30, 50)) is None
    assert plot._iso_band(s, axis, rows, (20, 60)) is not None
    rows[0]["sf_pass"] += 0.02
    assert plot._iso_band(s, axis, rows, (20, 60)) is None


def test_2d_and_3d_projections():
    s = _summary()
    assert plot._projection_for_axis(s, "eta") is s
    assert plot._projection_for_axis(s, "abseta") is None
    assert plot._projection_for_axis(s, "dR") is None
    for row in s["cells"]:
        row["bounds"]["dR"] = [0.4, 0.55]
    assert plot._projection_for_axis(s, "dR") is s
    assert plot._eta_pt_groups(s) is None


def test_combined_state_points(monkeypatch):
    summary = _summary(per_state=True)
    saved = []

    def check_plot(fig, outdir, name, args):
        saved.append(name)
        ax = fig.axes[0]
        assert ax.get_ylim()[0] < 1 < ax.get_ylim()[1]
        field = "sf_fail" if "antiiso" in name else "sf_pass"
        curves, _ = ax.get_legend_handles_labels()
        assert len(curves) == 2
        for line, bounds in zip(curves, [(1, 2), (-1, 0)]):
            rows = plot._eta_pt_groups(summary)[1][bounds]
            np.testing.assert_allclose(line.get_ydata(), [r[field] for r in rows])
        plot.plt.close(fig)

    monkeypatch.setattr(plot, "_save_plot", check_plot)
    plot.plot_sf_vs_pt_by_eta(summary, ".", None)
    assert saved == ["upsilon_iso_sf_vs_pt_by_eta", "upsilon_antiiso_sf_vs_pt_by_eta"]
