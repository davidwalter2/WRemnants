"""Check MuOnia overlays and build the HTML comparison from the original covariance."""
import csv
import hashlib
import json
from pathlib import Path

import h5py
import numpy as np

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[2] / ".upsilon_combined_spectra"
OUT = BASE / "lo_261218"


def main():
    source = hashlib.sha256((HERE / "predict_upsilon_lo.py").read_bytes()).hexdigest()
    with h5py.File(BASE / "muonia/spectra/observable_covariance.hdf5") as f:
        c = f["coefficients"]
        assert list(c["components"][:]) == [b"sigmaUL", b"A0", b"A1", b"A2"]
        data, pre, cov = c["postfit"][:], c["prefit"][:], c["covariance"][:]
        pt, y = f["gen_pt_edges"][:], f["gen_absy_edges"][:]
        assert pt[1] == 20 and np.isinf(pt[-1]) and y[0] == 0 and y[-1] == 2.4
        states = f["resonances"].asstr()[:3]
    with (OUT / "predictions.csv").open() as f:
        predictions = list(csv.DictReader(f))
    assert len(predictions) == 144
    rows = []
    for i, state in enumerate(states):
        assert state == f"Y{i+1}S"
        weights = np.zeros_like(data)
        weights[i,1:,:,0] = 1.
        measured = (data*weights).sum()
        err = np.sqrt(weights.ravel() @ cov @ weights.ravel())
        prefit = (pre*weights).sum()
        rates = []
        for kind in ("rates", "angular"):
            payload = json.loads((OUT / f"{state}_{kind}.json").read_text())
            assert payload["source_sha256"] == source
            assert payload["edges"] == [*pt[:-1],None] and payload["absY"] == list(y)
            for model in payload["series"]:
                if kind == "rates":
                    total = sum(sum(vals[1:]) for vals in model["values"].values())
                    np.testing.assert_allclose(total, sum(float(r["B_mumu_sigma_bin_pb"]) for r in predictions
                                                         if r["state"] == state and r["model"] == model["label"]))
                    rates.append(total)
            for j in range(1,len(y)):
                for var in (["sigmaUL"] if kind == "rates" else ["A0","A1","A2"]):
                    stem = OUT / "plots" / f"spectra_{state}_y{j}_{var}"
                    log = stem.with_suffix(".log").read_text()
                    assert json.loads(log.split("Prediction input:\n")[-1]) == payload, stem
                    for suffix in [".pdf",".png"]:
                        assert stem.with_suffix(suffix).stat().st_size > 10000
        incl, direct = rates
        rows.append(f"<tr><td>Υ({i+1}S)</td><td>{measured:.1f} ± {err:.1f}</td>"
                    f"<td>{prefit:.1f}</td><td>{direct:.1f}</td><td>{incl:.1f}</td>"
                    f"<td>{incl/measured:.2f}</td></tr>")
    html = (HERE / "upsilon_lo.html").read_text().replace("<!-- rates -->","\n".join(rows))
    (OUT / "comparison.html").write_text(html)
    print(*rows,sep="\n")


if __name__ == "__main__":
    main()
