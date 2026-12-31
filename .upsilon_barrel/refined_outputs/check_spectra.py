import hashlib
from pathlib import Path
import json
import subprocess
import sys

import h5py
import numpy as np

out = Path(sys.argv[1])
mapped = out / "fitresults_coefficients.hdf5"
digest = hashlib.sha256(mapped.read_bytes()).hexdigest()
with h5py.File(out / "observable_covariance.hdf5") as f:
    group = f["coefficients"]
    prefit, postfit = group["prefit"][:], group["postfit"][:]
    assert prefit.shape == postfit.shape == (3, 9, 3, 4)
    error = np.sqrt(np.diag(group["covariance"][:])).reshape(prefit.shape)
    for s in range(3):
        for y in range(3):
            for i, c in enumerate(("sigmaUL", "A0", "A1", "A2")):
                stem = out / "plots" / f"spectra_Y{s+1}S_y{y+1}_{c}"
                for suffix in (".log", ".pdf", ".png"):
                    assert stem.with_suffix(suffix).stat().st_size > 1000
                log = stem.with_suffix(".log").read_text()
                assert f"input_sha256:\n{digest}" in log
                vals = json.loads("{" + log.split("\nspectra{")[-1])
                m, d, e = (arr[s,:,y,i] for arr in (prefit,postfit,error))
                comparison = m - d if i else m / d
                comparison_err = e if i else np.abs(m) * e / d**2
                for key, expected in (("prefit",m),("postfit",d),("postfit_std",e),
                                      ("comparison",comparison),("comparison_std",comparison_err)):
                    np.testing.assert_allclose(vals[key],expected,rtol=1e-9,atol=1e-12)
                pdf = subprocess.check_output(["pdftotext","-layout",str(stem.with_suffix(".pdf")),"-"],text=True)
                assert "ptVGen" not in pdf and "Pre-FSR" in pdf
print("Validated 36 PDF/PNG/log sets, all 324 prefit, postfit, comparison values and error bars.")
