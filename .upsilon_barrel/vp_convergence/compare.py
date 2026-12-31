"""Compare native Rabbit minima produced from the same VP-corrected input card."""
import hashlib
import json
from pathlib import Path

import h5py
import numpy as np

from wums import ioutils


def read_result(path):
    with h5py.File(path) as handle:
        result = ioutils.pickle_load_h5py(handle["results"])
        run_args = ioutils.pickle_load_h5py(handle["meta"])["meta_info"]["args"]
        pars = result["parms"].get()
        cov = result["cov"].get()
        names = np.asarray(list(pars.axes[0]))
        np.testing.assert_array_equal(names, list(cov.axes[0]))
        np.testing.assert_array_equal(names, list(cov.axes[1]))
        np.testing.assert_allclose(pars.variances(), np.diag(cov.values()), rtol=1e-12)
        assert np.isfinite(pars.values()).all() and np.all(pars.variances() > 0)
        return dict(names=names, x=pars.values(), cov=cov.values(), status=result["minimizer_status"],
                    edm=float(result["edmval"]), nll=float(result["nllvalreduced"]), args=run_args)

directory = Path(__file__).resolve().parent
name = "fitresults_observed.hdf5"
before = read_result(directory.parent / "vp_model" / name)
after = read_result(directory / name)
np.testing.assert_array_equal(before["names"], after["names"])
changes = {k: [v,after["args"][k]] for k,v in before["args"].items() if v!=after["args"][k]}
assert set(changes) == {"minimizerGtol","outpath"}, changes
card = Path(before["args"]["filename"])
err = np.sqrt(np.diag(before["cov"]))
d = after["x"] - before["x"]
shift = d / err
index = np.argmax(np.abs(shift))
joint = float(np.linalg.norm(np.linalg.solve(np.linalg.cholesky(before["cov"]), d)))
out = dict(
    card=str(card), card_sha256=hashlib.sha256(card.read_bytes()).hexdigest(),
    nominal_fit=str((directory.parent / "vp_model" / name).resolve()), alternate_fit=str(directory / name),
    native_likelihood_field="nllvalreduced", nominal_nll=before["nll"], alternate_nll=after["nll"],
    delta_nll=after["nll"]-before["nll"], nominal_edm=before["edm"], alternate_edm=after["edm"],
    nominal_minimizer=before["status"], alternate_minimizer=after["status"],
    nominal_status=before["status"]["status"], alternate_status=after["status"]["status"],
    nominal_success=before["status"]["success"], alternate_success=after["status"]["success"],
    number_of_parameters=len(d), max_parameter_shift_postfit_sigma=float(abs(shift[index])),
    max_shift_parameter_name=(str(before["names"][index]) if np.any(d) else None),
    max_abs_parameter_difference=float(max(abs(d))), joint_shift_mahalanobis=joint,
    max_abs_postfit_uncertainty_ratio_change=float(max(abs(np.sqrt(np.diag(after["cov"]))/err-1))),
    changed_rabbit_arguments=changes,
)
text = json.dumps(out, indent=2, allow_nan=False) + "\n"
(directory/"comparison.json").write_text(text)
print(text)
