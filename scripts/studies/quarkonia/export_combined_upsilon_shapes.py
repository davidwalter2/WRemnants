"""Write a Rabbit plotting workspace from the combined helicity measurement and its covariance."""

import argparse
from hashlib import sha256
from pathlib import Path

import h5py
import hist
import numpy as np
from wums import ioutils

from export_upsilon_covariance import coefficient_covariance, ratios, read_result


def export(source, output):
    with h5py.File(source) as f:
        states = f["resonances"].asstr()[:].tolist()
        pt, y = f["gen_pt_edges"][:], f["gen_absy_edges"][:]
        pre, post = (f[f"coefficients/{stage}"][:] for stage in ("prefit", "postfit"))
        cov = f["coefficients/covariance"][:]
        np.testing.assert_allclose(pre, ratios(f["helicity/prefit"][:]))
        np.testing.assert_allclose(post, ratios(f["helicity/postfit"][:]))
        np.testing.assert_allclose(cov, coefficient_covariance(f["helicity/postfit"][:], f["helicity/covariance"][:]),
                                   atol=1e-10, rtol=1e-9)
        unit_info = f["coefficients/units"].asstr()[:]
        np.testing.assert_array_equal(unit_info, ["pb", "1", "1", "1"])

    pt_axis = hist.axis.Variable(pt, name="ptVGen", flow=False)
    y_axis = hist.axis.Variable(y, name="absYVGen", flow=False)
    ai_axis = hist.axis.Integer(0, 3, name="ai", flow=False)
    indices = np.arange(post.size).reshape(post.shape)
    channels, order = {}, []
    for i, state in enumerate(states):
        masked = state + "_masked"
        for channel, select, axes in (
            (f"Select helicitySig:0 {masked}", indices[i, ..., 0], (pt_axis, y_axis)),
            (f"AngularCoefficients {masked} {masked}", indices[i, ..., 1:], (pt_axis, y_axis, ai_axis)),
        ):
            order.extend(select.ravel())
            channels[channel] = {}
            for stage, values in (("prefit", pre), ("postfit", post)):
                name = f"hist_{stage}_inclusive"
                h = hist.Hist(*axes, storage=hist.storage.Weight(), name=name)
                h.values()[...] = values.ravel()[select]
                if stage == "postfit":
                    h.variances()[...] = cov.diagonal()[select]
                channels[channel][name] = ioutils.H5PickleProxy(h)

    hcov = hist.Hist(*(hist.axis.Integer(0, post.size, name=a, flow=False) for a in ("x", "y")),
                     name="hist_postfit_inclusive_cov")
    hcov.values()[...] = cov[np.ix_(order, order)]
    mapped = dict(channels=channels, hist_postfit_inclusive_cov=ioutils.H5PickleProxy(hcov))
    info = dict(unfolded_states=states, detector_selection="2016 post-VFP MuOnia and isolated SingleMuon",
                combination_method="Correlated combination of postfit helicity cross sections",
                dy_gen_mass_edges_GeV=[8., 12.], luminosity_pb_inverse=16809.083707,
                source=str(source.resolve()), source_sha256=sha256(source.read_bytes()).hexdigest())
    meta = dict(meta_info={"product": "Combined unfolded spectra for plotting"},
                meta_info_input=dict(meta_info=info, channel_info={}),
                procs=np.asarray(states), pois=np.array([], dtype=str), nois=np.array([], dtype=str))
    output.parent.mkdir(parents=True, exist_ok=True)
    temporary = output.with_suffix(".part.hdf5")
    with h5py.File(temporary, "w") as f:
        ioutils.pickle_dump_h5py("meta", meta, f)
        ioutils.pickle_dump_h5py("results", {"mappings": {"CompositeMapping": mapped}}, f)
    edges, stored_pre, stored_post, stored_cov, _, stored_states = read_result(temporary, True)
    np.testing.assert_array_equal(edges["ptVGen"], pt)
    np.testing.assert_array_equal(edges["absYVGen"], y)
    np.testing.assert_array_equal(stored_states, states)
    for stored, input_array in ((stored_pre, pre), (stored_post, post), (stored_cov, cov)):
        np.testing.assert_array_equal(stored, input_array)
    temporary.replace(output)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    export(args.source, args.output)
