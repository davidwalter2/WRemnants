"""CPU parity with TensorFlow Rabbit for analytic fakes, without running a fit.

Source WRemnants/setup.sh and append the JAX checkout to PYTHONPATH. Use
--card Combination.hdf5 to test the production binning from metadata only.
"""
import argparse
from types import SimpleNamespace

import h5py
import hist
import jax
import jax.numpy as jnp
import numpy as np
import tensorflow as tf
from rabbit.param_models.param_model import AxisExpPolyModel
from rabbit_jax.param_models import load_model
from wums import ioutils
from wz_poly import SPECS


def inputs(path):
    if path:
        with h5py.File(path, "r") as f:
            return ioutils.pickle_load_h5py(f["meta"])["channel_info"], f["hprocs"][:]
    axis = hist.axis.Regular
    info = {"other": dict(axes=[axis(3, 0, 3, name="dummy")], masked=False)}
    for spec in SPECS:
        for i, name in enumerate(spec[0].split(",")):
            axes = [
                axis(4 + 4*i, -2.4, 2.4, name="eta"),
                axis(5 + 2*i, 26.0, 54.0, name="pt"),
            ]
            if "recoUT" in spec[2]:
                axes.append(axis(6, 0, 1, name="recoUT_quantile"))
            if "Iso" not in spec[0]:
                axes.append(axis(i + 1, -2.0, 2.0, name="charge"))
            info[name] = dict(axes=axes, masked=False)
    return info, np.array([b"Z", b"Fake", b"W"])


def check(path, native=False):
    info, procs = inputs(path)
    data = dict(channel_info=info, procs=procs, nproc=len(procs))
    tfdata = SimpleNamespace(**data, dtype=tf.float64)
    jdata = SimpleNamespace(**data, dtype=jnp.float64)
    rng = np.random.default_rng(261214)
    for spec in SPECS:
        tfmodel = AxisExpPolyModel.parse_args(tfdata, *spec)
        name = "AxisExpPolyModel" if native else "wz_poly.WZPoly"
        jmodel = load_model(name, jdata, *spec, allowNegativeParam=False)
        np.testing.assert_array_equal(tfmodel.params, jmodel.params)
        np.testing.assert_array_equal(tfmodel.xparamdefault, jmodel.xparamdefault)
        assert tfmodel.npoi == jmodel.npoi and tfmodel.npou == jmodel.npou
        x = rng.normal(scale=0.12, size=jmodel.nparams)
        p = tf.constant(x)
        with tf.GradientTape() as tape:
            tape.watch(p)
            target = tfmodel.compute(p)
            weights = rng.normal(size=tuple(target.shape))
            loss = tf.reduce_sum(target * weights)
        gradient = tape.gradient(loss, p).numpy()
        got, pullback = jax.vjp(jax.jit(jmodel.compute), jnp.asarray(x))
        deriv, = pullback(jnp.asarray(weights))
        np.testing.assert_allclose(got, target, rtol=2e-13, atol=2e-13)
        np.testing.assert_allclose(deriv, gradient, rtol=2e-12, atol=2e-11)
        print(spec[0], "nparams", jmodel.nparams, "max |delta yield|",
              np.max(np.abs(np.asarray(got) - target.numpy())),
              "max |delta weighted gradient|", np.max(np.abs(np.asarray(deriv) - gradient)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--card")
    parser.add_argument("--native", action="store_true", help="Test upstream AxisExpPolyModel")
    args = parser.parse_args()
    check(args.card, args.native)
