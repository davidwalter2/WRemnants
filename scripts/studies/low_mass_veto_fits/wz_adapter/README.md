# Joint W/Z analytic backgrounds for the JAX benchmark

Rabbit JAX cabefbe accepts one integer order in its built-in
`AxisExpPolyModel`. The December 14 W/Z analysis also requires shared
same-sign and opposite-sign coefficients, multiple shape axes and order
limits, process tags, and eta grouping. `wz_poly.WZPoly` is a local JAX
model for exactly those three command-line specifications. It uses
Rabbit's dotted model loader. The plugin has **no Verus proof**.

After sourcing the JAX checkout's `setup.sh`, replace `rabbit_fit.py`
with `bash /path/to/wz_adapter/rabbit_fit_wz.sh`. The wrapper substitutes
`wz_poly.WZPoly` for the three `AxisExpPolyModel` class names. All other
arguments pass through unchanged, including the W channel's
`SmoothExtendedABCDIsoMT` model. The plugin rejects unfamiliar specifications.

The parity test compares the parameter ordering and defaults, multiplicative
scales, and the gradient of a weighted sum of scales for a fixed random
draw. It uses the local WRemnants TensorFlow implementation as reference.
From the WRemnants checkout inside the v72 image, with the local TF Rabbit
and the JAX checkout alongside WRemnants, run

```bash
source setup.sh
export PYTHONPATH="$PYTHONPATH:$(realpath ../rabbit-verus-jax-261221)"
export CUDA_VISIBLE_DEVICES="" JAX_PLATFORMS=cpu VERIFIED_HEP_DISABLE_XLA_CACHE=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 TF_NUM_INTRAOP_THREADS=1 TF_NUM_INTEROP_THREADS=1
adapter=scripts/studies/low_mass_veto_fits/wz_adapter
python3 -B "$adapter/check_wz_poly.py"
python3 -B "$adapter/check_wz_poly.py" --card /ceph/submit/data/user/d/david_w/WMassAnalysis/rabbit_results/261214_inSitu_topTheorySysts_WZ/Combination_ZMassDileptonWMass/Combination.hdf5
```

The second check reads only the channel metadata and process names. Neither
command reads the large nuisance tensor or runs a fit. These checks isolate
the three analytic terms. Fit convergence and agreement of the final results
need separate checks.
