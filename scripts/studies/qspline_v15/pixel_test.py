"""Compare the two unconditional CDFs using the same held-out v15 tracks."""

from fit import data, extension, np
import ROOT

ROOT.gInterpreter.ProcessLine(".O 3")
from wremnants.production import muon_calibration as m

assert ROOT.gInterpreter.Declare("""
ROOT::RVec<double> checkCDF(const wrem::QuantileSplineResponse &model,
                           const ROOT::RVec<float> &x){
    ROOT::RVec<double> ans(x.size()/5);
    for(size_t i=0;i<ans.size();i++){
        const float *p=x.data()+5*i;
        auto eval=model.muon(p[0],model.eta_bin(p[1]),p[2]>0);
        ans[i]=eval(p[4]).F;
    }
    return ans;
}
""")
models = [
    m.make_quantile_spline_response(str(extension / (name + ".npz")), i == 1)
    for i, name in enumerate(["muon200", "inclusive200"])
]
bins = [1, 3, 5, 10, 26, 60, 100, 200, 210]
result = np.zeros((2, len(bins) - 1, 2, 2, 6), dtype="i8")
for i, x in data("combined200"):
    if i % 5 or not len(x):
        continue
    flat = np.ascontiguousarray(x).ravel()
    v = ROOT.VecOps.AsRVec(flat)
    p, e, c, b, q = x.T
    for j, model in enumerate(models):
        F = np.asarray(ROOT.checkCDF(model, v))
        assert np.isfinite(F).all()
        a = np.column_stack(
            [
                np.ones(len(x)),
                F < 0.5,
                abs(F - 0.5) < 0.341344746,
                abs(F - 0.5) < 0.477249868,
                abs(F - 0.5) > 0.498650102,
                abs(q - 1) > 0.10,
            ]
        )
        np.add.at(
            result[j],
            (
                np.searchsorted(bins, p, side="right") - 1,
                b.astype(int),
                (abs(e) >= 1.6).astype(int),
            ),
            a.astype("i8"),
        )
np.save(extension / "pixel_test.npy", result)
print(result.sum(axis=(1, 2, 3)))
