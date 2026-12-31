import subprocess, os, glob
import ROOT, numpy as np

ROOT.gInterpreter.ProcessLine(".O 3")
from wremnants.production import muon_calibration as m

src = subprocess.check_output(
    ["git", "show", "1d4dd41f:wremnants/production/include/muon_calibration.hpp"], text=True
)
cls = src[src.index("class SplinesDifferentialWeightsHelper {") :].split("\n};")[0] + "\n};"
assert ROOT.gInterpreter.Declare(
    "namespace wrem {\n" + cls.replace("SplinesDifferentialWeightsHelper", "PRLegacy") + "\n}"
)
assert ROOT.gInterpreter.Declare(r"""
#include <chrono>
template<class Helper>
double speed(Helper &h, const std::vector<float>& x,int n){
 ROOT::VecOps::RVec<float> p(1),e(1),r(1);
 ROOT::VecOps::RVec<int> c(1);
 double sum=0;
 auto start=std::chrono::steady_clock::now();
 for(int i=0;i<n;i++){
 int j=5*(i%(x.size()/5));
 p[0]=x[j];e[0]=x[j+1];c[0]=x[j+2];r[0]=p[0]/x[j+4];
 auto w=h(r,e,c,p,e,c);
 sum+=w[0].first+w[0].second;
 }
 std::cout<<sum<<" ";
 return std::chrono::duration<double,std::micro>(std::chrono::steady_clock::now()-start).count()/n;
}
""")
f = m.common.calib_filepaths["tflite_file"]
models = [
    ("quantile", m.make_quantile_spline_response_helper(), 30000),
    ("native", ROOT.wrem.SplinesDifferentialWeightsHelper(f), 30000),
    ("legacy", ROOT.wrem.PRLegacy(f), 3000),
]
a = np.load(sorted(glob.glob(os.environ["O"] + "/W_*.npy"))[0])
a = a[(a[:, 0] > 25) & (a[:, 0] < 60) & (abs(a[:, 4] - 1) < 0.3)][:3000]
assert len(a) == 3000
x = ROOT.std.vector["float"](a.flatten().tolist())
for k, h, n in models:
    ROOT.speed(h, x, 200)
    print(k, [ROOT.speed(h, x, n) for _ in range(5)], flush=True)
from fast import original

h = original()
ROOT.speed(h, x, 200)
print("PR797", [ROOT.speed(h, x, 30000) for _ in range(5)], flush=True)
args = [a[:, 0] / a[:, 4], a[:, 1], a[:, 2].astype("i4"), a[:, 0], a[:, 1], a[:, 2].astype("i4")]
args = [ROOT.VecOps.AsRVec(np.ascontiguousarray(v)) for v in args]


def weights(helper):
    return np.array([(r.first, r.second) for r in helper(*args)])


ref = weights(models[0][1])
print(
    "scaled change percentiles",
    np.percentile(abs(weights(h) - ref) / (1 + abs(ref)), [50, 95, 99, 100], axis=0),
)
reader = ROOT.wrem.NativeMuonResponseModel()
assert reader.load(f)
for pt in (
    1,
    5,
    8,
    9,
    9.01,
    10,
    10.01,
    15,
    20,
    21,
    22,
    25,
    40,
    60,
    65,
    70,
    75,
    79,
    80,
    80.1,
    81,
    90,
    99,
    100,
    110,
    150,
    200,
):
    print("legacy", pt, reader.evaluate(float(pt), 0.2, 1, 1.01).first)
