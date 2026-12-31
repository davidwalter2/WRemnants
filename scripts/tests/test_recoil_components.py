"""The uncapped variation must match full recalibration on either side of qTmax."""

from pathlib import Path

import ROOT

from wremnants.production import (  # noqa: F401 (load TFLite and recoil helpers)
    recoil_tools,
)


def test_recoil_components():
    path = str(
        Path(__file__).resolve().parents[2]
        / "wremnants-data/data/recoil/highPU_DeepMETPVRobust/model_mc_data.tflite"
    )
    n = int(ROOT.wrem.read_recoil_meta_nstat(path))
    assert ROOT.gInterpreter.Declare(r"""
template<size_t N> void check_recoil_components(const std::string &path) {
  wrem::RecoilCalibrationHelper<N> helper(path, "base_transform", true);
  wrem::RecoilCalibrationQtExtrapHelper<N> extrap(helper, 200.);
  for (double pt : {5., 199., 200., 205., 350.}) {
    auto capped = helper(std::min(pt,200.), -4., 7.);
    auto corrected = extrap(pt, -4., 7., capped);
    auto direct = helper(pt, -4., 7.);
    static_assert(sizeof(corrected) < sizeof(direct));
    if (!(std::abs(corrected.ut_para_corr(0) - direct.ut_para_corr(0)) < 1e-12 &&
          std::abs(corrected.ut_perp_corr(0) - direct.ut_perp_corr(0)) < 1e-12))
      throw std::runtime_error("uncapped recoil mismatch");
  }
}
""")
    ROOT.check_recoil_components[n](path)
    print("recoil components OK", n)


if __name__ == "__main__":
    test_recoil_components()
