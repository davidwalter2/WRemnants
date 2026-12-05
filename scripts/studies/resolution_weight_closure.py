"""Normalisation closure of the muon resolution variation weights (ONNX reweight vs analytic splines).

For a fixed generator muon, a resolution variation implemented as a reweighting of the reco response must
average to one over the full reco phase space: E_reco[w_k | gen] = 1 for every variation k. Any deviation is a
normalisation error of the weights (cuts are not applied here, so there is no acceptance effect).

Per gen-matched (prompt, status 1) reco muon, with the same corrected + smeared reco kinematics as the
histmakers, the 72 Resolution_correction_smearing_variation weights are evaluated with both helpers
(SmearingUncertaintyReweightHelper and SmearingUncertaintyHelperParametrized) for that muon alone and filled,
summed, in bins of gen pt, gen eta and a reco-pt category (the latter only to look at the cut region).

Run with the histmaker options, e.g.
  python scripts/studies/resolution_weight_closure.py --filterProcs Zmumu_2016PostVFP --maxFiles 50 -j 64 -o OUTDIR
"""

from wremnants.utilities import common, parsing

analysis_label = common.analysis_label("mz_dilepton.py")
parser, initargs = parsing.common_parser(analysis_label)
parser.add_argument("--outname", default="resolution_weight_closure.hdf5")
parser.add_argument(
    "--responseTables",
    nargs="*",
    default=[],
    metavar="TAG=PATH[,exact][,clamp]",
    help="response tables tag=path[,exact][,clamp] (wremnants/production/response_table.py) whose point weights are evaluated as well",
)
args = parser.parse_args()

import hist
import ROOT

import narf
from wremnants.production import muon_calibration, nano_compat, response_table
from wremnants.production.datasets.dataset_tools import getDatasets
from wremnants.production.histmaker_tools import write_analysis_output
from wums import logging

logger = logging.setup_logger(__file__, args.verbose, args.noColorLogger)

era = args.era
datasets = getDatasets(
    maxFiles=args.maxFiles,
    filt=args.filterProcs,
    excl=args.excludeProcs,
    nanoVersion=args.nanoVersion,
    base_path=args.dataPath,
    era=era,
)

calib_filepaths = common.calib_filepaths
diff_weights_helper = ROOT.wrem.SplinesDifferentialWeightsHelper(
    calib_filepaths["tflite_file"]
)
mc_jpsi_crctn_helper, _ = muon_calibration.make_jpsi_crctn_helpers(
    calib_filepaths,
    muon_corr_mc=args.muonCorrMC,
    muon_corr_data=args.muonCorrData,
    scale_var_method="smearingWeightsSplines",
    make_uncertainty_helper=False,
)
mc_calibration_helper, _, _ = muon_calibration.make_muon_calibration_helpers(
    args, era=era
)
bias_helper = muon_calibration.make_muon_bias_helpers(args)
smearing_helper, res_helper_onnx = muon_calibration.make_muon_smearing_helpers(
    scale_var_method="onnxReweight"
)
_, res_helper_splines = muon_calibration.make_muon_smearing_helpers(
    scale_var_method="smearingWeightsSplines"
)
assert muon_calibration._is_onnx_reweight_helper(res_helper_onnx)
assert not muon_calibration._is_onnx_reweight_helper(res_helper_splines)
NVAR = res_helper_onnx.tensor_axes[0].size
# tag=path[,exact][,clamp]: "chain" tables through the drop-in pair and the spline helper,
# "exact" ones through ResponseTableResolutionHelper
table_helpers = {}
for spec in args.responseTables:
    tag, path, exact, clamp = muon_calibration.parse_response_table_spec(spec)
    table_helpers[tag] = (
        exact,
        (
            muon_calibration.make_table_resolution_helper(path, exact=True, clamp=clamp)
            if exact
            else response_table.make_response_table_helper(path, clamp=clamp)
        ),
    )

axes = [
    hist.axis.Variable(
        [5, 10, 15, 20, 25, 30, 35, 40, 45, 50, 56, 60, 80, 100, 200], name="genPt"
    ),
    hist.axis.Regular(24, -2.4, 2.4, name="genEta"),
    hist.axis.Variable(
        [0, 25, 60, 1e5], name="recoPtCat", underflow=False, overflow=False
    ),
]

ROOT.gInterpreter.Declare("""
ROOT::VecOps::RVec<bool> keep_nth_true(const ROOT::VecOps::RVec<bool> &m, int n) {
  ROOT::VecOps::RVec<bool> res(m.size(), false);
  int k = 0;
  for (std::size_t i = 0; i < m.size(); ++i) {
    if (m[i]) {
      if (k == n) res[i] = true;
      ++k;
    }
  }
  return res;
}
""")


def build_graph(df, dataset):
    results = []
    df = nano_compat.define_nano_compat(df, args.nanoVersion)
    df = df.DefinePerSample("unity", "1.0")
    weightsum = df.SumAndCount("unity")
    df = muon_calibration.define_corrected_muons(
        df,
        mc_calibration_helper,
        mc_jpsi_crctn_helper,
        args,
        dataset,
        smearing_helper,
        bias_helper,
    )
    df = df.Define(
        "closureMuons",
        "Muon_looseId && abs(Muon_dxybs) < 0.05 && Muon_correctedCharge != -99 && abs(Muon_correctedEta) < 2.4",
    )
    df = muon_calibration.define_genFiltered_recoMuonSel(df, "closureMuons", True)
    gf = muon_calibration.getColName_genFiltered_recoMuonSel("closureMuons", True)
    for n in range(2):
        sel = f"closureMuon{n}"
        dfn = df.Define(sel, f"keep_nth_true({gf}, {n})")
        dfn = dfn.Filter(f"Sum({sel}) == 1")
        dfn = muon_calibration.define_matched_gen_muons_kinematics(dfn, sel)
        dfn = muon_calibration.calculate_matched_gen_muon_kinematics(dfn, sel)
        dfn = muon_calibration.define_matched_reco_muon_kinematics(dfn, sel)
        kin = [
            f"{sel}_{v}"
            for v in ("recoPt", "recoEta", "recoCharge", "genPt", "genEta", "genCharge")
        ]
        dfn = dfn.Define(f"{sel}_response_weight", diff_weights_helper, kin)
        dfn = muon_calibration._define_muon_source_for_onnx_helper(dfn, sel)
        dfn = dfn.Define(
            "w_onnx",
            res_helper_onnx,
            [
                f"{sel}_{v}"
                for v in (
                    "recoPt",
                    "recoEta",
                    "recoPhi",
                    "recoCharge",
                    "genPt",
                    "genEta",
                    "genPhi",
                    "genCharge",
                    "muon_source",
                )
            ]
            + ["unity"],
        )
        dfn = dfn.Define(
            "w_splines",
            res_helper_splines,
            [f"{sel}_recoPt", f"{sel}_recoEta", f"{sel}_response_weight", "unity"],
        )
        for tag, (exact, th) in table_helpers.items():
            if exact:
                dfn = dfn.Define(f"w_{tag}", th, [*kin, "unity"])
                continue
            dfn = dfn.Define(f"{sel}_rw_{tag}", th, kin)
            dfn = dfn.Define(
                f"w_{tag}",
                res_helper_splines,
                [f"{sel}_recoPt", f"{sel}_recoEta", f"{sel}_rw_{tag}", "unity"],
            )
        for v in ("genPt", "genEta", "recoPt"):
            dfn = dfn.Define(f"m_{v}", f"{sel}_{v}[0]")
        cols = ["m_genPt", "m_genEta", "m_recoPt"]
        results.append(dfn.HistoBoost(f"count_mu{n}", axes, cols))
        for m in ("onnx", "splines", *table_helpers):
            results.append(
                dfn.HistoBoost(
                    f"sumw_{m}_mu{n}",
                    axes,
                    [*cols, f"w_{m}"],
                    tensor_axes=res_helper_onnx.tensor_axes,
                    storage=hist.storage.Double(),
                )
            )
            # sum of w^2, for the statistical uncertainty of the mean
            dfn = dfn.Define(
                f"w2_{m}",
                f"auto r = w_{m}; return Eigen::TensorFixedSize<double, Eigen::Sizes<{NVAR}>>(r * r);",
            )
            results.append(
                dfn.HistoBoost(
                    f"sumw2_{m}_mu{n}",
                    axes,
                    [*cols, f"w2_{m}"],
                    tensor_axes=res_helper_onnx.tensor_axes,
                    storage=hist.storage.Double(),
                )
            )
    return results, weightsum


resultdict = narf.build_and_run(datasets, build_graph)
write_analysis_output(resultdict, args.outname, args)
