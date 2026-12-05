"""Brute-force validation of the muon resolution variation templates (Resolution_correction_smearing_variation).

The nominal MC resolution smearing is k -> k_raw (1 + eps sigma), sigma^2 = sigma^2_data - sigma^2_MC (relative,
per muon, seeded per event; SmearingHelperParametrized). A resolution variation changes sigma^2_data by
delta_k (eigenvector k of the parameter covariance). Its exact effect is to smear the unsmeared MC with
sigma^2 + delta_k instead, i.e. the explicit convolution of the true MC response with a wider Gaussian. Here this
is done with common random numbers: eps is recovered per muon from the nominal smearing, and
k_var = k_raw (1 + eps sqrt(sigma^2 + lambda delta_k)), exact for either sign of delta_k (as long as
sigma^2 + lambda delta_k >= 0), with very little statistical noise because every event moves deterministically.
All cuts are re-applied on the varied momenta, so migrations across the pt cuts and the mll window are included.

On the same events and selection the script fills
  nominal                          etaAbsEta x mll
  res_onnx / res_splines           etaAbsEta x mll x variation, reweighting with the histmaker helpers
  res_brute / res_brute_lam<L>     etaAbsEta x mll x variation, re-smeared with lambda = 1 / L (--bruteLambdas, default
                                   1 10); negative lambda -> res_brute_lam<|L|>m. The symmetric difference
                                   [T(+L) - T(-L)] / (2 L) is the linear response without the O(L^2) term
  clip_lam<L>[m]                   variation x nclip: per event, the number of selected muons (0-2) for which
                                   sigma^2 + lambda delta_k < 0 and the varied sigma^2 is clipped at zero
  nosmear                          number of selected muons with sigma^2 <= 0 (no nominal smearing, no variation)
  res_<tag>                        etaAbsEta x mll x variation, point weights of the response table <tag>
                                   (--responseTables tag=path), through the same helper as res_splines

Selection (dilepton-like, without trigger / scale factors): exactly two muons passing loose ID, dxybs, global +
high purity + medium ID, pfRelIso04 < 0.15, |eta| < 2.4, opposite charge, both gen-matched prompt; then
26 < pt < 60 GeV for both and 60 < mll < 120 GeV (on the nominal or the varied momenta).
"""

from wremnants.utilities import common, parsing

analysis_label = common.analysis_label("mz_dilepton.py")
parser, initargs = parsing.common_parser(analysis_label)
parser.add_argument("--outname", default="resolution_bruteforce.hdf5")
parser.add_argument(
    "--lambdaLarge",
    type=float,
    default=10.0,
    help="scale of delta_k for the linearity check",
)
parser.add_argument(
    "--bruteLambdas",
    type=float,
    nargs="+",
    default=None,
    help="scales lambda of delta_k for the brute-force templates (default: 1 and --lambdaLarge)",
)
parser.add_argument(
    "--foldWeights",
    action="store_true",
    help="also fill the reweighting / table templates per statistical fold (res_<m>_folds)",
)
parser.add_argument(
    "--nFolds",
    type=int,
    default=4,
    help="statistical folds of the nominal and brute-force templates (*_folds histograms)",
)
parser.add_argument(
    "--responseTables",
    nargs="*",
    default=[],
    metavar="TAG=PATH[,exact][,clamp]",
    help="response tables tag=path[,exact][,clamp] (wremnants/production/response_table.py) whose point weights are filled as res_<TAG>",
)
args = parser.parse_args()

import hist
import numpy as np
import ROOT

import narf
from wremnants.production import (
    mcstat_folds,
    muon_calibration,
    nano_compat,
    response_table,
)
from wremnants.production.datasets.dataset_tools import getDatasets
from wremnants.production.histmaker_tools import write_analysis_output
from wums import logging

logger = logging.setup_logger(__file__, args.verbose, args.noColorLogger)
data_dir = common.data_dir

datasets = getDatasets(
    maxFiles=args.maxFiles,
    filt=args.filterProcs,
    excl=args.excludeProcs,
    nanoVersion=args.nanoVersion,
    base_path=args.dataPath,
    era=args.era,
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
    args, era=args.era
)
bias_helper = muon_calibration.make_muon_bias_helpers(args)
assert (
    bias_helper is None
), "the brute-force variation assumes no bias correction after the smearing"
smearing_helper, res_helper_onnx = muon_calibration.make_muon_smearing_helpers(
    scale_var_method="onnxReweight"
)
_, res_helper_splines = muon_calibration.make_muon_smearing_helpers(
    scale_var_method="smearingWeightsSplines"
)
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


def resolution_tables(
    filenamedata=f"{data_dir}/calibration/resolutionDATA_LBL_JZ_deltaphim_Apr3.root",
    filenamemc=f"{data_dir}/calibration/resolutionMC_LBL_JZ_deltaphim_Apr3.root",
):
    """Same parameters and eigenvariations as muon_calibration.make_muon_smearing_helpers (defaults).
    Returns eta edges, data and MC parameters [neta, (a, c, b, d)] and varied data parameters [neta, 4, nvar].
    """

    def load_res(fn):
        f = ROOT.TFile.Open(fn)
        h = {
            k: narf.root_to_hist(f.Get(k), axis_names=["res_eta"])
            for k in ("a", "c", "b", "d")
        }
        cov = narf.root_to_hist(f.Get("covariance_matrix"))
        f.Close()
        return h, cov

    hd, covd = load_res(filenamedata)
    hm, covm = load_res(filenamemc)
    edges = hd["a"].axes["res_eta"].edges
    pdata = np.stack([hd[k].values() for k in ("a", "c", "b", "d")], axis=-1)
    pmc = np.stack([hm[k].values() for k in ("a", "c", "b", "d")], axis=-1)
    neta = len(edges) - 1
    dcov = covd.values() + covm.values()
    e, v = np.linalg.eigh(dcov)
    dparms = np.reshape(np.sqrt(e[None, :]) * v, (neta, 3, -1))  # reduced order a, b, c
    nvar = dparms.shape[-1]
    pvar = np.repeat(pdata[..., None], nvar, axis=-1)
    pvar[:, 0] += dparms[:, 0]
    pvar[:, 2] += dparms[:, 1]
    pvar[:, 1] += dparms[:, 2]
    return edges, pdata, pmc, pvar


edges, pdata, pmc, pvar = resolution_tables()
assert pvar.shape[-1] == NVAR

ROOT.gInterpreter.Declare(r"""
namespace bfres {
std::vector<double> edges, pdata, pmc, pvar;
int neta = 0, nvar = 0;
void set(const std::vector<double> &e, const std::vector<double> &d, const std::vector<double> &m,
         const std::vector<double> &v, int nv) {
  edges = e; pdata = d; pmc = m; pvar = v; neta = e.size() - 1; nvar = nv;
}
inline int ieta(double eta) {
  int i = int(std::upper_bound(edges.begin(), edges.end(), eta) - edges.begin()) - 1;
  return std::clamp(i, 0, neta - 1);
}
inline double s2(double a, double c, double b, double d, double pt) { return a + c * pt * pt + b / (1. + d / pt / pt); }
inline double s2p(const std::vector<double> &p, int i, double pt) {
  return s2(p[4 * i], p[4 * i + 1], p[4 * i + 2], p[4 * i + 3], pt);
}
inline double s2var(int i, int k, double pt) {
  auto P = [&](int ip) { return pvar[(4 * i + ip) * nvar + k]; };
  return s2(P(0), P(1), P(2), P(3), pt);
}
// mll for every variation k after re-smearing both muons (-1 if the varied event fails the cuts)
ROOT::VecOps::RVec<double> mll_var(double lam, const ROOT::VecOps::RVec<float> &rawpt,
                                   const ROOT::VecOps::RVec<float> &smpt, const ROOT::VecOps::RVec<float> &corrpt,
                                   const ROOT::VecOps::RVec<float> &eta, double mll, double ptlo, double pthi,
                                   double mlo, double mhi) {
  ROOT::VecOps::RVec<double> res(nvar, -1.);
  const std::size_t n = rawpt.size();
  std::array<double, 2> eps{}, sig2{}, kraw{}, ks{};
  std::array<int, 2> ie{};
  for (std::size_t j = 0; j < n; ++j) {
    ie[j] = ieta(eta[j]);
    kraw[j] = 1. / rawpt[j];
    ks[j] = 1. / smpt[j];
    sig2[j] = s2p(pdata, ie[j], rawpt[j]) - s2p(pmc, ie[j], rawpt[j]);
    eps[j] = sig2[j] > 0. ? (ks[j] / kraw[j] - 1.) / std::sqrt(sig2[j]) : 0.;
  }
  for (int k = 0; k < nvar; ++k) {
    double scale = 1.;  // mll'^2 / mll^2 = prod pt'/pt
    bool pass = true;
    for (std::size_t j = 0; j < n; ++j) {
      double ptv = corrpt[j];
      if (sig2[j] > 0.) {
        const double dk = s2var(ie[j], k, rawpt[j]) - s2p(pdata, ie[j], rawpt[j]);
        const double s2v = std::max(sig2[j] + lam * dk, 0.);
        const double kv = kraw[j] * (1. + eps[j] * std::sqrt(s2v));
        ptv = corrpt[j] * ks[j] / kv;
      }
      scale *= ptv / corrpt[j];
      pass = pass && ptv > ptlo && ptv < pthi;
    }
    const double m = mll * std::sqrt(scale);
    if (pass && m > mlo && m < mhi) res[k] = m;
  }
  return res;
}
// per variation, the number of muons whose varied sigma^2 = sigma^2 + lam delta_k is negative (clipped at 0)
ROOT::VecOps::RVec<int> nclip(double lam, const ROOT::VecOps::RVec<float> &rawpt, const ROOT::VecOps::RVec<float> &eta) {
  ROOT::VecOps::RVec<int> res(nvar, 0);
  for (std::size_t j = 0; j < rawpt.size(); ++j) {
    const int i = ieta(eta[j]);
    const double s2n = s2p(pdata, i, rawpt[j]);
    const double sig2 = s2n - s2p(pmc, i, rawpt[j]);
    if (!(sig2 > 0.)) continue;
    for (int k = 0; k < nvar; ++k)
      if (sig2 + lam * (s2var(i, k, rawpt[j]) - s2n) < 0.) ++res[k];
  }
  return res;
}
// number of muons without nominal smearing (sigma^2 <= 0)
int nnosmear(const ROOT::VecOps::RVec<float> &rawpt, const ROOT::VecOps::RVec<float> &eta) {
  int n = 0;
  for (std::size_t j = 0; j < rawpt.size(); ++j) {
    const int i = ieta(eta[j]);
    if (!(s2p(pdata, i, rawpt[j]) - s2p(pmc, i, rawpt[j]) > 0.)) ++n;
  }
  return n;
}
}
""")
ROOT.bfres.set(
    ROOT.std.vector["double"](edges.tolist()),
    ROOT.std.vector["double"](pdata.ravel().tolist()),
    ROOT.std.vector["double"](pmc.ravel().tolist()),
    ROOT.std.vector["double"](pvar.ravel().tolist()),
    NVAR,
)

PTLO, PTHI, MLO, MHI = 26.0, 60.0, 60.0, 120.0
axis_etaAbsEta = hist.axis.Variable(
    [-2.4, -2.0, -1.6, -1.4, -1.2, -1.0, -0.6, 0.0, 0.6, 1.0, 1.2, 1.4, 1.6, 2.0, 2.4],
    name="etaAbsEta",
)
axis_mll = hist.axis.Variable(
    [
        60,
        70,
        75,
        78,
        80,
        82,
        84,
        85,
        86,
        87,
        88,
        89,
        90,
        91,
        92,
        93,
        94,
        95,
        96,
        97,
        98,
        100,
        102,
        105,
        110,
        120,
    ],
    name="mll",
)
axis_var = hist.axis.Integer(
    0, NVAR, name="smearing_variation", underflow=False, overflow=False
)


def build_graph(df, dataset):
    results = []
    df = nano_compat.define_nano_compat(df, args.nanoVersion)
    df = df.Define("weight", "std::copysign(1.0, genWeight)")
    weightsum = df.SumAndCount("weight")
    df = muon_calibration.define_corrected_muons(
        df,
        mc_calibration_helper,
        mc_jpsi_crctn_helper,
        args,
        dataset,
        smearing_helper,
        bias_helper,
    )
    # the column fed to the nominal smearing (see define_corrected_muons)
    cn = set(df.GetColumnNames())
    raw = (
        "Muon_jpsiCorrectedPt"
        if "Muon_jpsiCorrectedPt" in cn
        else ("Muon_lblPt" if "Muon_lblPt" in cn else "Muon_cvhPt")
    )
    logger.info(f"unsmeared pt column: {raw}")
    df = df.Define(
        "selMuons",
        "Muon_looseId && abs(Muon_dxybs) < 0.05 && Muon_correctedCharge != -99 && abs(Muon_correctedEta) < 2.4 "
        "&& Muon_isGlobal && Muon_highPurity && Muon_mediumId && Muon_pfRelIso04_all < 0.15 && Muon_correctedPt > 15",
    )
    df = df.Filter("Sum(selMuons) == 2")
    df = muon_calibration.define_genFiltered_recoMuonSel(df, "selMuons", True)
    gf = muon_calibration.getColName_genFiltered_recoMuonSel("selMuons", True)
    df = df.Filter(f"Sum({gf}) == 2")
    df = df.Define("selPt", f"ROOT::VecOps::RVec<float>(Muon_correctedPt[{gf}])")
    df = df.Define("selEta", f"ROOT::VecOps::RVec<float>(Muon_correctedEta[{gf}])")
    df = df.Define("selCharge", f"Muon_correctedCharge[{gf}]")
    df = df.Filter("selCharge[0] * selCharge[1] < 0")
    df = df.Define("selRawPt", f"ROOT::VecOps::RVec<float>({raw}[{gf}])")
    df = df.Define("selSmPt", f"ROOT::VecOps::RVec<float>(Muon_smearedPt[{gf}])")
    df = df.Define(
        "mll",
        f"auto phi = Muon_correctedPhi[{gf}]; ROOT::Math::PtEtaPhiMVector a(selPt[0], selEta[0], phi[0], 0.105658), "
        "b(selPt[1], selEta[1], phi[1], 0.105658); return (a + b).mass();",
    )
    df = df.Filter("mll > 50 && mll < 130")
    # eta of the muon with the larger |eta|, as etaAbsEta in mz_dilepton
    df = df.Define(
        "etaAbsEta",
        "std::fabs(selEta[0]) > std::fabs(selEta[1]) ? selEta[0] : selEta[1]",
    )
    df = df.Define(
        "varIdx",
        f"ROOT::VecOps::RVec<int> r({NVAR}); for (int i = 0; i < {NVAR}; ++i) r[i] = i; return r;",
    )
    df = df.Define(
        "fold", f"wrem::mc_stat_fold(run, luminosityBlock, event, {args.nFolds}, 0)"
    )
    axis_fold = mcstat_folds.make_mc_stat_fold_axis(args.nFolds)
    lambdas = (
        args.bruteLambdas if args.bruteLambdas is not None else [1.0, args.lambdaLarge]
    )
    df = df.DefinePerSample("unitw", "1.0")
    axis_nclip = hist.axis.Integer(0, 3, name="nclip", underflow=False, overflow=False)
    df = df.Define("nnosmear", "bfres::nnosmear(selRawPt, selEta)")
    results.append(
        df.HistoBoost(
            "nosmear",
            [hist.axis.Integer(0, 3, name="nnosmear", underflow=False, overflow=False)],
            ["nnosmear", "unitw"],
        )
    )
    for lam in lambdas:
        name = (
            "res_brute"
            if lam == 1.0
            else f"res_brute_lam{abs(lam):g}{'m' if lam < 0 else ''}"
        )
        cname = name.replace("res_brute", "clip") if lam != 1.0 else "clip_lam1"
        df = df.Define(f"nclip_{name}", f"bfres::nclip({lam}, selRawPt, selEta)")
        results.append(
            df.HistoBoost(
                cname,
                [axis_var, axis_nclip],
                ["varIdx", f"nclip_{name}", "unitw"],
            )
        )
        df = df.Define(
            f"mll_{name}",
            f"bfres::mll_var({lam}, selRawPt, selSmPt, selPt, selEta, mll, {PTLO}, {PTHI}, {MLO}, {MHI})",
        )
        results.append(
            df.HistoBoost(
                name,
                [axis_etaAbsEta, axis_mll, axis_var],
                ["etaAbsEta", f"mll_{name}", "varIdx", "weight"],
            )
        )
        # the same per statistical fold, for the precision of the brute-force templates
        results.append(
            df.HistoBoost(
                f"{name}_folds",
                [axis_etaAbsEta, axis_mll, axis_var, axis_fold],
                ["etaAbsEta", f"mll_{name}", "varIdx", "fold", "weight"],
            )
        )

    dfn = df.Filter(
        f"selPt[0] > {PTLO} && selPt[0] < {PTHI} && selPt[1] > {PTLO} && selPt[1] < {PTHI} && mll > {MLO} && mll < {MHI}"
    )
    results.append(
        dfn.HistoBoost(
            "nominal", [axis_etaAbsEta, axis_mll], ["etaAbsEta", "mll", "weight"]
        )
    )
    results.append(
        dfn.HistoBoost(
            "nominal_folds",
            [axis_etaAbsEta, axis_mll, axis_fold],
            ["etaAbsEta", "mll", "fold", "weight"],
        )
    )
    dfn = muon_calibration.define_matched_gen_muons_kinematics(dfn, gf)
    dfn = muon_calibration.calculate_matched_gen_muon_kinematics(dfn, gf)
    dfn = muon_calibration.define_matched_reco_muon_kinematics(dfn, gf)
    kin = [
        f"{gf}_{v}"
        for v in ("recoPt", "recoEta", "recoCharge", "genPt", "genEta", "genCharge")
    ]
    dfn = dfn.Define(f"{gf}_response_weight", diff_weights_helper, kin)
    dfn = muon_calibration._define_muon_source_for_onnx_helper(dfn, gf)
    dfn = dfn.Define(
        "w_onnx",
        res_helper_onnx,
        [
            f"{gf}_{v}"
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
        + ["weight"],
    )
    dfn = dfn.Define(
        "w_splines",
        res_helper_splines,
        [f"{gf}_recoPt", f"{gf}_recoEta", f"{gf}_response_weight", "weight"],
    )
    for tag, (exact, th) in table_helpers.items():
        if exact:
            dfn = dfn.Define(f"w_{tag}", th, [*kin, "weight"])
            continue
        dfn = dfn.Define(f"{gf}_rw_{tag}", th, kin)
        dfn = dfn.Define(
            f"w_{tag}",
            res_helper_splines,
            [f"{gf}_recoPt", f"{gf}_recoEta", f"{gf}_rw_{tag}", "weight"],
        )
    for m in ("onnx", "splines", *table_helpers):
        results.append(
            dfn.HistoBoost(
                f"res_{m}",
                [axis_etaAbsEta, axis_mll],
                ["etaAbsEta", "mll", f"w_{m}"],
                tensor_axes=res_helper_onnx.tensor_axes,
                storage=hist.storage.Double(),
            )
        )
        if args.foldWeights:
            results.append(
                dfn.HistoBoost(
                    f"res_{m}_folds",
                    [axis_etaAbsEta, axis_mll, axis_fold],
                    ["etaAbsEta", "mll", "fold", f"w_{m}"],
                    tensor_axes=res_helper_onnx.tensor_axes,
                    storage=hist.storage.Double(),
                )
            )
    return results, weightsum


resultdict = narf.build_and_run(datasets, build_graph)
write_analysis_output(resultdict, args.outname, args)
