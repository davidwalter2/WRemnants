"""Statistical noise of the muon resolution variation templates for different per-muon estimators.

The 72 Resolution_correction_smearing_variation templates are made with per-muon point weights
w = 1 + Delta g(q)/f(q) (SmearingUncertaintyHelperParametrized fed by the TFLite spline response
model), q = (q/p)_reco / (q/p)_gen and Delta the change of the relative sigma^2 of the curvature.
With a tabulated response (F, f, fp, g, Gv, see wremnants/production/response_table.py) the same
variation can be estimated with lower noise:
  bin-averaged  the point weight averaged over the response within the reco-pT bin b the muon is in,
                w = 1 + Delta [Gv(q_hi) - Gv(q_lo)] / [F(q_hi) - F(q_lo)], with
                q_lo = p_gen / (pT_hi cosh eta_reco), q_hi = p_gen / (pT_lo cosh eta_reco)
  folded        every muon adds its expected change w_event Delta(eta_reco, pT_b) [Gv(q_hi,b) - Gv(q_lo,b)]
                to every pT bin b of its eta and charge bin, wherever its reco pT landed
The folded nominal, w_event [F(q_hi,b) - F(q_lo,b)], is filled as well for the closure with the actual
nominal template.

Selection (W-like, no trigger, no scale factors, weight = sign(genWeight)): exactly one veto muon and
one good muon (medium ID, isolation), |eta| < 2.4, matched to a prompt generator muon; no mT cut and no
upper pT cut. The 26-56 GeV reco-pT window is applied only through the histogram range, so the folded
estimator sees the muons outside the window. All histograms (eta 48 x pT 30 x charge) carry an axis of
4 statistical folds (wrem::mc_stat_fold); the variation histograms store w_event (w_k - 1), i.e. the
change with respect to the nominal:
  nominal          nominal template
  res_tflite       point weights from the TFLite model (the existing implementation)
  res_table        point weights from the table (drop-in pair into the same helper)
  res_binavg       bin-averaged weights from the table
  res_folded       folded (tensor axes pT x variation)
  nominal_folded   folded nominal (tensor axis pT)

  python scripts/studies/resolution_folded_templates.py --filterProcs Wplusmunu_2016PostVFP \\
      Wminusmunu_2016PostVFP --responseTable TABLE.npz -j 128 -o OUTDIR
"""

from wremnants.utilities import common, parsing

analysis_label = common.analysis_label("mw_with_mu_eta_pt.py")
parser, initargs = parsing.common_parser(analysis_label)
parser.add_argument("--outname", default="resolution_folded.hdf5")
parser.add_argument(
    "--responseTable", required=True, help="response table .npz (format version 1)"
)
parser.add_argument("--nFolds", type=int, default=4, help="number of statistical folds")
parser.add_argument(
    "--minRecoPt", type=float, default=15.0, help="reco-pT floor of the muon selection"
)
args = parser.parse_args()

import hist
import numpy as np
import ROOT

import narf
from wremnants.production import (
    mcstat_folds,
    muon_calibration,
    muon_selections,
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
    oneMCfileEveryN=args.oneMCfileEveryN,
)
logger.info(
    f"datasets: {[d.name for d in datasets]}, files: {[len(d.filepaths) for d in datasets]}"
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
smearing_helper, res_helper = muon_calibration.make_muon_smearing_helpers(
    scale_var_method="smearingWeightsSplines"
)
NVAR = res_helper.tensor_axes[0].size
table_helper = response_table.make_response_table_helper(args.responseTable)
isoBranch = muon_selections.getIsoBranch(args.isolationDefinition)


def resolution_tables(
    filenamedata=f"{data_dir}/calibration/resolutionDATA_LBL_JZ_deltaphim_Apr3.root",
    filenamemc=f"{data_dir}/calibration/resolutionMC_LBL_JZ_deltaphim_Apr3.root",
):
    """Same parameters and eigenvariations as muon_calibration.make_muon_smearing_helpers (defaults).
    Returns eta edges, data parameters [neta, (a, c, b, d)] and varied data parameters [neta, 4, nvar].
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
    _, covm = load_res(filenamemc)
    edges = hd["a"].axes["res_eta"].edges
    pdata = np.stack([hd[k].values() for k in ("a", "c", "b", "d")], axis=-1)
    neta = len(edges) - 1
    e, v = np.linalg.eigh(covd.values() + covm.values())
    dparms = np.reshape(np.sqrt(e[None, :]) * v, (neta, 3, -1))  # reduced order a, b, c
    nvar = dparms.shape[-1]
    pvar = np.repeat(pdata[..., None], nvar, axis=-1)
    pvar[:, 0] += dparms[:, 0]
    pvar[:, 2] += dparms[:, 1]
    pvar[:, 1] += dparms[:, 2]
    return edges, pdata, pvar


res_edges, res_pdata, res_pvar = resolution_tables()
assert res_pvar.shape[-1] == NVAR

axis_eta = hist.axis.Regular(48, -2.4, 2.4, name="eta")
axis_pt = hist.axis.Regular(30, 26.0, 56.0, name="pt")
axis_charge = hist.axis.Regular(
    2, -2.0, 2.0, underflow=False, overflow=False, name="charge"
)
axis_fold = mcstat_folds.make_mc_stat_fold_axis(args.nFolds)
axis_var = hist.axis.Integer(
    0, NVAR, name="smearing_variation", underflow=False, overflow=False
)
# the pT axis as a tensor axis of the folded histograms (no flow bins)
axis_pt_tensor = hist.axis.Regular(
    30, 26.0, 56.0, underflow=False, overflow=False, name="pt"
)
NPT = axis_pt.size

ROOT.gInterpreter.Declare(rf"""
namespace rfold {{
using var_t = Eigen::TensorFixedSize<double, Eigen::Sizes<{NVAR}>>;
using folded_t = Eigen::TensorFixedSize<double, Eigen::Sizes<{NPT}, {NVAR}>>;
using nominal_t = Eigen::TensorFixedSize<double, Eigen::Sizes<{NPT}>>;
constexpr std::size_t nvar = {NVAR};
constexpr std::size_t npt = {NPT};

// resolution parameters (data nominal and eigenvariations) as in SmearingUncertaintyHelperParametrized
std::vector<double> edges, pdata, pvar, ptedges;
std::shared_ptr<const wrem::ResponseTableHelper> table;

void init(const wrem::ResponseTableHelper &t, const std::vector<double> &e, const std::vector<double> &d,
          const std::vector<double> &v, const std::vector<double> &pe) {{
  table = std::make_shared<const wrem::ResponseTableHelper>(t);
  edges = e; pdata = d; pvar = v; ptedges = pe;
}}
inline int ieta(double eta) {{
  const int neta = edges.size() - 1;
  const int i = int(std::upper_bound(edges.begin(), edges.end(), eta) - edges.begin()) - 1;
  return std::clamp(i, 0, neta - 1);
}}
inline double s2(double a, double c, double b, double d, double pt) {{ return a + c * pt * pt + b / (1. + d / pt / pt); }}
// Delta_k(eta, pt) = sigma^2_var,k - sigma^2_data,nominal (relative, curvature)
inline double delta(int i, std::size_t k, double pt) {{
  auto P = [&](int ip) {{ return pvar[(4 * i + ip) * nvar + k]; }};
  return s2(P(0), P(1), P(2), P(3), pt) - s2(pdata[4 * i], pdata[4 * i + 1], pdata[4 * i + 2], pdata[4 * i + 3], pt);
}}
// q range [q_lo, q_hi] of the reco-pT bin b for a muon with the given gen kinematics and reco eta
inline std::pair<double, double> qrange(std::size_t b, double genPt, double genEta, double recEta) {{
  const double pgen = genPt * std::cosh(genEta);
  const double c = std::cosh(recEta);
  return std::make_pair(pgen / (ptedges[b + 1] * c), pgen / (ptedges[b] * c));
}}

// bin-averaged weights for the bin the muon is in, as w_event (w_k - 1); zero outside the pT range
var_t binavg(double recPt, double recEta, int recCharge, double genPt, double genEta, int genCharge, double weight) {{
  var_t res;
  res.setZero();
  if (recCharge != genCharge || !(recPt >= ptedges.front() && recPt < ptedges.back())) return res;
  const std::size_t b = std::size_t(std::upper_bound(ptedges.begin(), ptedges.end(), recPt) - ptedges.begin()) - 1;
  const auto qr = qrange(b, genPt, genEta, recEta);
  const auto p = table->binprob(0, genPt, genEta, genCharge, qr.first, qr.second);
  if (!(p.first > 0.)) return res;
  const double r = p.second / p.first;
  const int ie = ieta(recEta);
  for (std::size_t k = 0; k < nvar; ++k) {{
    const double w = std::clamp(1. + delta(ie, k, recPt) * r, -10., 10.);
    res(k) = weight * (w - 1.);
  }}
  return res;
}}

// folded: expected change of every pT bin, w_event Delta_k(eta_reco, pT centre) [Gv(hi) - Gv(lo)]
folded_t folded(double recEta, int recCharge, double genPt, double genEta, int genCharge, double weight) {{
  folded_t res;
  res.setZero();
  if (recCharge != genCharge) return res;
  const int ie = ieta(recEta);
  for (std::size_t b = 0; b < npt; ++b) {{
    const auto qr = qrange(b, genPt, genEta, recEta);
    const double dG = table->binprob(0, genPt, genEta, genCharge, qr.first, qr.second).second;
    const double ptc = 0.5 * (ptedges[b] + ptedges[b + 1]);
    for (std::size_t k = 0; k < nvar; ++k) res(b, k) = weight * delta(ie, k, ptc) * dG;
  }}
  return res;
}}

// folded nominal: w_event [F(hi) - F(lo)] for every pT bin
nominal_t folded_nominal(double recEta, int recCharge, double genPt, double genEta, int genCharge, double weight) {{
  nominal_t res;
  res.setZero();
  if (recCharge != genCharge) return res;
  for (std::size_t b = 0; b < npt; ++b) {{
    const auto qr = qrange(b, genPt, genEta, recEta);
    res(b) = weight * table->binprob(0, genPt, genEta, genCharge, qr.first, qr.second).first;
  }}
  return res;
}}

// change w.r.t. the nominal of a product-weight tensor
inline var_t minus_nominal(const var_t &w, double weight) {{
  var_t res = w - w.constant(weight);
  return res;
}}
}}
""")
ROOT.rfold.init(
    table_helper,
    ROOT.std.vector["double"](res_edges.tolist()),
    ROOT.std.vector["double"](res_pdata.ravel().tolist()),
    ROOT.std.vector["double"](res_pvar.ravel().tolist()),
    ROOT.std.vector["double"](axis_pt.edges.tolist()),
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
        None,
    )
    df = muon_selections.select_veto_muons(
        df,
        nMuons=1,
        ptCut=args.vetoRecoPt,
        etaCut=args.vetoRecoEta,
        staPtCut=args.vetoRecoStaPt,
        dxybsCut=args.dxybsVeto if args.dxybsVeto > 0 else args.dxybs,
    )
    df = muon_selections.select_good_muons(
        df,
        args.minRecoPt,
        1e5,
        dataset.group,
        nMuons=1,
        use_trackerMuons=args.trackerMuons,
        use_isolation=True,
        isoBranch=isoBranch,
        isoThreshold=args.isolationThreshold,
        dxybsCut=args.dxybs,
    )
    df = muon_calibration.define_corrected_reco_muon_kinematics(df)
    df = muon_selections.select_standalone_muons(
        df, dataset, args.trackerMuons, "goodMuons"
    )
    df = muon_calibration.define_genFiltered_recoMuonSel(df, "goodMuons", True)
    gf = muon_calibration.getColName_genFiltered_recoMuonSel("goodMuons", True)
    df = df.Filter(f"Sum({gf}) == 1")
    df = muon_calibration.define_matched_gen_muons_kinematics(df, gf)
    df = muon_calibration.calculate_matched_gen_muon_kinematics(df, gf)
    df = muon_calibration.define_matched_reco_muon_kinematics(df, gf)
    for v, t in (("recoPt", "double"), ("recoEta", "double"), ("recoCharge", "int")):
        df = df.Define(f"mu_{v}", f"{t}({gf}_{v}[0])")
    for v, t in (("genPt", "double"), ("genEta", "double"), ("genCharge", "int")):
        df = df.Define(f"mu_{v}", f"{t}({gf}_{v}[0])")
    df = df.Define(
        common.mc_stat_fold_axis_name,
        f"wrem::mc_stat_fold(run, luminosityBlock, event, {args.nFolds}, 0)",
    )
    fold = common.mc_stat_fold_axis_name

    kin = [
        f"{gf}_{v}"
        for v in ("recoPt", "recoEta", "recoCharge", "genPt", "genEta", "genCharge")
    ]
    gen = ["mu_genPt", "mu_genEta", "mu_genCharge", "weight"]
    # (i) existing TFLite point weights, (ii) table point weights through the same helper
    df = df.Define("rw_tflite", diff_weights_helper, kin)
    df = df.Define("rw_table", table_helper, kin)
    for m in ("tflite", "table"):
        df = df.Define(
            f"w_{m}", res_helper, [f"{gf}_recoPt", f"{gf}_recoEta", f"rw_{m}", "weight"]
        )
        df = df.Define(f"d_{m}", f"rfold::minus_nominal(w_{m}, weight)")
    # (iii) bin-averaged, (iv) folded and the folded nominal
    df = df.Define(
        "d_binavg",
        f"rfold::binavg(mu_recoPt, mu_recoEta, mu_recoCharge, {', '.join(gen)})",
    )
    df = df.Define(
        "d_folded", f"rfold::folded(mu_recoEta, mu_recoCharge, {', '.join(gen)})"
    )
    df = df.Define(
        "n_folded",
        f"rfold::folded_nominal(mu_recoEta, mu_recoCharge, {', '.join(gen)})",
    )

    axes = [axis_eta, axis_pt, axis_charge, axis_fold]
    cols = ["mu_recoEta", "mu_recoPt", "mu_recoCharge", fold]
    results.append(df.HistoBoost("nominal", axes, [*cols, "weight"]))
    for m in ("tflite", "table", "binavg"):
        results.append(
            df.HistoBoost(
                f"res_{m}",
                axes,
                [*cols, f"d_{m}"],
                tensor_axes=[axis_var],
                storage=hist.storage.Double(),
            )
        )
    axes_f = [axis_eta, axis_charge, axis_fold]
    cols_f = ["mu_recoEta", "mu_recoCharge", fold]
    results.append(
        df.HistoBoost(
            "res_folded",
            axes_f,
            [*cols_f, "d_folded"],
            tensor_axes=[axis_pt_tensor, axis_var],
            storage=hist.storage.Double(),
        )
    )
    results.append(
        df.HistoBoost(
            "nominal_folded",
            axes_f,
            [*cols_f, "n_folded"],
            tensor_axes=[axis_pt_tensor],
            storage=hist.storage.Double(),
        )
    )
    # selected muons by reco-pT category (below, inside and above the window)
    results.append(
        df.HistoBoost(
            "count_recoPt",
            [hist.axis.Variable([0, 26, 56, 1e5], name="recoPt")],
            ["mu_recoPt", "weight"],
        )
    )
    return results, weightsum


resultdict = narf.build_and_run(datasets, build_graph)
write_analysis_output(resultdict, args.outname, args)
