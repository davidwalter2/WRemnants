from copy import copy

import hist
import numpy as np

from wremnants.postprocessing import histselections
from wremnants.postprocessing.datagroups.datagroup import Datagroup_member
from wremnants.production.muon_efficiencies_insitu import (
    insitu_n_coeff_pt,
    insitu_n_coeff_ut,
    insitu_parameter_labels,
    insitu_step_group,
    insitu_unit,
)
from wremnants.utilities import common, theory_utils
from wums import boostHistHelpers as hh
from wums import logging

logger = logging.child_logger(__name__)


def scale_remainder(hpart, hnom, scale):
    """The nominal with everything that is not in hpart (e.g. the nonprompt pairs,
    for hpart the prompt ones) scaled."""
    return hh.addHists(hnom, hpart, scale1=scale, scale2=1 - scale)


def add_muon_insitu_efficiency_systs(datagroups, inputBaseName, passSystToFakes=True):
    """Declare the in-situ muon efficiency Chebyshev coefficients as
    unconstrained nuisances (not NOIs).

    The histmaker writes a syst histogram ``<inputBaseName>_muonInsituEff`` per
    category whose last axis ``insituEffParm`` enumerates the (step, eta,
    [charge], coeff) coefficients (flat Integer axis). We relabel it to a
    StrCategory of the coefficient names so each of the bins becomes one
    independent nuisance. The names are channel independent on purpose, so
    rabbit pools identically-named nuisances across the 4 category channels —
    this realises the cross-category in-situ constraint.

    The stored response is that of a tiny numerical step delta; it is scaled such
    that one unit of the nuisance is insitu_unit in the coefficient.
    """
    delta = datagroups.args_from_metadata("insituConfig")["delta"]
    histname = common.hist_name(inputBaseName, syst="muonInsituEff")

    def relabel(h):
        # n_eta follows the histmaker --eta binning:
        # NSF = n_eta*(2*kPt + 2*kPt*kUt + kPt*kUt) = n_eta * kPt * (2 + 3*kUt)
        n_sf = h.axes["insituEffParm"].size
        denom = insitu_n_coeff_pt * (2 + 3 * insitu_n_coeff_ut)
        n_eta, rem = divmod(n_sf, denom)
        assert rem == 0, (
            f"insituEffParm size {n_sf} not divisible by " f"kPt*(2+3*kUt)={denom}"
        )
        labels = insitu_parameter_labels(
            n_eta=n_eta,
            n_coeff_pt=insitu_n_coeff_pt,
            n_coeff_ut=insitu_n_coeff_ut,
        )
        assert len(labels) == n_sf, (len(labels), n_sf)
        axes = [
            (
                hist.axis.StrCategory(labels, name="insituEffParm")
                if ax.name == "insituEffParm"
                else ax
            )
            for ax in h.axes
        ]
        hnew = hist.Hist(*axes, storage=h.storage_type())
        # insituEffParm is the last axis; Integer (no flow) -> StrCategory adds
        # one (empty) overflow bin, so copy into the in-range slice
        hnew.view(flow=True)[..., : len(labels)] = h.view(flow=True)
        return hnew

    datagroups.addSystematic(
        histname=histname,
        name="muonInsituEff",
        baseName="",  # nuisance names come straight from the StrCategory labels
        processes=None,  # all MC processes (incl. unfolding-split signal bins)
        noi=False,
        noConstraint=True,
        mirror=True,
        scale=insitu_unit / delta,
        systAxes=["insituEffParm"],
        passToFakes=passSystToFakes,
        groups=[
            "muonInsituEff",
            "experiment",
            "expNoLumi",
            "expNoCalib",
        ],
        splitGroup={g: f".*{g}.*" for g in insitu_step_group.values()},
        preOp=relabel,
    )


def decorrelateByAxis(
    hvar,
    hnom,
    axisToDecorrName,
    newDecorrAxisName=None,
    axlim=[],
    rebin=[],
    absval=False,
):
    return decorrelateByAxes(
        hvar,
        hnom,
        axesToDecorrNames=[axisToDecorrName],
        newDecorrAxesNames=[newDecorrAxisName],
        axlim=[axlim],
        rebin=[rebin],
        absval=[absval],
    )


def decorrelateByAxes(
    hvar, hnom, axesToDecorrNames, newDecorrAxesNames=[], axlim=[], rebin=[], absval=[]
):

    commonMessage = f"Requested to decorrelate uncertainty in histogram {hvar.name} by {axesToDecorrNames} axes"
    if any(a not in hvar.axes.name for a in axesToDecorrNames):
        raise ValueError(
            f"{commonMessage}, but available axes for histogram are {hvar.axes.name}"
        )

    if len(newDecorrAxesNames) == 0:
        newDecorrAxesNames = [f"{n}_decorr" for n in axesToDecorrNames]
    elif len(axesToDecorrNames) != len(newDecorrAxesNames):
        raise ValueError(
            f"If newDecorrAxisName are specified, they must have the same length than axisToDecorrName, but they are {newDecorrAxesNames} and {axesToDecorrNames}."
        )

    # subtract nominal hist to get variation only
    hvar = hh.addHists(hvar, hnom, scale2=-1)
    # expand edges for variations on diagonal elements
    hvar = hh.expand_hist_by_duplicate_axes(
        hvar, axesToDecorrNames, newDecorrAxesNames, put_trailing=True
    )
    # rebin duplicated axes
    if len(axlim) or len(rebin):
        hvar = hh.rebinHistMultiAx(
            hvar, newDecorrAxesNames, rebin, axlim[::2], axlim[1::2]
        )

    for ax, absval in zip(newDecorrAxesNames, absval):
        if absval:
            logger.info(f"Taking the absolute value of axis '{ax}'")
            hvar = hh.makeAbsHist(hvar, ax, rename=False)
    # add back nominal histogram while broadcasting
    hvar = hh.addHists(hvar, hnom)

    # if there is a mirror axis, put it at the end, since CardTool.py requires it like that
    if (
        "mirror" in hvar.axes.name
        and hvar.axes.name.index("mirror") != len(hvar.shape) - 1
    ):
        sortedAxes = [n for n in hvar.axes.name if n != "mirror"]
        sortedAxes.append("mirror")
        hvar = hvar.project(*sortedAxes)

    return hvar


def correct_bw_xsec(h, h_ref):
    """
    Normalize the Breit-Wigner mass variation histograms
    to the cross section from the MiNNLO mass variation histograms.
    Assumes that the histograms have been filled with the same mass variations, in the same order.
    """

    if "massShift" in h.axes.name:
        var = "massShift"
    elif "width" in h.axes.name:
        var = "width"

    h_axis_labels = [n for n in h.axes[var]]
    h_ref_axis_labels = [n for n in h_ref.axes[var]]
    if (
        len(h_axis_labels) != len(h_ref_axis_labels)
        or h_axis_labels != h_ref_axis_labels
    ):
        logger.warning(
            f"Breit-Wigner variations do not match MiNNLO variations: {h_axis_labels} vs {h_ref_axis_labels}."
            "Cannot apply correction."
        )
        return h

    h_corr = hh.divideHists(h_ref.project(var), h.project(var))
    h = hh.multiplyHists(h, h_corr)

    return h


def add_mass_diff_variations(
    datagroups,
    mass_diff_var,
    name,
    processes,
    constrain=False,
    suffix="",
    label="W",
    passSystToFakes=True,
):
    mass_diff_args = dict(
        histname=name,
        name=f"massDiff{suffix}{label}",
        processes=processes,
        group=f"massDiff{label}",
        systNameReplace=[("Shift", f"Diff{suffix}")],
        skipEntries=theory_utils.massWeightNames(proc=label, exclude=50),
        noi=not constrain,
        noConstraint=not constrain,
        mirror=False,
        systAxes=["massShift"],
        passToFakes=passSystToFakes,
    )
    # mass difference by swapping the +50MeV with the -50MeV variations for half of the bins
    args = ["massShift", f"massShift{label}50MeVUp", f"massShift{label}50MeVDown"]
    if mass_diff_var in ["charge", "utAngleSign"]:
        datagroups.addSystematic(
            **mass_diff_args,
            # # on gen level based on the sample, only possible for mW
            # preOpMap={m.name: (lambda h, swap=swap_bins: swap(h, "massShift", f"massShift{label}50MeVUp", f"massShift{label}50MeVDown"))
            #     for p in processes for g in datagroups.procGroups[p] for m in datagroups.groups[g].members if "minus" in m.name},
            # on reco level based on reco charge
            preOp=lambda h: hh.swap_histogram_bins(h, *args, mass_diff_var, 0),
        )

    elif mass_diff_var == "cosThetaStarll":
        datagroups.addSystematic(
            **mass_diff_args,
            preOp=lambda h: hh.swap_histogram_bins(
                h, *args, "cosThetaStarll", hist.tag.Slicer()[0 : complex(0, 0) :]
            ),
        )
    elif mass_diff_var == "eta-sign":
        datagroups.addSystematic(
            **mass_diff_args,
            preOp=lambda h: hh.swap_histogram_bins(
                h, *args, "eta", hist.tag.Slicer()[0 : complex(0, 0) :]
            ),
        )
    elif mass_diff_var == "eta-range":
        datagroups.addSystematic(
            **mass_diff_args,
            preOp=lambda h: hh.swap_histogram_bins(
                h, *args, "eta", hist.tag.Slicer()[complex(0, -0.9) : complex(0, 0.9) :]
            ),
        )
    elif mass_diff_var.startswith("etaRegion"):
        # 3 bins, use 3 unconstrained parameters: mass; mass0 - mass2; mass0 + mass2 - mass1
        mass_diff_args["name"] = f"massDiff1{suffix}{label}"
        mass_diff_args["systNameReplace"] = [("Shift", f"Diff1{suffix}")]
        datagroups.addSystematic(
            **mass_diff_args,
            preOp=lambda h: hh.swap_histogram_bins(
                hh.swap_histogram_bins(h, *args, mass_diff_var, 2),  # invert for mass2
                *args,
                mass_diff_var,
                1,
                axis1_replace=f"massShift{label}0MeV",
            ),  # set mass1 to nominal
        )
        mass_diff_args["name"] = f"massDiff2{suffix}{label}"
        mass_diff_args["systNameReplace"] = [("Shift", f"Diff2{suffix}")]
        datagroups.addSystematic(
            **mass_diff_args,
            preOp=lambda h: hh.swap_histogram_bins(h, *args, mass_diff_var, 1),
        )


def add_width_diff_variations(
    datagroups,
    width_diff_var,
    name,
    processes,
    constrain=False,
    suffix="",
    label="W",
    passSystToFakes=True,
):
    width_diff_args = dict(
        histname=name,
        name=f"widthDiff{suffix}{label}",
        processes=processes,
        group=f"widthDiff{label}",
        systNameReplace=[(f"width{label}", f"width{label}Diff{suffix}")],
        skipEntries=theory_utils.widthWeightNames(
            proc=label, exclude=(2.09053, 2.09173)
        ),  # use 0.6 MeV variation, it is the only symmetric one we have
        noi=not constrain,
        noConstraint=not constrain,
        mirror=False,
        systAxes=["width"],
        passToFakes=passSystToFakes,
    )
    # width difference by swapping the +0.6 MeV with the -0.6 MeV variations for half of the bins
    args = ["width", f"width{label}0p6MeVUp", f"width{label}0p6MeVDown"]
    if width_diff_var in ["charge", "utAngleSign"]:
        datagroups.addSystematic(
            **width_diff_args,
            preOp=lambda h: hh.swap_histogram_bins(h, *args, width_diff_var, 0),
        )

    elif width_diff_var == "eta-sign":
        datagroups.addSystematic(
            **width_diff_args,
            preOp=lambda h: hh.swap_histogram_bins(
                h, *args, "eta", hist.tag.Slicer()[0 : complex(0, 0) :]
            ),
        )

    elif width_diff_var == "eta-range":
        datagroups.addSystematic(
            **width_diff_args,
            preOp=lambda h: hh.swap_histogram_bins(
                h, *args, "eta", hist.tag.Slicer()[complex(0, -0.9) : complex(0, 0.9) :]
            ),
        )


def add_V_mass_uncertainty(
    datagroups,
    processes,
    args,
    passSystToFakes=True,
    label="W",
    massVariation=100,
    constrainMass=False,
    decorwidth=False,
):

    # This function is supposed to deal with the case where the mass is the fit NOI.
    # If this is the mW fit, then the nuisance parameter controlling the uncertainty
    # in mZ has to be defined elsewhere

    massWeightName = (
        f"massWeight_widthdecor{label}" if decorwidth else f"massWeight{label}"
    )
    mass_info = dict(
        processes=processes,
        group=f"massShift",
        noi=not constrainMass,
        skipEntries=theory_utils.massWeightNames(proc=label, exclude=massVariation),
        mirror=False,
        noConstraint=not constrainMass,
        systAxes=["massShift"],
        passToFakes=passSystToFakes,
    )

    if args.breitwignerWMassWeights and label == "W":
        preOpMap = {}
        for group in ["Wmunu", "Wtaunu"]:
            if not datagroups.hasProcess(group):
                continue
            for member in datagroups.processMembers(group):
                h_ref = datagroups.readHist(
                    datagroups.nominalName, member, massWeightName
                )
                preOpMap[member.name] = lambda h, h_ref=h_ref: correct_bw_xsec(h, h_ref)

        datagroups.addSystematic(
            histname=f"breitwigner_{massWeightName}",
            name=f"massWeight{label}",
            preOpMap=preOpMap,
            **mass_info,
        )
    else:
        if len(args.fitMassDecorr) == 0:
            datagroups.addSystematic(
                massWeightName,
                **mass_info,
            )
        else:
            suffix = "".join([a.capitalize() for a in args.fitMassDecorr])
            new_names = [f"{a}_decorr" for a in args.fitMassDecorr]
            datagroups.addSystematic(
                histname=massWeightName,
                processes=processes,
                name=f"massDecorr{suffix}{label}",
                group=f"massDecorr{label}",
                # systNameReplace=[("Shift",f"Diff{suffix}")],
                skipEntries=[
                    (x, *[-1] * len(args.fitMassDecorr))
                    for x in theory_utils.massWeightNames(
                        proc=label, exclude=args.massVariation
                    )
                ],
                noi=not constrainMass,
                noConstraint=not constrainMass,
                mirror=False,
                systAxes=["massShift", *new_names],
                passToFakes=passSystToFakes,
                # isPoiHistDecorr is a special flag to deal with how the massShift variations are internally formed
                isPoiHistDecorr=len(args.fitMassDecorr),
                actionRequiresNomi=True,
                action=decorrelateByAxes,
                actionArgs=dict(
                    axesToDecorrNames=args.fitMassDecorr,
                    newDecorrAxesNames=new_names,
                    axlim=args.decorrAxlim,
                    rebin=args.decorrRebin,
                    absval=args.decorrAbsval,
                ),
            )

        if "massdiffW" in args.noi:
            suffix = "".join([a.capitalize() for a in args.massDiffWVar.split("-")])
            add_mass_diff_variations(
                datagroups,
                args.massDiffWVar,
                name=massWeightName,
                processes=processes,
                constrain=constrainMass,
                suffix=suffix,
                label=label,
                passSystToFakes=passSystToFakes,
            )

        elif "massdiffZ" in args.noi:
            suffix = "".join([a.capitalize() for a in args.massDiffZVar.split("-")])
            add_mass_diff_variations(
                datagroups,
                args.massDiffZVar,
                name=massWeightName,
                processes=processes,
                constrain=constrainMass,
                suffix=suffix,
                label=label,
                passSystToFakes=passSystToFakes,  # automatically False for Z
            )


def add_W_width_uncertainty(
    datagroups,
    processes,
    args,
    passSystToFakes=True,
    label="W",
):
    widthVarTag = ""
    if (
        args.widthVariationW[0] == args.widthVariationW[1]
        and args.widthVariationW[0] == "0.6"
    ):
        widthVarTag = "WidthW0p6MeV"
        width_info = dict(
            name=widthVarTag,
            skipEntries=theory_utils.widthWeightNames(
                proc="W", exclude=(2.09053, 2.09173)
            ),
            systNameReplace=[["2p09053GeV", "Down"], ["2p09173GeV", "Up"]],
        )
    else:
        widthLowValues = {
            "0.6": "2.09053",
            "6": "2.085",
            "48": "2.043",
        }
        widthHighValues = {
            "0.6": "2.09173",
            "36": "2.127",
        }
        widthVarDown = args.widthVariationW[0].replace(".", "p")
        widthVarUp = args.widthVariationW[1].replace(".", "p")
        widthVarTag = f"WidthWm{widthVarDown}p{widthVarUp}MeV"
        wlv = widthLowValues[args.widthVariationW[0]]
        whv = widthHighValues[args.widthVariationW[1]]
        wlvStr = wlv.replace(".", "p") + "GeV"
        whvStr = whv.replace(".", "p") + "GeV"
        width_info = dict(
            name=widthVarTag,
            skipEntries=theory_utils.widthWeightNames(
                proc="W", exclude=(float(wlv), float(whv))
            ),
            systNameReplace=[[wlvStr, "Down"], [whvStr, "Up"]],
        )

    width_info.update(
        dict(
            processes=processes,
            groups=["widthW", "theory"],
            mirror=False,
            noi="wwidth" in args.noi,
            noConstraint="wwidth" in args.noi,
            systAxes=["width"],
            passToFakes=passSystToFakes,
        )
    )
    widthWeightName = f"widthWeight{label}"
    if args.breitwignerWMassWeights:
        preOpMap = {}
        for group in ["Wmunu", "Wtaunu"]:
            if not datagroups.hasProcess(group):
                continue
            for member in datagroups.processMembers(group):
                h_ref = datagroups.readHist(
                    datagroups.nominalName, member, widthWeightName
                )
                preOpMap[member.name] = lambda h, h_ref=h_ref: correct_bw_xsec(h, h_ref)
        datagroups.addSystematic(
            histname=f"breitwigner_{widthWeightName}",
            preOpMap=preOpMap,
            **width_info,
        )
    else:
        if len(args.fitWidthDecorr) == 0:
            datagroups.addSystematic(
                widthWeightName,
                **width_info,
            )
        else:
            suffix = "".join([a.capitalize() for a in args.fitWidthDecorr])
            new_names = [f"{a}_decorr" for a in args.fitWidthDecorr]
            datagroups.addSystematic(
                histname=widthWeightName,
                processes=processes,
                name=f"widthDecorr{suffix}{label}",
                groups=[f"widthDecorr{label}", "theory"],
                skipEntries=[
                    (x, *[-1] * len(args.fitWidthDecorr))
                    for x in width_info["skipEntries"]
                ],
                noi="wwidth" in args.noi,
                noConstraint="wwidth" in args.noi,
                mirror=False,
                systAxes=["width", *new_names],
                systNameReplace=width_info["systNameReplace"],
                passToFakes=passSystToFakes,
                # isPoiHistDecorr is a special flag to deal with how the massShift variations are internally formed
                isPoiHistDecorr=len(args.fitWidthDecorr),
                actionRequiresNomi=True,
                action=decorrelateByAxes,
                actionArgs=dict(
                    axesToDecorrNames=args.fitWidthDecorr,
                    newDecorrAxesNames=new_names,
                    axlim=args.decorrAxlim,
                    rebin=args.decorrRebin,
                    absval=args.decorrAbsval,
                ),
            )

        if "widthdiffW" in args.noi:
            suffix = "".join([a.capitalize() for a in args.widthDiffWVar.split("-")])
            add_width_diff_variations(
                datagroups,
                args.widthDiffWVar,
                name=widthWeightName,
                processes=processes,
                constrain="wwidth" not in args.noi,
                suffix=suffix,
                label=label,
                passSystToFakes=passSystToFakes,
            )


def add_recoil_uncertainty(
    datagroups,
    samples,
    passSystToFakes=False,
    pu_type="highPU",
    flavor="",
    group_compact=True,
):
    met = datagroups.args_from_metadata("met")
    if flavor == "":
        flavor = datagroups.args_from_metadata("flavor")
    if pu_type == "highPU" and (
        met in ["RawPFMET", "DeepMETReso", "DeepMETPVRobust", "DeepMETPVRobustNoPUPPI"]
    ):
        datagroups.addSystematic(
            "recoil_stat",
            processes=samples,
            mirror=True,
            groups=[
                "recoil",
                "recoil_stat",
                "experiment",
                "expNoCalib",
                "expNoLumi",
            ],
            systAxes=["recoil_unc"],
            # the nuisances are named from the axis label, so the two sets of
            # variations need different ones, otherwise they collide
            labelsByAxis=["recoil_stat"],
            passToFakes=passSystToFakes,
        )
        datagroups.addSystematic(
            "recoil_syst",
            processes=samples,
            mirror=True,
            groups=[
                "recoil",
                "recoil_syst",
                "experiment",
                "expNoCalib",
                "expNoLumi",
            ],
            splitGroup={
                "recoil_bkg": ".*_bkg",
                "recoil_qtParam": ".*_qtParam",
            },
            systAxes=["recoil_unc"],
            # integer axis in older histmaker outputs, otherwise the category labels
            # are the nuisance names, with the Up/Down variations paired
            labelsByAxis=["recoil_calibration_bkg"],
            passToFakes=passSystToFakes,
        )

    if pu_type == "lowPU":
        group_compact = False
        datagroups.addSystematic(
            "recoil_syst",
            processes=samples,
            mirror=True,
            groups=[
                "recoil" if group_compact else "recoil_syst",
                "experiment",
                "expNoCalib",
                "expNoLumi",
            ],
            systAxes=["recoil_unc"],
            labelsByAxis=["recoil_calibration_bkg"],
            passToFakes=passSystToFakes,
        )

        datagroups.addSystematic(
            "recoil_stat",
            processes=samples,
            mirror=True,
            groups=[
                "recoil" if group_compact else "recoil_stat",
                "experiment",
                "expNoCalib",
                "expNoLumi",
            ],
            systAxes=["recoil_unc"],
            labelsByAxis=["recoil_stat"],
            passToFakes=passSystToFakes,
        )


def add_explicit_BinByBinStat(
    datagroups,
    recovar,
    samples="signal_samples",
    wmass=False,
    source=None,
    label="Z",
    gen_datagroups=None,
):
    """
    add explicit bin by bin stat uncertainties
    Parameters:
    source (tuple of str): take variations from histogram with name given by f"{source[0]}_{source[1]}" (E.g. to correlate between detector level and gen level fits).
        Required for the gen-reco correlation.
    recovar (list of str): reco variables that correspond to the gen axes. If the reco
        channel is fitted in more variables than these, all of its variables are used,
        without a signal region selection
    gen_datagroups (Datagroups): the datagroups of the masked gen channel, if `datagroups`
        is the one of the reco channel, for further reco channels with events of the same
        gen-level process (in-situ efficiency fail categories). By default `datagroups`
        is the one of the gen channel itself
    """

    if source is None:
        raise ValueError(
            "--correlateSignalMCstat requires a reco-by-gen response histogram"
        )
    nominalName, histname = source

    logger.info(f"Now in channel {datagroups.channel} to make beta variations")

    procs_to_add = datagroups.expandProcesses([samples])
    if len(procs_to_add) != 1:
        raise ValueError(
            f"--correlateSignalMCstat needs exactly one process, got {procs_to_add}"
        )

    datagroups.loadHistsForDatagroups(
        nominalName,
        histname,
        label="syst",
        procsToRead=procs_to_add,
    )

    proc = procs_to_add[0]

    if gen_datagroups is None:
        gen_datagroups = datagroups
        source_channel = datagroups.recoChannel
    else:
        source_channel = datagroups.channel
    dest_channel = gen_datagroups.channel

    source_axes = [a.name for a in datagroups.writer.channels[source_channel]["axes"]]
    hvar = datagroups.groups[proc].hists["syst"]
    if sorted(source_axes) != sorted(recovar):
        same_input = gen_datagroups is datagroups
        if not set(source_axes).issubset(hvar.axes.name) or (
            same_input and not set(recovar).issubset(source_axes)
        ):
            raise NotImplementedError(
                f"--correlateSignalMCstat needs the reco fit in the variables of the gen "
                f"fit ({recovar}), the reco channel {source_channel} has {source_axes} "
                f"and the histogram {histname} has {hvar.axes.name}"
            )
        # all bins of the reco channel are used, e.g. all regions of the extended ABCD
        wmass = False
    # same order of the bins as in the reco channel
    recovar = source_axes

    # signal region selection
    if wmass:
        action_sel = lambda h, x: histselections.SignalSelectorABCD(h[x]).get_hist(h[x])
    else:
        action_sel = lambda h, x: h[x]

    # The masked channel can be a projection of the original gen grid.
    gen_axes = [a.name for a in datagroups.writer.channels[dest_channel]["axes"]]
    integration_var = {a: hist.sum for a in gen_axes}
    integration_var["acceptance"] = hist.sum

    # The denominator includes every reco event. A sample without a gen
    # counterpart (low-mass DY in the W selection) has no covariance with
    # *any* gen bin, even when extrapolating outside the fiducial region.
    hvar_reco = action_sel(hvar, integration_var).project(*recovar)
    if "_full" in dest_channel:
        sel = {"acceptance": hist.sum}
        if gen_datagroups is not datagroups:
            gen_members = {m.name for m in gen_datagroups.groups[proc].members}
            if any(m.name not in gen_members for m in datagroups.groups[proc].members):
                datagroups.loadHistsForDatagroups(
                    nominalName,
                    histname,
                    label="syst",
                    procsToRead=procs_to_add,
                    members=gen_members,
                    nominalIfMissing=False,
                )
                hvar = datagroups.groups[proc].hists["syst"]
    else:
        sel = {"acceptance": True}

    hvar_acc = action_sel(hvar, sel).project(*recovar, *gen_axes)

    # the reco channel has no flow bins
    hvar_acc = hh.disableFlow(hvar_acc, recovar)
    hvar_reco = hh.disableFlow(hvar_reco, recovar)

    # The shift for one standard deviation in reco bin i is Cov(g, i)/sigma_i.
    # With common event weights this covariance is sum(w**2) in each
    # migration cell, including when signed weights cancel in the yield.
    values_reco = hvar_reco.values(flow=True)
    sigma = np.sqrt(hvar_reco.variances(flow=True))
    writer = datagroups.writer
    norm_fit = writer.dict_norm[source_channel][proc].reshape(sigma.shape)
    sumw2_fit = writer.dict_sumw2[source_channel][proc].reshape(sigma.shape)

    # Approximate the reco-only factors (pileup, efficiency, ...) by their
    # bin average. Their spread dilutes the correlation. Cap the resulting
    # shift at the one for identical reco and gen weights.
    factor = np.divide(
        norm_fit,
        np.abs(values_reco) * np.sqrt(sumw2_fit),
        out=np.zeros_like(sigma),
        where=(sumw2_fit > 0) & (norm_fit > 0) & (values_reco != 0),
    )
    factor = np.divide(
        np.minimum(sigma * factor, 1.0),
        sigma,
        out=np.zeros_like(sigma),
        where=sigma > 0,
    )
    hvar = hvar_acc
    hvar.values(flow=True)[...] = (
        hvar_acc.variances(flow=True) * factor[..., *[np.newaxis] * len(gen_axes)]
    )

    if gen_datagroups is not datagroups:
        # the gen channel is normalised to the cross section, the reco one to the yields
        hvar = hh.scaleHist(
            hvar,
            gen_datagroups.lumiScale / (datagroups.lumiScale * datagroups.lumi * 1000),
        )

    axes_disable_flow = getattr(gen_datagroups, "axes_disable_flow", [])
    if len(axes_disable_flow):
        hvar = hh.disableFlow(hvar, axes_disable_flow)

    # the gen-level process was added with its full variance: the writer subtracts
    # the part these variations carry, sum_i a_gi^2, so that the MC-stat parameter
    # of the gen bin keeps only the uncorrelated remainder
    datagroups.writer.add_beta_variations(
        hvar,
        proc,
        source_channel=source_channel,
        dest_channel=dest_channel,
        subtract_variance=True,
    )


def add_nominal_with_correlated_BinByBinStat(
    datagroups, wmass, base_name, masked, masked_flow_axes=[]
):
    # The signal MC stat is correlated between detector level and gen level with the
    # beta variations of add_explicit_BinByBinStat: the gen-level yields move with the
    # MC-stat parameters of the reco bins their events end up in. The gen-level
    # processes are added here with their full variance, add_beta_variations then
    # subtracts the part the beta variations carry (sum_i a_gi^2, which is less
    # than the variance of the reconstructed events, sum_i S2_gi, unless gen and
    # reco bins coincide), so that the total gen-level variance is preserved.
    datagroups.loadHistsForDatagroups(
        baseName=datagroups.nominalName,
        syst=datagroups.nominalName,
        procsToRead=datagroups.groups.keys(),
        label=datagroups.nominalName,
        forceNonzero=False,
        sumFakesPartial=True,
    )

    for proc in datagroups.predictedProcesses():
        logger.info(f"Add process {proc} in channel {datagroups.channel}")
        norm_proc_hist = datagroups.groups[proc].hists[datagroups.nominalName]

        if norm_proc_hist.axes.name != datagroups.fit_axes:
            norm_proc_hist = norm_proc_hist.project(*datagroups.fit_axes)

        if len(masked_flow_axes) > 0:
            datagroups.axes_disable_flow = [
                n
                for n in norm_proc_hist.axes.name
                if n not in masked_flow_axes and n != "helicitySig"
            ]
            norm_proc_hist = hh.disableFlow(
                norm_proc_hist, datagroups.axes_disable_flow
            )

        if datagroups.channel not in datagroups.writer.channels:
            datagroups.writer.add_channel(
                axes=norm_proc_hist.axes,
                name=datagroups.channel,
                masked=masked,
                flow=len(masked_flow_axes) > 0,
            )

        datagroups.writer.add_process(
            norm_proc_hist,
            proc,
            datagroups.channel,
            signal=proc in datagroups.unconstrainedProcesses,
        )


def add_mb_fo_uncertainty(
    datagroups,
    processes="signal_samples",
    passSystToFakes=True,
    passToFakes=None,
):
    if passToFakes is not None:
        passSystToFakes = passToFakes

    corr_hist_name = f"{datagroups.nominalName}_MiNNLO_Zbb_Corr"
    processes_expanded = datagroups.expandProcesses(processes)
    processes_with_corr = []

    for proc in processes_expanded:
        members = datagroups.processMembers(proc)
        has_corr = any(
            corr_hist_name in datagroups.results[member.name]["output"]
            for member in members
            if member.name in datagroups.results
            and "output" in datagroups.results[member.name]
        )
        if has_corr:
            processes_with_corr.append(proc)

    if len(processes_with_corr) == 0:
        logger.info(
            f"Skip mb_fo systematic: histogram '{corr_hist_name}' is not available"
        )
        return

    # b-quark mass uncertainty from dedicated MiNNLO_Zbb correction histogram
    datagroups.addSystematic(
        corr_hist_name,
        name="mb_fo",
        processes=processes_with_corr,
        mirror=True,
        scale=1.0,
        systAxes=["vars"],
        skipEntries=[{"vars": ["nominal"]}],
        passToFakes=passSystToFakes,
        groups=["bcQuarkMass", "theory"],
    )


def _ew_corr_hist_name(datagroups, ewUnc):
    """Return the correct histogram name for an EW correction, detecting whether
    the file uses the new '{ewUnc}_Corr' or old '{ewUnc}Corr' naming convention.
    Returns None if neither is found (correction not present in this file)."""
    for proc_data in datagroups.results.values():
        if not isinstance(proc_data, dict) or "output" not in proc_data:
            continue
        available = proc_data["output"]
        if any(k.endswith(f"_{ewUnc}_Corr") for k in available):
            return f"{ewUnc}_Corr"
        if any(k.endswith(f"_{ewUnc}Corr") for k in available):
            return f"{ewUnc}Corr"
    return None


def add_electroweak_uncertainty(
    datagroups,
    ewUncs,
    flavor="mu",
    samples="single_v_samples",
    passSystToFakes=True,
    wlike=False,
):
    # different uncertainty for W and Z samples
    all_samples = datagroups.procGroups[samples]
    z_samples = [p for p in all_samples if p[0] == "Z"]
    w_samples = [p for p in all_samples if p[0] == "W"]

    for ewUnc in ewUncs:
        ew_hist = _ew_corr_hist_name(datagroups, ewUnc)
        if ew_hist is None:
            logger.warning(
                f"EW correction histogram for {ewUnc} not found in file, skipping."
            )
            continue
        if "renesanceEW" in ewUnc:
            if w_samples:
                # add renesance (virtual EW) uncertainty on W samples
                datagroups.addSystematic(
                    ew_hist,
                    processes=w_samples,
                    preOp=lambda h: h[{"var": ["nlo_ew_virtual"]}],
                    labelsByAxis=[f"renesanceEWCorr"],
                    scale=1.0,
                    systAxes=["var"],
                    groups=[f"theory_ew_virtW_corr", "theory_ew", "theory"],
                    passToFakes=passSystToFakes,
                    mirror=True,
                )
        elif ewUnc == "powhegFOEW":
            if z_samples:
                datagroups.addSystematic(
                    ew_hist,
                    preOp=lambda h: h[{"weak": ["weak_ps", "weak_aem"]}],
                    processes=z_samples,
                    labelsByAxis=[ew_hist],
                    scale=1.0,
                    systAxes=["weak"],
                    mirror=True,
                    groups=[f"theory_ew_virtZ_scheme", "theory_ew", "theory"],
                    passToFakes=passSystToFakes,
                    name="ewScheme",
                )
                datagroups.addSystematic(
                    ew_hist,
                    preOp=lambda h: h[{"weak": ["weak_default"]}],
                    processes=z_samples,
                    labelsByAxis=[ew_hist],
                    scale=1.0,
                    systAxes=["weak"],
                    mirror=True,
                    groups=[f"theory_ew_virtZ_corr", "theory_ew", "theory"],
                    passToFakes=passSystToFakes,
                    name="ew",
                )
        else:
            if "FSR" in ewUnc:
                if flavor == "e":
                    logger.warning(
                        "ISR/FSR EW uncertainties are not implemented for electrons, proceed w/o"
                    )
                    continue
                scale = 1
            if "ISR" in ewUnc:
                scale = 2
            else:
                scale = 1

            if "winhac" in ewUnc:
                if not w_samples:
                    logger.warning(
                        "Winhac is not implemented for any other process than W, proceed w/o winhac EW uncertainty"
                    )
                    continue
                elif all_samples != w_samples:
                    logger.warning(
                        "Winhac is only implemented for W samples, proceed w/o winhac EW uncertainty for other samples"
                    )
                samples = w_samples
            else:
                samples = all_samples

            s = hist.tag.Slicer()
            if ewUnc.startswith("virtual_ew"):
                preOp = lambda h: h[{"systIdx": s[0:1]}]
            else:
                preOp = lambda h: h[{"systIdx": s[1:2]}]

            datagroups.addSystematic(
                ew_hist,
                systAxes=["systIdx"],
                mirror=True,
                passToFakes=passSystToFakes,
                processes=samples,
                labelsByAxis=[ew_hist],
                scale=scale,
                preOp=preOp,
                groups=[f"theory_ew_{ewUnc}", "theory_ew", "theory"],
            )


def get_scalemap(datagroups, axes, gen_level, select={}, rename_axes={}):
    # make sure each gen bin variation has a similar effect in the reco space so that
    #  we have similar sensitivity to all parameters within the given up/down variations
    #  the scale map must have identical values in the fitted and corresponding masked channel
    # Use the uncut nominal response even if just one reco category trims
    # or rebins an axis. Those transformations still apply to the fit itself.
    if any(
        getattr(datagroups, key, None)
        for key in ("globalAction", "rebinOp", "flowToExplicitBinsAxes")
    ):
        datagroups = copy(datagroups)
        datagroups.globalAction = datagroups.rebinOp = None
        datagroups.flowToExplicitBinsAxes = []
    signal_samples = datagroups.procGroups["signal_samples"]
    hScale = datagroups.getHistsForProcAndSyst(
        signal_samples[0],
        f"{gen_level}_yieldsUnfolding",
        nominal_name="nominal",
        applySelection=False,
    )
    hScale = hScale[{"acceptance": True, **select}]
    hScale.values(flow=True)[...] = abs(hScale.values(flow=True))
    hScale = hScale.project(*axes)
    hScale = hh.disableFlow(hScale, ["absYVGen", "absEtaGen"])
    for o, n in rename_axes.items():
        hScale.axes[o]._raw_metadata["name"] = n
    # Empty flow bins have no contribution to vary. Keep a finite scale
    # there so multiplying by a zero response cannot create NaNs.
    values = hScale.values(flow=True)
    values[...] = np.divide(
        values.mean(), values, out=np.ones_like(values), where=values != 0
    )
    return hScale


# Relative size of the numerical step for the cross-section variations, see
# add_noi_unfolding_variations
unfolding_noi_step = 1e-6


def masked_channel_name(label, index=None, full=False):
    """Name of the masked channel with the gen-level yields of an unfolding.

    One per boson (label "W" or "Z"), whatever the reco channels it is measured in.
    With an index the channel is numbered instead, for several measurements of the
    same boson in one fit."""
    name = f"ch{label}" if index is None else f"ch{index}"
    return f"{name}_full_masked" if full else f"{name}_masked"


def find_masked_channel(channels, label):
    """The masked channel of a boson in a fit result, incl. those written before the
    channels were named after the boson ("ch0_masked" for a fit with one channel)"""
    names = [masked_channel_name(label)]
    # Older simultaneous cards had Z first, then W.
    if label == "W":
        names.append("ch1_masked")
    names.append("ch0_masked")
    for name in names:
        if name in channels:
            return name
    raise ValueError(f"None of {names} in the fit result, it has {list(channels)}")


def add_noi_unfolding_variations(
    datagroups,
    label,
    passSystToFakes,
    poi_axes,
    prior_norm=1,
    scale_norm=1,
    poi_axes_flow=["ptGen", "ptVGen"],
    gen_level="postfsr",
    process="signal_samples",
    scalemap=None,
    fitresult=None,
    constrained=False,
):
    """One nuisance parameter per gen bin i, that scales the yield of this bin.

    In a reco bin where a fraction f_i of the yield comes from gen bin i, the exact
    prediction is 1 + sum_i f_i * dr_i. The fit uses exp(sum_i theta_i * lnk_i), and
    this only has the right slope if lnk_i is proportional to f_i. With a finite
    variation v it is ln(1 + v * f_i), which is not: the masked channel (f_i = 1) and
    the reco bins then disagree on the size of the same variation. So the variation is
    a small numerical step (unfolding_noi_step), and its lnk is scaled up to the
    requested unit scale_norm * scalemap. The unit is only a choice of coordinates, it
    does not change the fitted cross sections."""
    unit = (1 if prior_norm < 0 else prior_norm) * (
        1 if scale_norm is None else scale_norm
    )
    # the channel's own response, e.g. failHLT_... in the in-situ efficiency categories
    reco_hist = "nominal" if datagroups.xnorm else datagroups.nominalName
    response_name = common.hist_name(reco_hist, syst=f"{gen_level}_yieldsUnfolding")

    poi_axes_syst = [f"_{n}" for n in poi_axes] if datagroups.xnorm else poi_axes[:]
    noi_args = dict(
        name=response_name,
        baseName=f"{label}_",
        group=f"normXsec{label}",
        passToFakes=passSystToFakes,
        systAxes=poi_axes_syst,
        processes=[process],
        noConstraint=not constrained,
        noi=True,
        mirror=True,
        labelsByAxis=[f"_{p}" if p != poi_axes[0] else p for p in poi_axes],
    )

    if fitresult is not None:
        # produce a scalemap based on uncertainties of the gen bin variations of an initial fit

        from rabbit.io_tools import get_fitresult

        mapping = "Select"

        fitresult, meta = get_fitresult(fitresult, meta=True)
        channels = fitresult["mappings"][mapping]["channels"]
        results = channels[find_masked_channel(channels, label)]

        scalemap = results["hist_postfit_inclusive"].get().copy()
        if set(scalemap.axes.name) != set(poi_axes):
            raise ValueError(
                f"Expected {label} scale map axes {poi_axes}, got {scalemap.axes.name}"
            )
        scalemap = hh.disableFlow(
            scalemap.project(*poi_axes), ["absYVGen", "absEtaGen"]
        )
        values = scalemap.values(flow=True)
        values[...] = np.divide(
            np.sqrt(scalemap.variances(flow=True)),
            values,
            out=np.ones_like(values),
            where=values != 0,
        )
        if datagroups.xnorm:
            for axis, name in zip(scalemap.axes, poi_axes_syst):
                axis._raw_metadata["name"] = name

    if scalemap is None:
        scalemap = get_scalemap(
            datagroups,
            poi_axes,
            gen_level,
            rename_axes=dict(zip(poi_axes, poi_axes_syst)) if datagroups.xnorm else {},
        )

    # Even in the steep tail the masked-bin log slope should be accurate
    # to 5e-5 or better. Avoid needlessly shrinking the step for ordinary maps.
    max_scale = np.max(np.abs(scalemap.values(flow=True)))
    if not np.isfinite(max_scale):
        raise ValueError(f"Non-finite {label} unfolding scale map")
    step = min(unfolding_noi_step, 1e-4 / max(1.0, max_scale))
    noi_args["scale"] = unit / step
    clip = getattr(getattr(datagroups, "writer", None), "clip", None)
    if clip is not None and abs(unit) * max_scale > clip:
        logger.warning(
            f"--clipSystVariations can change the {label} unfolding slopes differently "
            "in reco and masked bins. Reduce --scaleNormXsecHistYields or disable clipping."
        )

    if datagroups.xnorm:

        def make_poi_xnorm_variations(
            hVar, hNom, poi_axes, poi_axes_syst, norm, h_scale=None
        ):
            if "_full" not in datagroups.channel:
                # include flow in rapidity for total phase space measurement
                hNom = hh.disableFlow(
                    hNom,
                    [
                        "absYVGen",
                        "absEtaGen",
                    ],
                )
                hVar = hh.disableFlow(
                    hVar,
                    [
                        "absYVGen",
                        "absEtaGen",
                    ],
                )

            hVar = hh.expand_hist_by_duplicate_axes(
                hVar, poi_axes[::-1], poi_axes_syst[::-1]
            )

            if "_full" in datagroups.channel:
                # Do not assign unconstrained parameters in these rapidity flow bins. i.e. disable flow of expanded axes
                hVar = hh.disableFlow(
                    hVar,
                    [
                        "_absYVGen",
                        "_absEtaGen",
                    ],
                )
                # set the default scaling values for those to 1
                h_scale = hh.setFlow(
                    h_scale,
                    ["absYVGen", "absEtaGen"],
                    under=False,
                    over=True,
                    default_values=1.0,
                )

            if h_scale is not None:
                hVar = hh.multiplyHists(hVar, h_scale)
            return hh.addHists(hNom, hVar, scale2=norm)

        nominalName = datagroups.nominalName.replace("_full", "")
        datagroups.addSystematic(
            **noi_args,
            histname=nominalName,
            nominalName=nominalName,
            systAxesFlow=[f"_{n}" for n in poi_axes if n in poi_axes_flow],
            action=make_poi_xnorm_variations,
            actionRequiresNomi=True,
            actionArgs=dict(
                poi_axes=poi_axes,
                poi_axes_syst=poi_axes_syst,
                norm=step,
                h_scale=scalemap,
            ),
        )
    else:

        def make_poi_variations(h, poi_axes, norm, h_scale=None):
            hNom = h[
                {
                    **{ax: hist.tag.Slicer()[:: hist.sum] for ax in poi_axes},
                    "acceptance": hist.tag.Slicer()[:: hist.sum],
                }
            ]

            hVar = h[{"acceptance": True}]
            hVar = hh.disableFlow(hVar, ["absYVGen", "absEtaGen"])

            if h_scale is not None:
                for axis in h_scale.axes:
                    target = hVar.axes[axis.name]
                    if (
                        not np.array_equal(target.edges, axis.edges)
                        or target.extent != axis.extent
                    ):
                        raise ValueError(
                            f"Unfolding response and scale map have different binning for {axis.name}"
                        )
                hVar = hh.multiplyHists(hVar, h_scale)

            return hh.addHists(hNom, hVar, scale2=norm)

        datagroups.addSystematic(
            **noi_args,
            histname=response_name,
            systAxesFlow=[n for n in poi_axes if n in poi_axes_flow],
            preOpMap={
                m.name: make_poi_variations
                for g in datagroups.expandProcess(process)
                for m in datagroups.processMembers(g)
            },
            preOpArgs=dict(
                poi_axes=poi_axes,
                norm=step,
                h_scale=scalemap,
            ),
        )


def add_bsm_mixing(
    datagroups,
    inputBaseName,
    bsm_name,
    mixing=0.01,
    passSystToFakes=True,
):

    # Scale SM down with `f(x) = 1-x'
    preOpMap = {
        m.name: lambda h, x=mixing: hh.scaleHist(h, 1 - x)
        for m in datagroups.groups["Wmunu"].members
    }

    if mixing > 0:
        # load bsm members
        bsm_member_info = datagroups.get_members_from_results(
            startswith=f"{bsm_name}_{datagroups.era}"
        )
        bsm_members = [Datagroup_member(k, v) for k, v in bsm_member_info.items()]

        if len(bsm_members) != 1:
            raise NotImplementedError(
                f"Expected exactly 1 BSM member, but got {len(bsm_members)}"
            )

        # Get SM cross section
        xsec = 0
        for m in datagroups.groups["Wmunu"].members:
            xsec += m.xsec

        # scale BSM cross section to SM cross section
        for m in bsm_members:
            m.xsec = xsec

        # Scale BSM up with `f(x) = x'
        preOpMap.update(
            {m.name: lambda h, x=mixing: hh.scaleHist(h, x) for m in bsm_members}
        )

        # add BSM sample to Wmunu group for this systematic
        datagroups.groups["Wmunu"].addMembers(bsm_members)

    datagroups.addSystematic(
        histname=inputBaseName,
        name=f"{bsm_name}_mixing",
        processes=["Wmunu"],
        mirror=True,
        noi=True,
        noConstraint=True,
        passToFakes=passSystToFakes,
        preOpMap=preOpMap,
    )

    if mixing > 0:
        # remove the sample again
        datagroups.groups["Wmunu"].deleteMembers(bsm_members)


def add_bsm_process(
    datagroups,
    bsm_name,
):
    # add BSM sample as new process
    bsm_members = datagroups.get_members_from_results(
        startswith=f"{bsm_name}_{datagroups.era}"
    )
    if len(bsm_members) != 1:
        raise NotImplementedError(
            f"Expected exactly 1 BSM member, but got {len(bsm_members)}"
        )
    # since this group is created manually, the BSM is not added to the fakes (which is likely intented thing for BSM)
    datagroups.addGroup(
        bsm_name,
        members=bsm_members,
    )
    datagroups.unconstrainedProcesses.append(bsm_name)

    # Get SM cross section
    xsec = 0
    for m in datagroups.groups["Wmunu"].members:
        xsec += m.xsec

    # scale BSM cross section to SM cross section
    for m in datagroups.groups[bsm_name].members:
        m.xsec = xsec
