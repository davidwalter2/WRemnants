"""
Define the datagroups objects with individual datagroup objects and it's members.
This one is for the single muon and dimuon analysis at high PU used for 2016 postVFP analysis but it may be used also for other, similar analyses.
"""

from wums import logging

logger = logging.child_logger(__name__)


def make_datagroups_2016(
    dg,
    pseudodata_pdfset=None,
    excludeGroups=None,
    filterGroups=None,
):
    # reset datagroups
    dg.groups = {}

    dg.addGroup(
        "Data",
        members=dg.get_members_from_results(is_data=True),
    )
    dg.addGroup(
        "Zmumu",
        members=dg.get_members_from_results(startswith=["Zmumu"]),
    )
    dg.addGroup(
        "Ztautau",
        members=dg.get_members_from_results(startswith=["Ztautau"]),
    )
    dg.addGroup(
        "PhotonInduced",
        members=dg.get_members_from_results(startswith=["GG", "QG"]),
    )

    if pseudodata_pdfset:
        dg.addGroup(
            f"pdf{pseudodata_pdfset.upper()}_sum",
            label=f"pdf{pseudodata_pdfset.upper()}",
            color="dimgray",
        )
    # W, top and diboson are separate groups in every mode. The dilepton modes
    # used to merge them, with single top, into one "Other", which makes them
    # impossible to treat individually -- and they are not interchangeable: in
    # the dilepton mass spectrum W and top are nearly flat (one prompt muon plus
    # a fake) while diboson peaks at mZ because it contains real Z bosons.
    # Measured on the in-situ failHLT leg, low/peak/high mass fractions are
    # 43/38/19% for W, 55/33/13% for top and 18/75/7% for diboson, against
    # 9/88/3% for Zmumu.
    #
    # Keeping the names identical to the w_mass ones also means that in a W+Z
    # combination they are the SAME process across channels, so a normalisation
    # nuisance on e.g. top is correlated between the W and the Z legs, which is
    # the physically correct treatment.
    separate_groups = {
        "Wmunu": ["Wplusmunu", "Wminusmunu", "Wmunu"],
        "Wtaunu": ["Wplustaunu", "Wminustaunu", "Wtaunu"],
        "Top": ["Top", "SingleT", "TT"],
        "Diboson": ["Diboson", "WW", "WZ", "ZZ"],
    }

    def add_group_if_any(name, **kwargs):
        # A group with no members yields a None histogram downstream
        # (addNominalHistograms -> norm_proc_hist.axes), so skip empty ones.
        # They arise routinely now: "Other" is empty once the groups below have
        # claimed their members, and any of them is empty under --filterProcs.
        members = dg.get_members_from_results(**kwargs)
        if len(members):
            dg.addGroup(name, members=members)
        else:
            logger.debug(f"No members found for group '{name}', not adding it")

    for group_name, prefixes in separate_groups.items():
        add_group_if_any(group_name, startswith=prefixes)

    if dg.mode in ["vgen", "w_mass"]:
        add_group_if_any("QCD", startswith=["QCD"])
    else:
        # whatever is left once the groups above have taken their members;
        # normally nothing, but kept so a newly added sample is not dropped
        add_group_if_any(
            "Other",
            not_startswith=[
                "Zmumu",
                "Ztautau",
                "QCD",
                "GG",
                "QG",
                *[p for prefixes in separate_groups.values() for p in prefixes],
            ],
        )

    dg.filterGroups(filterGroups)
    dg.excludeGroups(excludeGroups)

    if dg.mode == "w_mass":
        # add all processes to the fake contributions after filtered and excluded groups
        dg.addGroup(
            "Fake",
            members=[
                member
                for sublist in [v.members for k, v in dg.groups.items() if k != "QCD"]
                for member in sublist
            ],
            scale=lambda x: 1.0 if x.is_data else -1,
        )
        dg.filterGroups(filterGroups)
        dg.excludeGroups(excludeGroups)

    return dg
