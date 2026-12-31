"""Group members without the reco x gen histogram of the unfolding (low-mass DY next to
the Z signal) are out of acceptance, not signal in every gen bin."""

from types import SimpleNamespace

import hist
import numpy as np

from wremnants.postprocessing.datagroups.datagroups import Datagroups

AX = hist.axis.Regular(3, 0, 3, name="pt")
GEN = [
    hist.axis.Regular(2, 0, 2, name="ptVGen", underflow=False),
    hist.axis.Boolean(name="acceptance"),
]


def _call(response, folds=()):
    nominal = hist.Hist(AX, *folds, storage=hist.storage.Weight())
    nominal.values()[...] = 5.0
    nominal.variances()[...] = 2.0

    def read(base, member, syst):
        if member.name != "signal":
            raise ValueError("not found")
        return response

    group = SimpleNamespace(
        members=[SimpleNamespace(name="lowmass"), SimpleNamespace(name="signal")]
    )
    self = SimpleNamespace(readHist=read)
    return nominal, Datagroups.nominalOutOfAcceptance(
        self, nominal, group, "nominal", "x"
    )


def test_events_are_out_of_acceptance():
    fold = hist.axis.Integer(0, 2, name="mcStatFold", flow=False)
    for folds in [(), (fold,)]:
        nominal, h = _call(hist.Hist(AX, *GEN, storage=hist.storage.Weight()), folds)
        assert h.axes.name == (*nominal.axes.name, "ptVGen", "acceptance")
        assert h[{"acceptance": True}].sum(flow=True).value == 0
        total = h.project(*nominal.axes.name)
        np.testing.assert_array_equal(
            total.values(flow=True), nominal.values(flow=True)
        )
        np.testing.assert_array_equal(
            total.variances(flow=True), nominal.variances(flow=True)
        )


def test_out_of_acceptance_survives_dropping_flow():
    _, h = _call(hist.Hist(AX, hist.axis.Regular(2, 0, 2, name="ptGen"), GEN[1]))
    np.testing.assert_array_equal(h[{"acceptance": False}].values()[:, 0], 5.0)


def test_other_variations_are_unchanged():
    nominal, h = _call(hist.Hist(AX, hist.axis.Integer(0, 2, name="syst")))
    assert h is nominal


def _load(preOpMap):
    """The sum of a signal with, and a low-mass sample without the response."""
    nominal = hist.Hist(AX, storage=hist.storage.Weight())
    nominal.values()[...] = 5.0
    response = hist.Hist(AX, *GEN, storage=hist.storage.Weight())
    response.values()[...] = 1.0

    def read(base, member, syst, **kwargs):
        if member.name == "signal" and syst:
            return response.copy()
        if syst:
            raise ValueError("not found")
        return nominal.copy()

    dg = Datagroups.__new__(Datagroups)
    dg.nominalName = "nominal"
    dg.fakeName, dg.dataName = "Fake", "Data"
    dg.mcStatFolds = 0
    dg.rebinOp = None
    dg.readHist = dg.readHistOrSubstitute = read
    dg.splitMCStatFolds = lambda h, keep: (h, None)
    dg.processMemberHist = lambda h, g, i, m, p, pre, args, nonzero: (
        pre[m.name](h, **args) if pre and m.name in pre else h
    )
    group = SimpleNamespace(
        members=[
            SimpleNamespace(name="signal", is_data=False),
            SimpleNamespace(name="lowmass", is_data=False),
        ],
        hists={},
        hists_folds={},
        histselector=None,
    )
    dg.groups = {"Z": group}
    dg.loadHistsForDatagroups("nominal", "response", label="x", preOpMap=preOpMap)
    return group.hists["x"]


def test_member_without_response_next_to_poi_variations():
    s = hist.tag.Slicer()

    def variations(h):
        nom = h[{"ptVGen": s[:: hist.sum], "acceptance": s[:: hist.sum]}]
        var = h[{"acceptance": True}]
        out = var.copy()
        out.values(flow=True)[...] = nom.values(flow=True)[:, None] + 0.1 * var.values(
            flow=True
        )
        return out

    # nominal of both members plus the variation of the signal only
    h = _load({"signal": variations})
    assert h.axes.name == ("pt", "ptVGen")
    np.testing.assert_allclose(h.values(), 4.0 + 0.1 + 5.0)

    # without preOp the low-mass events are out of acceptance
    h = _load(None)
    np.testing.assert_allclose(h[{"acceptance": True}].values(), 1.0)
    np.testing.assert_allclose(h.sum(flow=True).value, 3 * (4 + 5))
