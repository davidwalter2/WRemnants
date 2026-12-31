"""Book companion truth diagnostics at the pre-veto nominal W selection."""
import os
from pathlib import Path

import run_companion_scan as scan


def book(df, dataset, axes, cols, args):
    import hist
    import ROOT

    assert args.noLowMassDimuonVeto and not args.invertLowMassDimuonVeto
    df, results, weights = scan.nominal_and_regions(df, dataset, axes, cols, args)
    if not ROOT.gInterpreter.Declare(r"""
#ifndef WREM_SURVIVAL
#define WREM_SURVIVAL
namespace survival {
struct Result { double pt = -1., eta = 0.; int acceptance = 0, match = 0, tag = 0; };
template<class Mask, class ID, class Mom, class Index, class Charge, class Loose>
Result classify(bool ups, int t, int q, double eta, double phi,
    const Mask& mu, const ID& id, const Mom& mom, const wrem::Vec_f& gpt,
    const wrem::Vec_f& geta, const wrem::Vec_f& gphi, const Index& idx,
    const Charge& charge, const Loose& loose, const wrem::Vec_f& pt,
    const wrem::Vec_f& reta, const wrem::Vec_f& rphi, const wrem::Vec_f& dz) {
    int a = -1, b = -1;
    for (int i=0; i<int(mu.size()); ++i) {
        if (!mu[i]) continue;
        if (ups) {
            if (mom[i]<0 || mom[i]>=int(id.size())) continue;
            const int pdg = std::abs(id[mom[i]]);
            if (pdg!=553 && pdg!=100553 && pdg!=200553) continue;
        }
        if (a<0) a=i;
        else if (b<0) b=i;
        else return {};
    }
    if (b<0 || id[a]!=-id[b] || (ups && mom[a]!=mom[b])) return {};
    // Tag by its Nano link. In the absence of a pair link use charge and angle.
    const bool linked = idx[t]==a || idx[t]==b;
    if (linked ? idx[t]==b : id[b]*q<0) std::swap(a,b);
    if (!(wrem::deltaR2(eta,phi,geta[a],gphi[a]) < .09)) return {};
    Result r;
    r.tag = linked ? 1 : 2;
    r.pt = gpt[b];
    r.eta = geta[b];
    r.acceptance = std::abs(geta[b])>=2.4 ? 1 :
        (wrem::deltaR2(eta,phi,geta[b],gphi[b])>=1. ? 2 : 3);
    for (int i=0; i<int(idx.size()); ++i) {
        if (t==i) continue;
        if (idx[i]!=b) {
            if (charge[i]*id[b]<0 && std::abs(pt[i]-gpt[b])<.5*gpt[b] &&
                wrem::deltaR2(reta[i],rphi[i],geta[b],gphi[b])<.01) r.match=1;
            continue;
        }
        // Sequential failures for the linked partner. The event veto itself
        // is independently evaluated on ALL muons by the production helper.
        r.match = !(pt[i]>3. && std::abs(reta[i])<2.4) ? 2 :
            (!loose[i] || charge[i]*q>=0) ? 3 :
            !(std::abs(double(dz[i])-dz[t])<.2) ? 4 :
            !(wrem::deltaR2(eta,phi,reta[i],rphi[i])<1.) ? 5 : 6;
        break;
    }
    return r;
}
}
#endif
"""):
        raise RuntimeError("Companion classification failed to compile")
    ups = "true" if dataset.name.startswith("Upsilon") else "false"
    df = df.Define("tagIndexStudy", "int(ROOT::VecOps::ArgMax(goodMuons))")
    df = df.Define("vetoFires", "wrem::hasLowMassDimuon(goodMuons_pt0, goodMuons_eta0, "
                   "goodMuons_phi0, goodMuons_charge0, tagIndexStudy, Muon_pt, Muon_eta, "
                   "Muon_phi, Muon_mass, Muon_charge, Muon_looseId, Muon_dz)")
    df = df.Define("partnerStudy", f"survival::classify({ups}, tagIndexStudy, goodMuons_charge0, "
                   "goodMuons_eta0, goodMuons_phi0, postfsrMuons, GenPart_pdgId, "
                   "GenPart_genPartIdxMother, GenPart_pt, GenPart_eta, GenPart_phi, "
                   "Muon_genPartIdx, Muon_charge, Muon_looseId, Muon_pt, Muon_eta, Muon_phi, Muon_dz)")
    for name in ["pt", "eta", "match", "acceptance", "tag"]:
        df = df.Define("partner_"+name, "partnerStudy."+name)
    edges = [-2, 0, 1, 2, 2.5, 2.75, 3, 3.25, 3.5, 4, 5, 6, 8, 10, 12, 15, 20, 30, 50, float("inf")]
    base = [hist.axis.Integer(0, 6, name="region", flow=False),
            hist.axis.Variable(edges, name="pt", flow=False), hist.axis.Boolean(name="rejected")]
    for var, n in [("match", 7), ("acceptance", 4), ("tag", 3)]:
        for suffix, w in [("", weights), ("_raw", [])]:
            results.append(df.HistoBoost("survival_"+var+suffix, [*base, hist.axis.Integer(0, n, name=var, flow=False)],
                                         ["companion_region", "partner_pt", "vetoFires", "partner_"+var, *w],
                                         storage=hist.storage.Weight()))
    # Keep the full signed eta distribution, including companions outside the detector.
    assigned = df.Filter("partner_tag != 0")
    for suffix, w in [("", weights), ("_raw", [])]:
        results.append(assigned.HistoBoost(
            "survival_pt_eta"+suffix, [*base, hist.axis.Regular(120, -6., 6., name="eta")],
            ["companion_region", "partner_pt", "vetoFires", "partner_eta", *w],
            storage=hist.storage.Weight()))
    return results


def ceph_files(path):
    """Independent job outputs for a limited study during scratch outages."""
    root = Path("/ceph/submit/data/user")
    if "M-0p2to2" in path:
        base = root/"l/lavezzo/MC_Production/261124_DYMM_M0p2to2_lps/results/nano"
        return [str(p) for i in range(5) for p in sorted((base/f"{i:04}").glob("nano_*.root"))]
    if "M-2to10" in path:
        return sorted(str(p) for p in Path(path).glob("*/*/nano_*.root"))
    for n in range(1, 4):
        if f"Upsilon{n}SToMuMu" in path:
            base = root/f"d/david_w/MC_Production/261116_UpsilonToMuMu_Y{n}S/results/nano/0000"
            return sorted(map(str, base.glob("nano_*.root")))
    raise ValueError(path)


if __name__ == "__main__":
    if os.environ.get("SURVIVAL_CEPH") == "1":
        from wremnants.production.datasets import dataset_tools
        dataset_tools.buildFileList = ceph_files
    scan.main(booking=book)
