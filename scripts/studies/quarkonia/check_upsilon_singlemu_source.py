"""Count Born muons in the 2016postVFP MuFilterPt20 NanoAOD for reference closure."""
import argparse
import json
from pathlib import Path
import ROOT

from wremnants.upsilon_reweighting import STATES


def count(nano, threads):
    ROOT.EnableImplicitMT(threads)
    header = Path(__file__).resolve().parents[3]/'wremnants/production/include/upsilon_unfolding.hpp'
    if not ROOT.gInterpreter.Declare(f'#include "{header}"'):
        raise RuntimeError('Unable to compile pre-FSR truth accessor')
    # Use actual generator daughters for the control in NanoAOD. The unfiltered
    # reference computes the same observable independently from the CS angles.
    ROOT.gInterpreter.Declare("""
    namespace upsilon {
    template<class I, class M, class P, class F>
    bool hasControlMuon(const I &id, const M &mother, const P &pt, const P &eta,
                        const F &status, int requiredState, int expectedStatus) {
        for (size_t j=0; j<id.size(); ++j) {
            const int parent = mother[j];
            if (std::abs(id[j])==13 && parent>=0 && size_t(parent)<id.size() &&
                state(id[parent])==requiredState && status[j]==expectedStatus &&
                pt[j]>28. && std::abs(eta[j])<2.25) return true;
        }
        return false;
    }
    }
    """)
    output = {}
    for i, name in enumerate(STATES, 1):
        files = sorted(nano.glob(f'Upsilon{i}SToMuMu_MuFilterPt20_*/NanoV9MCPostVFP_TrackFitV722_NanoProdv6/261117_UpsilonToMuMu_Y{i}S/*/*.root'))
        if not files:
            raise RuntimeError(f'Missing production NanoAOD for {name}')
        df = ROOT.RDataFrame('Events', [str(p) for p in files]).Define(
            't', 'upsilon::truth(GenPart_pdgId,GenPart_genPartIdxMother,GenPart_pt,GenPart_eta,'
                 'GenPart_phi,GenPart_mass,GenPart_status,ROOT::VecOps::RVec<int>{},'
                 f'upsilon::Candidate{{}}, {i})')
        valid = df.Filter('t.ndecays == 1 && t.angleStatus != 0')
        inside = valid.Filter('std::abs(t.y)<2.4')
        counts = dict(events=df.Count(), no_target_decay=df.Filter('t.ndecays == 0').Count(),
                      ambiguous=df.Filter('t.ndecays > 1').Count(),
                      missing_angle=df.Filter('t.ndecays==1 && t.angleStatus==0').Count(),
                      negative_gen_weight=df.Filter('genWeight<0.').Count(),
                      gen_absy_ge_24=valid.Filter('std::abs(t.y)>=2.4').Count(),
                      inside_gen_pt_lt20=inside.Filter('t.pt<20.').Count(),
                      in_measured_domain=inside.Count(),
                      photos_originals=valid.Filter('t.angleStatus==746').Count(),
                      born_muon_control=inside.Filter('upsilon::hasControlMuon(GenPart_pdgId,GenPart_genPartIdxMother,GenPart_pt,'
                                                     f'GenPart_eta,GenPart_status,{i},t.angleStatus)').Count())
        output[name] = {key: value.GetValue() for key, value in counts.items()}
        output[name]['files'] = len(files)
        print(name, output[name], flush=True)
    return output


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('output', type=Path)
    p.add_argument('--nano', type=Path, default=Path('/scratch/submit/cms/wmass/NanoAOD'))
    p.add_argument('--threads', type=int, default=8)
    args = p.parse_args()
    args.output.write_text(json.dumps(count(args.nano, args.threads), indent=2)+'\n')
