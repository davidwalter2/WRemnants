"""Apply an unfolded pre-FSR Upsilon spectrum to the dedicated MuFilterPt20 samples."""
import json
from pathlib import Path

import numpy as np

DEFAULT_PAYLOAD = Path(__file__).resolve().parents[1] / "wremnants-data/data/reweighting/upsilon_prefsr_2016postVFP.json"
STATES = tuple(f"Upsilon{i}SToMuMu_2016PostVFP" for i in (1, 2, 3))


def load_upsilon_payload(filename=DEFAULT_PAYLOAD):
    data = json.loads(Path(filename).read_text())
    if (data["schema_version"] != 1 or data["samples"] != list(STATES)
            or data["helicity_order"] != ["UL", "0", "1", "2"]):
        raise ValueError(f"Incompatible Upsilon reweighting conventions in {filename}")
    pt = np.array([np.inf if edge is None else edge for edge in data["pt_edges_GeV"]])
    y = np.array(data["abs_y_edges"])
    source = np.asarray(data["unfiltered_source_pb"], dtype=float)
    target = np.asarray(data["target_helicities_pb"], dtype=float)
    if (pt[0] != 0 or pt[-1] != np.inf or y[0] != 0 or not np.all(np.isfinite(y))
            or not np.all(np.diff(pt) > 0) or not np.all(np.diff(y) > 0)):
        raise ValueError("Invalid pre-FSR Upsilon bin edges")
    if (source.shape != (len(STATES), len(pt)-1, len(y)-1)
            or target.shape != source.shape + (4,)
            or not np.all(np.isfinite(source) & (source > 0)) or not np.all(np.isfinite(target))):
        raise ValueError("Invalid unfiltered reference or unfolded helicity cross sections")
    return pt, y, source, target


def define_upsilon_weight(df, dataset_name, payload_path=DEFAULT_PAYLOAD):
    """Define weight and its derivatives in pb⁻¹, in UL,H0,H1,H2 order."""
    import ROOT

    if dataset_name not in STATES:
        raise ValueError(f"{dataset_name} is not a dedicated MuFilterPt20 Upsilon sample")
    state_index = STATES.index(dataset_name)
    pt, y, source, target = load_upsilon_payload(payload_path)
    inc = Path(__file__).parent / "production/include"
    if not ROOT.gInterpreter.Declare(f'#include "{inc / "upsilon_reweighting.hpp"}"'):
        raise RuntimeError("Unable to compile the Upsilon reweighting helper")
    vector = ROOT.std.vector["double"]
    helper = ROOT.upsilon.UnfoldedReweighting(
        vector(pt.tolist()), vector(y.tolist()), vector(source[state_index].flatten().tolist()),
        vector(target[state_index].flatten().tolist()))
    # Use the decaying state, including feed-down from higher bottomonia.
    # A GenPart-matched reconstructed muon is unnecessary for this generator weight.
    df = df.Define("upsilon_unfolded_truth",
                   "upsilon::truth(GenPart_pdgId,GenPart_genPartIdxMother,GenPart_pt,GenPart_eta,"
                   "GenPart_phi,GenPart_mass,GenPart_status,ROOT::VecOps::RVec<int>{},"
                   f"upsilon::Candidate{{}}, {state_index+1})")
    df = df.Define("upsilon_unfolded_result", helper, ["upsilon_unfolded_truth"])
    for name, member in (("weight", "weight"), ("gen_pt_bin", "ptBin"), ("gen_absy_bin", "absYBin"),
                         ("dweight_dH", "derivative")):
        df = df.Define("upsilon_unfolded_" + name, "upsilon_unfolded_result." + member)
    return df
