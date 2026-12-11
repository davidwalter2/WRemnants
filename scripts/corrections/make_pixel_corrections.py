import argparse
import pickle

import lz4.frame

from wremnants.postprocessing.datagroups.datagroups import Datagroups
from wums import logging

parser = argparse.ArgumentParser()
parser.add_argument("-i", "--inputFile", type=str, required=True)
parser.add_argument("--debug", action="store_true", help="Print debug output")
args = parser.parse_args()

logger = logging.setup_logger("make_pixel_correctons", 4 if args.debug else 3)

nominalName = "nominal"

histnames = []
histnames.append("hNValidPixelHitsTrig")
histnames.append("hNValidPixelHitsNonTrig")


datagroups = Datagroups(args.inputFile, splitGroups=True)

if datagroups.mode != "z_dilepton":
    raise ValueError("Expected input is the output from the dilepton histmaker")

# Dilepton category outputs name the first and second legs explicitly; older
# files use the triggering and non-triggering slots for the same two legs.
category_names = {
    "hNValidPixelHitsTrig": "nominal_hNValidPixelHitsFirst",
    "hNValidPixelHitsNonTrig": "nominal_hNValidPixelHitsSecond",
}
procs = ["Data", "Zmumu", "Ztautau"]
output = datagroups.results[datagroups.groups[procs[0]].members[0].name]["output"]
for histname in histnames:
    category_name = category_names.get(histname)
    source = category_name if category_name in output else histname
    datagroups.loadHistsForDatagroups(
        source, syst="", label=histname, procsToRead=procs, nominalIfMissing=False
    )


groups = datagroups.getDatagroups()

hNValidPixelHitsTrig_mc = (
    groups["Zmumu"].hists["hNValidPixelHitsTrig"]
    + groups["Ztautau"].hists["hNValidPixelHitsTrig"]
)

hNValidPixelHitsNonTrig_mc = (
    groups["Zmumu"].hists["hNValidPixelHitsNonTrig"]
    + groups["Ztautau"].hists["hNValidPixelHitsNonTrig"]
)


print(hNValidPixelHitsTrig_mc)

res = {
    "hNValidPixelHitsTrig_data": groups["Data"].hists["hNValidPixelHitsTrig"],
    "hNValidPixelHitsNonTrig_data": groups["Data"].hists["hNValidPixelHitsNonTrig"],
    "hNValidPixelHitsTrig_mc": hNValidPixelHitsTrig_mc,
    "hNValidPixelHitsNonTrig_mc": hNValidPixelHitsNonTrig_mc,
}

with lz4.frame.open("pixelcorr.pkl.lz4", "wb") as fout:
    pickle.dump(res, fout, protocol=pickle.HIGHEST_PROTOCOL)
