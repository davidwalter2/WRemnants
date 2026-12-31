"""Query DBS and Rucio via DAS for WMass and inclusive onia parents."""
from pathlib import Path
import json
import subprocess
import time

das = "/cvmfs/cms.cern.ch/common/dasgoclient"
inputs = Path("/work/submit/david_w/ZMass/WMassNanoProduction_pr47/inputs")

def datasets():
    for file in ["data_postVFP_TnP", "data_postVFP"]:
        yield from (s for s in (inputs / (file+".txt")).read_text().splitlines() if s.startswith("/SingleMuon/"))
    for era in "FGH":
        for tag in ["31Aug2023_UL2016_WMass-v1/AOD", "21Feb2020_UL2016-v1/AOD", "UL2016_MiniAODv2-v"+("2" if era=="H" else "1")+"/MINIAOD"]:
            yield f"/MuOnia/Run2016{era}-{tag}"
    for file in ["dyMC_v15"]:
        for line in (inputs / (file+".txt")).read_text().splitlines():
            if not line.startswith("/DYJetsToMuMu") or "ext1" in line:
                continue
            yield line.replace("MiniAODv2","RECO").replace("v17-","v13-").replace("MINIAODSIM","AODSIM")
            yield line
    for state in "123":
        for suffix in ["v13-v3", "v13_ext1-v2"]:
            name = f"/Upsilon{state}SToMuMu_Pt5_TuneCP5_13TeV_pythia8-EvtGen/RunIISummer20UL16RECO-106X_mcRun2_asymptotic_{suffix}/AODSIM"
            yield name
            yield name.replace("RECO-","MiniAODv2-").replace("v13","v17").replace("AODSIM","MINIAODSIM")
    yield "/YnSToMuMu_TuneCP5_13TeV-pythia8-evtgen/RunIISummer20UL16RECO-106X_mcRun2_asymptotic_v13-v2/AODSIM"

def query(key, name):
    for i in range(3):
        try:
            result = subprocess.check_output([das, "-query", f"{key} dataset={name}", "-json"], timeout=80)
            return [item for row in json.loads(result) for item in row[key]]
        except Exception as e:
            print(str(e), flush=True)
            time.sleep(1+i)
    return []

if __name__ == "__main__":
    path = Path("catalog.json")
    cache = json.loads(path.read_text()) if path.exists() else {}
    for ds in datasets():
        if ds in cache and cache[ds]["summary"] and cache[ds]["site"]:
            continue
        cache[ds] = {k:query(k, ds) for k in ("summary","site")}
        path.write_text(json.dumps(cache,indent=1)+"\n")
        print(ds, [s["nevents"] for s in cache[ds]["summary"]], [(s["name"],s["replica_fraction"]) for s in cache[ds]["site"]][:6],flush=True)
