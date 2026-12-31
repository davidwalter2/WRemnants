from pathlib import Path
from types import SimpleNamespace
import json
import ROOT
import narf
import numpy as np
from wremnants.upsilon_singlemu_unfolding import book_truth
from wremnants.vacuum_polarization import DEFAULT_TABLE
ROOT.gInterpreter.AddIncludePath(str(Path("wremnants/production/include").resolve()))
for n in [0,3,4]:
    j=json.loads(Path(f".upsilon_singlemu/shards/{n:03d}/job.json").read_text())
    df=ROOT.RDataFrame("Events",j["filepaths"][0]).Range(2500).Define("weight","std::copysign(1., genWeight)")
    r=[]
    df=book_truth(df,r,SimpleNamespace(name=j["sample"]),SimpleNamespace(pdfs=[],theoryCorr=[],dyVacuumPolarization=DEFAULT_TABLE,largePtScales=True))
    live=df.Filter("singleMuTruthValid").Count()
    total=df.Count()
    print(j["sample"],total.GetValue(),live.GetValue(),flush=True)
    if r:
        h=r[0].GetValue()
        print(h.axes.name,h.values(flow=True).shape,np.sum(h.values(flow=True)[...,0]),flush=True)
