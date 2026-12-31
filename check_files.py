#!/usr/bin/env python3

import os
import ROOT

# Directory containing ROOT files
directory = "/scratch/submit/cms/wmass/NanoAOD//WtoNMu_MN-30-V-0p001_TuneCP5_13TeV_madgraph-pythia8/NanoV9MCPostVFP_TrackFitV722_NanoProdv6/251125_163253/0000/"

# Loop over files
for filename in os.listdir(directory):
    if not filename.endswith(".root"):
        continue

    filepath = os.path.join(directory, filename)
    root_file = ROOT.TFile.Open(filepath)

    if not root_file or root_file.IsZombie():
        print(f"[INVALID] {filename}")
    else:
        print(f"[VALID]   {filename}")
        root_file.Close()
