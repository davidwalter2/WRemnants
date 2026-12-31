"""Test the 2016 HLT isolation filter chain on AOD keys or MiniAOD object indices.
This is a format/selection check, not an efficiency extraction.
"""
import collections
import json
import math
import os
import re
import sys
import ROOT
from DataFormats.FWLite import Events, Handle

ROOT.gSystem.Load("libFWCoreFWLite")
ROOT.FWLiteEnabler.enable()
kind, output = sys.argv[1:]
isY = kind in ("MuOnia", "MuOniaMini")
isMini = kind in ("MuOniaMini", "DoubleMuon")
isDM = kind == "DoubleMuon"
inp = os.environ["CACHED"]
events = Events([inp])
results = Handle("edm::TriggerResults")
trig = Handle("std::vector<pat::TriggerObjectStandAlone>" if isMini else "trigger::TriggerEvent")
muons = Handle("std::vector<pat::Muon>" if isMini else "std::vector<reco::Muon>")
pre = ["hltL3fL1sMu22L1f0L2f10QL3Filtered24Q", "hltL3fL1sMu22f0TkFiltered24Q"]
end = ["hltL3crIsoL1sMu22L1f0L2f10QL3f24QL3trkIsoFiltered0p09",
       "hltL3fL1sMu22L1f0Tkf24QL3trkIsoFiltered0p09"]
stages = ["pre", "ecal", "hcal", "final"]
labels = [[p, p+"L3pfecalIsoRhoFilteredEB0p11EE0p08", p+"L3pfhcalIsoRhoFilteredHB0p21HE0p22", f]
          for p,f in zip(pre,end)]
def tag(label):
    return ROOT.edm.InputTag(label, "", "HLT")
tags = [[tag(x) for x in leg] for leg in labels]
yref = tag("hltDisplacedmumuFilterDimuon13Upsilon")
zref = "hltDiMuonGlb30Trk11DzFiltered0p2"
ztag = "hltL3fL1sMu16orMu25L1f0L2f25L3Filtered30"
ymfilter = "hltDisplacedmumuFilterDimuon13Upsilon"
need = {f for leg in labels for f in leg} | {zref,ztag,ymfilter}
hlt = ["HLT_IsoMu24", "HLT_IsoTkMu24", "HLT_Dimuon13_Upsilon", "HLT_Mu30_TkMu11", "HLT_Mu17_Mu8"]
stat = collections.Counter()
menus = {}
runs = set()

def dr2(p,q):
    return (p.eta()-q.eta())**2 + math.remainder(p.phi()-q.phi(), 2*math.pi)**2

def keys(event, label):
    idx = event.filterIndex(label)
    return set(event.filterKeys(idx)) if idx < event.sizeFilters() else set()

def match(mu, coll, ids, partner=None):
    pairs = [(dr2(mu,coll[k]),k) for k in ids if partner is None or dr2(mu,coll[k]) < dr2(partner,coll[k])]
    if not pairs:
        return None
    d,k = min(pairs)
    return k if d < 0.1**2 else None

for i,event in enumerate(events):
    stat["events"] += 1
    run = event.eventAuxiliary().run()
    event.getByLabel("TriggerResults", "", "HLT", results)
    tr = results.product()
    if run not in runs:
        names = event.object().triggerNames(tr)
        menus[run] = {re.sub(r"_v\d+$","",str(names.triggerName(k))): k for k in range(tr.size())}
        runs.add(run)
    accept = [bool(tr.accept(menus[run][p])) for p in hlt]
    for k,v in zip(hlt,accept):
        stat[k] += int(v)
    if (isY and not accept[2]) or (isDM and not accept[3]):
        continue
    stat["reference_events"] += 1
    if isMini:
        event.getByLabel("slimmedPatTrigger",trig)
        objs = trig.product()
        found = collections.defaultdict(set)
        for k, obj in enumerate(objs):
            obj.unpackFilterLabels(event.object(),tr)
            for f in obj.filterLabels():
                f = str(f)
                if f in need:
                    found[f].add(k)
        chain = [[found[t] for t in tt] for tt in labels]
        stat["dimuon_ref_keys"] += len(found[ymfilter if isY else zref])
        stat["dimuon_tag_keys"] += len(found[ztag])
        if stat["reference_events"] in [1,100,1000]:
            print("MiniAOD reference events", stat["reference_events"], dict(stat),flush=True)
    else:
        event.getByLabel("hltTriggerSummaryAOD","","HLT",trig)
        ev = trig.product()
        objs = ev.getObjects()
        chain = [[keys(ev,t) for t in tt] for tt in tags]
    for name, arr, decision in zip(hlt,chain,accept):
        for j, ids in enumerate(arr):
            stat[name+"_"+stages[j]+"_keys"] += len(ids)
            if j:
                stat[name+"_out_of_order"] += len(ids - arr[j-1])
        stat[name+"_filter_path_disagreement"] += int(bool(arr[-1]) != decision)
    stat["events_pre"] += int(any(x[0] for x in chain))
    stat["events_final"] += int(any(accept[:2]))
    if not any(x[0] for x in chain):
        continue
    if isMini:
        event.getByLabel("slimmedMuons",muons)
    else:
        event.getByLabel("muons","","RECO",muons)
    reco = muons.product()
    good = [m for m in reco if m.isPFMuon() and (m.isGlobalMuon() or m.isTrackerMuon())
            and abs(m.eta()) < 2.4 and m.pt() > 3]
    ykeys = (found[ymfilter] if isMini else keys(ev,yref)) if isY else set()
    best = []
    for a in good:
        if not (26 < a.pt() < 56):
            continue
        for b in good:
            if a.charge()*b.charge() >= 0:
                continue
            mass = (a.p4()+b.p4()).M()
            if isY:
                if not 8.5 < mass < 11.5 or a.pt() <= b.pt():
                    continue
                if match(a,objs,ykeys,b) is None or match(b,objs,ykeys,a) is None:
                    continue
            else:
                if not 81 < mass < 101 or b.pt()<29 or dr2(a,b)<0.3**2:
                    continue
                if isDM:
                    if b.pt() < 33 or match(b,objs,found[ztag],a) is None:
                        continue
                    if match(a,objs,found[zref],b) is None or match(b,objs,found[zref],a) is None:
                        continue
                elif not any(fired and match(b,objs,leg[-1],a) is not None
                           for fired,leg in zip(accept,chain)):
                    continue
            best.append((abs(mass-(9.46 if isY else 91.19)), -b.pt(), a,b))
    if not best:
        continue
    _,_,probe,partner = min(best, key=lambda pair:pair[:2])
    if not isY and len(best)>1:
        # Retain both probe assignments in a two-tag Z event.
        probes = [(a,b) for _,_,a,b in best] if len(good)==2 else [(probe,partner)]
    else:
        probes = [(probe,partner)]
    for a,b in probes:
        ids = [match(a,objs,leg[0],b) for leg in chain]
        if all(k is None for k in ids):
            continue
        for j,s in enumerate(stages):
            passed = [k is not None and k in leg[j] and (j!=3 or fired)
                      for k,leg,fired in zip(ids,chain,accept)]
            stat["probe_"+s] += int(any(passed))
            stat["probe_"+s+"_both"] += int(all(passed))
        stat["probes_with_event_iso_OR"] += int(any(accept[:2]))
        stat["probe_on_other_leg_rescue"] += int(all(k is not None for k in ids) and sum(passed)==1)

out = {"sample":kind,"runs":sorted(runs),"filters":labels,"counts":dict(stat)}
print(json.dumps(out,indent=2))
with open(output,"w") as file:
    json.dump(out,file,indent=2)
    file.write("\n")
