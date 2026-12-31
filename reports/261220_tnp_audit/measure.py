"""Collect the bounded cmsRun timing trials and verify the probe content in the same events."""
import json
from pathlib import Path
import xml.etree.ElementTree as ET
import awkward as ak
import uproot

work = Path("/ceph/submit/data/user/d/david_w/WMassAnalysis/261220_tnp_audit")
def measure(path):
    report = ET.parse(path/"report.xml")
    assert not report.findall(".//FrameworkError")
    metrics = {m.get("Name"):m.get("Value") for m in report.findall(".//Metric")}
    n = sum(int(x.text) for x in report.findall("./InputFile/EventsRead"))
    file = path/"probe.root"
    row = dict(sample=path.parent.name, selection=path.name, events=n, file_size=file.stat().st_size,
               cpu=float(metrics["TotalJobCPU"]), loop_cpu=float(metrics["TotalLoopCPU"]),
               wall=float(metrics["TotalJobTime"]), rss=float(metrics["PeakValueRss"]),
               source=report.findtext("./InputFile/PFN"))
    with uproot.open(file,handler=uproot.source.file.MemmapSource) as f:
        t = f['Events']
        assert t.num_entries==n
        row['compressed']=sum(br.compressed_bytes for br in t.values(recursive=False))
        row['tracks_compressed']=sum(br.compressed_bytes for br in t.values(recursive=False)
                                    if br.name.startswith(('Track_','PF_','Lost_')))
        for k in ('Track_pt','MergedStandAloneMuon_pt','Muon_pt','PF_pt','Lost_pt'):
            if k in t:
                a=ak.flatten(t[k].array())
                row[k] = [len(a), round(float(ak.min(a)),4), int(ak.sum((a>=3)&(a<5)))]
        row['trigger']={k:int(ak.sum(t[k].array())) for k in t.keys() if k.startswith('HLT_Mu7p5_') and 'Upsilon' in k}
        if 'Track_pt' in t:
            assert all(k in t for k in ['Track_extraIdx','Muon_innerTrackExtraIdx','Muon_looseId','Muon_dz','Muon_standaloneExtraIdx'])
            assert (row['Track_pt'][2]>0) == (path.name=='2')
        else:
            assert 'Muon_looseId' in t and row['PF_pt'][2]>0
        ids=set(zip(*(t[k].array(library="np") for k in ('run','luminosityBlock','event'))))
    print(path.relative_to(work),n,row['loop_cpu']/n,row['compressed']/n,row.get('Track_pt'),row.get('PF_pt'),row['trigger'])
    return row,ids

if __name__ == "__main__":
    results=[]
    for s in ['SingleMuon','DY','MuOnia']:
        entries=[]
        for cut in ['2','15']:
            row,ids=measure(work/'paired'/s/cut)
            assert row['events']==1000
            results.append(row)
            entries.append(ids)
        assert entries[0]==entries[1] and len(entries[0])==1000
    for s in ['SingleMuon','DY']:
        row,_=measure(work/'mini_timed'/s)
        assert row['events']==3000
        results.append(row)
    Path("pilot.json").write_text(json.dumps(results,indent=1)+"\n")
