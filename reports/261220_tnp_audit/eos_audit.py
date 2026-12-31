"""On lxplus with LCG_106, list EOS files, inspect Nano schema and sample CRAB metrics."""
from collections import defaultdict
from pathlib import Path
import json, random, subprocess, tarfile, xml.etree.ElementTree as ET
import awkward as ak
import uproot

base = Path("/eos/cms/store/cmst3/group/wmass/w-mass-13TeV")
high = base / "NanoAOD_TnP_v9/Tnp_NanoV9/TNP_newIso"
low = base / "TnPLowPU"
extra = high.parent / "AODs"
groups = defaultdict(dict)
for folder in [high, low, extra]:
    files = subprocess.check_output(["eos","find","-f","--size",str(folder)],text=True)
    for line in files.splitlines():
        name, size = line.rsplit(" size=", 1)
        p = Path(name)
        if "failed" in p.parts:
            continue
        group = folder if folder == extra else (p.parent.parent.parent if p.suffix==".gz" else p.parent.parent)
        if p.suffix in (".root",".gz"):
            groups[group][p] = int(size)

def emit(**kw):
    print(json.dumps(kw),flush=True)

def check_root(path):
    with uproot.open(str(path)) as f:
        tree = f["Events"]
        info = {}
        for branch in ["Track_pt","Muon_pt","MergedStandAloneMuon_pt","IsoTrack_pt"]:
            if branch not in tree:
                continue
            arr = ak.flatten(tree[branch].array(entry_stop=20000))
            info[branch] = [len(arr), float(ak.min(arr)) if len(arr) else None, int(ak.sum((arr>=3)&(arr<8)))]
        emit(type="branch", path=str(path), events=tree.num_entries, check=min(tree.num_entries,20000), stats=info)

def check_log(path, group):
    with tarfile.open(path) as tar:
        file = next(k for k in tar if k.name.endswith(".xml"))
        xml = ET.fromstring(tar.extractfile(file).read())
    metrics = {m.get("Name"):m.get("Value") for m in xml.findall(".//Metric")}
    vals = {k:float(metrics[k]) for k in ["TotalJobCPU","TotalJobTime","NumberOfThreads","PeakValueRss"]}
    ev = sum(int(n.text) for n in xml.findall("./InputFile/EventsRead"))
    output = sum(int(n.text) for n in xml.findall("./File/TotalEvents"))
    emit(type="job", group=str(group.relative_to(base)), job=str(path.relative_to(group)), events=ev, output=output,
         input=xml.findtext("./InputFile/LFN"), **vals)

for g,files in sorted(groups.items()):
    roots = sorted(f for f in files if f.suffix == ".root")
    logs = sorted(f for f in files if f.name.endswith(".log.tar.gz"))
    emit(type="dataset",path=str(g),n=len(roots),bytes=sum(files[p] for p in roots),
         empty=sum(not files[p] for p in roots),logs=len(logs),
         recoveries=sum("rest" in p.name for p in roots),example=str(roots[0]) if roots else None)
rng = random.Random(2016)
for g,files in sorted(groups.items()):
    roots = sorted(f for f in files if f.suffix==".root")
    if not roots or g==extra:
        continue
    try:
        check_root(roots[0])
    except Exception as e:
        emit(type="error",path=str(roots[0]),message=str(e))

for g, files in sorted(groups.items()):
    if high not in g.parents or not ("SingleMuon" in g.parts or "/DYJets" in str(g)):
        continue
    logs = sorted(f for f in files if f.name.endswith(".log.tar.gz"))
    for path in rng.sample(logs,min(25,len(logs))):
        try:
            check_log(path,g)
        except Exception as e:
            emit(type="error",path=str(path),message=str(e))
