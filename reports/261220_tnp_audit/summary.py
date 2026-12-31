"""Build published inventory and resource tables from the saved audit evidence."""
from collections import defaultdict
from pathlib import Path
import csv, json, statistics

def write(path, records):
    with open(path, "w", newline="") as f:
        writer=csv.DictWriter(f,fieldnames=list(records[0]))
        writer.writeheader()
        writer.writerows(records)

eos = [json.loads(l) for l in Path("eos.jsonl").read_text().splitlines()]
assert not [x for x in eos if x["type"]=="error"]
inventory=[]
branches={r["path"]:r for r in eos if r["type"]=="branch"}
for r in eos:
    if r["type"]!="dataset":
        continue
    b=branches.get(r["example"],{})
    if "AODs" not in r["path"]:
        assert b["stats"]["Track_pt"][2]==0
    inventory.append(dict(location="CERN EOS",product="UL16 TnP" if "newIso" in r["path"] else
        ("2017G lowPU TnP" if "LowPU" in r["path"] else "AOD cache, excluded"),
        path=r["path"],files=r["n"],bytes=r["bytes"],empty=r["empty"],job_logs=r["logs"],recovery_names=r["recoveries"],
        example=r["example"],events_checked=b.get("check",""),min_track_pt_GeV=b["stats"]["Track_pt"][1] if b else "",
        tracks_3_to_8=b["stats"]["Track_pt"][2] if b else "",muons_3_to_8=b["stats"]["Muon_pt"][2] if b else ""))
for r in csv.DictReader(open("bytag.tsv"),delimiter="\t"):
    inventory.append(dict(location="SubMIT",product={"TnP5":"2017G lowPU TnP","wmass":"v9 analysis",
                       "mini":"MiniAOD","zmass":"v15 calibration" if "TkAl" in r["path"] else "v15 analysis"}[r["type"]],
                       **{k:r[k] for k in ["path","files","bytes","empty","example"]}))
write("inventory.csv",inventory)
catalog=json.loads(Path("catalog.json").read_text())
parents=[]
for path,r in catalog.items():
    s=r["summary"][0]
    disk=[t for t in r["site"] if t["kind"]=="DISK"]
    tape=[t for t in r["site"] if t["kind"]=="TAPE"]
    full=[t["name"] for t in disk if t["nfiles"]>=s["nfiles"]]
    status="disk" if full else ("partial disk sites" if disk else "tape only" if tape else "unknown")
    parents.append(dict(dataset=path,events=s["nevents"],files=s["nfiles"],bytes=s["file_size"],status=status,
              full_disk_sites=" ".join(sorted(full)),disk_files_per_site=" ".join(sorted(t["name"]+"="+str(t["nfiles"]) for t in disk)),
              tape_files_per_site=" ".join(sorted(t["name"]+"="+str(t["nfiles"]) for t in tape))))
write("parents.csv",parents)
jobs=[r for r in eos if r["type"]=="job"]
assert all(r["events"]==r["output"] for r in jobs)
write("timing.csv",jobs)
groups=defaultdict(list)
for j in jobs:
    groups[j["group"]].append(j)
timings={}
for g,rows in groups.items():
    n=sum(r["events"] for r in rows)
    cpu=sum(r["TotalJobCPU"] for r in rows)
    slots=sum(r["NumberOfThreads"]*r["TotalJobTime"] for r in rows)
    timings[g.split("/")[-1]]=dict(jobs=len(rows),events=n,cpu=cpu/n,slots=slots/n)
    print(g.split("/")[-1],timings[g.split("/")[-1]])

def count(pat,excl=None):
    return [p for p in parents if p["dataset"].endswith(("/AOD","/AODSIM")) and pat in p["dataset"] and (not excl or excl not in p["dataset"])]
sm=count("/SingleMuon/")
dy=count("DYJetsToMuMu_H2ErratumFix_Tune")
pdf=count("PDFExt")
mu=count("/MuOnia/","WMass")
wm=count("/MuOnia/","21Feb")
y=count("/Upsilon","ext1")
ext=count("_ext1")
yn=count("/YnS")
costs=[]
for label,subset in [
    ("SingleMuon F–H",sm),("Z nominal",dy),("Z PDFExt",pdf),("Z + SingleMuon",sm+dy),
    ("Z + PDFExt + SingleMuon",sm+dy+pdf),("DY 10–50",count("M-10to50")),
    ("MuOnia standard",mu),("MuOnia WMass",wm),("Υ Pt5 base",y),("Υ Pt5 ext1",ext),("Υ Pt5 base + ext1",y+ext),
    ("YnS inclusive",yn),("MuOnia + Υ Pt5 base",mu+y),("MuOnia + Υ Pt5 base + ext1",mu+y+ext),
    ("MuOnia + YnS",mu+yn)]:
    n=sum(r["events"] for r in subset)
    b=sum(r["bytes"] for r in subset)
    costs.append(dict(sample=label,events=n,input_TB=round(b/1e12,3),cpu_h_200ms=round(n*.2/3600),cpu_h_300ms=round(n*.3/3600)))
    print(label,n,round(b/1e12,3),round(n*.2/3600),round(n*.3/3600))
write("costs.csv",costs)
