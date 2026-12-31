from pathlib import Path

base = Path("/ceph/submit/data/group/cms/store/group/zmass/NanoAOD")
patterns = dict(
    K="SingleKGun*/*Block0*v1p4",
    Pi="SinglePiGun*/*Block0*v1p4",
    J="JPsiToMuMu_Pt*to*/*MuMuMC*v1p2",
    Y="Upsilon_Multi*/*MuMuMC*v1p2",
    W="W*JetsToMuNu*Fix_Tune*/*v1p0",
    Z="DYJetsToMuMu_H2*Fix_Tune*/*v1p0",
)
if __name__ == "__main__":
    import uproot

    for k, v in patterns.items():
        for d in sorted(base.glob(v)):
            f = next(d.rglob("*.root"))
            t = uproot.open(f)["Events"]
            print(k, f, t.num_entries, flush=True)
            if k in ["K", "J", "W"]:
                print(
                    " ".join(
                        x
                        for x in t.keys()
                        if any(i in x.lower() for i in ["cvh", "pixel", "genpart", "genidx"])
                        or x.endswith("_pt")
                    )[:2000],
                    flush=True,
                )
