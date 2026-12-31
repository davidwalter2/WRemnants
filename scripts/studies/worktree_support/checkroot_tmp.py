import sys, ROOT
f = ROOT.TFile.Open(sys.argv[1])
print("open:", bool(f) and not f.IsZombie(), "recovered:", f.TestBit(ROOT.TFile.kRecovered) if f else None)
t = f.Get("Events")
print("Events:", t.GetEntries() if t else None)
if t:
    n = t.GetEntries(); bad = 0
    for i in range(0, n, max(1, n // 50)):
        if t.GetEntry(i) <= 0: bad += 1
    print("sampled entries read ok:", bad == 0)
