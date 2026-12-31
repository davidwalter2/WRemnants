import sys
import numpy as np
from rabbit import inputdata

f = sys.argv[1]
indata = inputdata.FitInputData(f)
sumw = np.asarray(indata.sumw)
sumw2 = np.asarray(indata.sumw2)
norm = np.asarray(indata.norm)

print(f"shapes: sumw {sumw.shape}, sumw2 {sumw2.shape}, norm {norm.shape}")
print(f"procs: {list(indata.procs)}")
print(f"nbins total: {sumw.shape[0]}")
print()
print("=== per-process diagnostics (full-mode BBB sees each (bin, proc)) ===")
hdr = (
    f"  {'proc':30s}  {'sumw=0':>8}  {'sumw2=0':>8}  {'sumw<0':>8}  "
    f"{'norm<0':>8}  {'norm=0':>8}  {'masked':>15}"
)
print(hdr)
for ip, proc in enumerate(indata.procs):
    if isinstance(proc, bytes):
        proc = proc.decode()
    sw, sw2, nn = sumw[:, ip], sumw2[:, ip], norm[:, ip]
    masked = (sw == 0) | (sw2 == 0)
    print(
        f"  {proc:30s}  {int((sw==0).sum()):>8}  {int((sw2==0).sum()):>8}  "
        f"{int((sw<0).sum()):>8}  {int((nn<0).sum()):>8}  {int((nn==0).sum()):>8}  "
        f"{int(masked.sum()):>6}/{len(sw):>6}"
    )

mask = (sumw == 0) | (sumw2 == 0)
kstat = np.where(mask, 1.0, sumw**2 / np.where(sumw2 == 0, 1.0, sumw2))
ku = kstat[~mask]
if len(ku):
    print()
    print("=== kstat (per-bin per-proc) for non-masked entries ===")
    print(f"  count={len(ku)}  min={ku.min():.4g}  max={ku.max():.4g}  median={np.median(ku):.4g}")
    print(f"  kstat<1e-6: {int((ku<1e-6).sum())}")
    print(f"  kstat<1e-3: {int((ku<1e-3).sum())}")
    print(f"  kstat<1:    {int((ku<1).sum())}")
