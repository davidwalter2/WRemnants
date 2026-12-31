from fit import lr, np, out
from pathlib import Path

z = lr.ResponseModel("wremnants-data/data/calibration/muon_response_quantile_splines.npz")
print(z.z.get("meta", ""), flush=True)
for typ in ["pix", "nopix"]:
    r = z.z[z.key(typ) + "prange"]
    print(typ, r.min((0, 1)), r.max((0, 1)))
bins = [0, 9, 10, 15, 20, 26, 60, 65, 70, 75, 80, 85, 100, 200, 1e6]
acc = np.zeros((len(bins) - 1, 3))
for k in ["Wplusmunu", "Wminusmunu", "Zmumu"]:
    f = out.parents[2] / "WMassAnalysis/muon_response_training/261205_fullWZ" / f"{k}_0000.npz"
    x = np.load(f)
    sel = x["mediumid"] & x["isglobal"] & (x["pfreliso04"] < 0.15)
    p = x["genpt"][sel]
    i = z.eta_bin(x["geneta"][sel])
    j = (x["gencharge"][sel] > 0).astype(int)
    r = x["recopt_nom"][sel]
    high = np.where(x["npix"][sel] > 0, 80.5, z.z[z.key("nopix") + "prange"][i, j, 1])
    acc += np.stack([np.histogram(r[a], bins)[0] for a in [slice(None), p < 9.5, p > high]], axis=1)
    print(k, sel.sum(), flush=True)
np.savetxt(out / "extension/v9.txt", np.column_stack([bins[:-1], acc]), fmt="%d")
