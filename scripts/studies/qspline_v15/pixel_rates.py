"""Compare pixel multiplicities for matched W/Z muons in overlapping kinematics."""

from fit import data, np, out, extension

rates = {}
for version in ["v9", "v15"]:
    for sample in ["W", "Z"]:
        counts = np.zeros((2, 2, 2), dtype=int)
        if version == "v9":
            keys = ["Wplusmunu", "Wminusmunu"] if sample == "W" else ["Zmumu"]

            def shards():
                for k in keys:
                    with np.load(
                        out.parents[2]
                        / "WMassAnalysis/muon_response_training/261205_fullWZ"
                        / f"{k}_0000.npz"
                    ) as z:
                        yield z["genpt"], z["geneta"], z["npix"]

        else:

            def shards():
                for i, x in data(sample):
                    yield x[:, 0], x[:, 1], x[:, 3]

        for p, e, b in shards():
            sel = (p >= 10) & (p < 60) & (abs(e) < 2.4)
            np.add.at(
                counts,
                (
                    (p[sel] >= 26).astype(int),
                    (abs(e[sel]) >= 1.6).astype(int),
                    (b[sel] > 0).astype(int),
                ),
                1,
            )
        rates[version + sample] = counts
        print(version, sample, counts.tolist(), flush=True)
np.savez(extension / "pixel_rates.npz", **rates)
