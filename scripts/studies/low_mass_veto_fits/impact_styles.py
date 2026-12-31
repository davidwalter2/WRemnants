"""Use the WRemnants plot settings and shorten raw nuisance names in the available space."""
import re

from wremnants.utilities.styles.styles import impact_labels as standard_labels
from wremnants.utilities.styles.styles import nuisance_grouping  # noqa: F401


class Labels(dict):
    def get(self, key, default=None):
        if key in self:
            return self[key]
        scale = re.fullmatch(
            r"QCDscale(ZmumuLowMass|W|Z)(fine|inclusive)_PtV(\d+)_(\d+)helicity_(-?\d+)_(SymAvg|SymDiff)",
            key,
        )
        if scale:
            proc, bins, low, high, hel, mode = scale.groups()
            source = "DY<10" if proc == "ZmumuLowMass" else proc
            pt = f"{low}–{high}" if bins == "fine" else "incl."
            return f"{source} scales, {pt}, h={hel}, {mode[3:]}"
        prefix = "Resolution_correction_smearing_variation"
        if key.startswith(prefix):
            return "Resolution " + key[len(prefix):]
        return default


impact_labels = Labels(standard_labels)
impact_labels.update({
    "CMS_Quarkonia": "Υ combined",
    "QCDscaleZmumuLowMassMiNNLO": "Low-mass DY scales",
    "upsilon_unfolded": "Υ spectrum",
    "upsilon_iso_sf": "Υ isolation",
    **{f"CMS_Upsilon{i}S": f"Υ({i}S) rate" for i in range(1, 4)},
    **{f"upsilonUnfolded_eigen{i}": f"Υ spectrum ({i})" for i in range(325)},
    **{f"upsilonIsoSF_eigen{i}": f"Υ isolation ({i})" for i in range(31)},
})
