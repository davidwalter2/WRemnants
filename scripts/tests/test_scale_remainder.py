"""The nonprompt normalization varies only the pairs that are not in the prompt histogram."""

import hist
import numpy as np

from wremnants.postprocessing.rabbit_helpers import scale_remainder


def _h(values):
    h = hist.Hist(hist.axis.Regular(3, 0, 3, name="pt"), storage=hist.storage.Weight())
    h.values()[...] = values
    return h


def test_only_the_nonprompt_part_is_scaled():
    other, prompt, nonprompt = (np.array(x) for x in ([1, 1, 1], [4, 0, 2], [0, 3, 2]))
    # the group members that are not varied enter both histograms with their nominal
    var = scale_remainder(
        _h(other + prompt), _h(other + prompt + nonprompt), scale=1.5
    )
    np.testing.assert_allclose(var.values(), other + prompt + 1.5 * nonprompt)
