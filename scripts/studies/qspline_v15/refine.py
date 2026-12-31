"""Check sensitivity of low-pT comparisons to finer pT and eta matching."""

import compare as core
import json
import numpy as np

core.pt = np.arange(1.0, 12.01, 0.125)
core.ranges = [1, 3, 5, 8, 12]
core.neta = 96
core.nc = (len(core.pt) - 1) * core.neta * 2
x = core.read("J")
y = core.read("Y")
rows = core.compare("J", "Y", x, y)
(core.out / "finer.json").write_text(json.dumps(rows, indent=2))
