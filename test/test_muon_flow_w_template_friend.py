"""Exercise sparse W friend entrant, exit, bin migration and candidate swap."""
import sys
import unittest
from pathlib import Path

import numpy as np


class TemplateFriendTest(unittest.TestCase):
    def test_per_variation_candidate_and_bin(self):
        sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts/studies"))
        try:
            from muon_flow_w_rdf_cache import selected_view
        finally:
            sys.path.pop(0)
        # Variance goes to zero in mode 0. The selected unsupported object
        # returns to raw pT. The fourth event switches original candidate.
        d = dict(entry=np.array([0, 1, 2, 2, 3, 3]), pt=np.array([25.9, 26.9, 40, 14.9, 27, 14]),
                 raw_pt=np.array([26.2, 27.1, 40, 15.1, 14, 27]), eta=np.zeros(6),
                 charge=np.ones(6), fold=np.zeros(6), w_good=np.array([1, 1, 1, 0, 1, 1]),
                 w_other_veto=np.zeros(6), s2_nom=np.full(6, 0.001), delta_s2=np.zeros((6,72)))
        d["delta_s2"][:, 0]=-d["s2_nom"]
        starts, mu, bins, _ = selected_view(d,np.array([False,False,True,False,False,False]))
        np.testing.assert_array_equal(starts,[0,1,2,4])
        np.testing.assert_array_equal(mu[:,72],[-1,1,2,4])
        np.testing.assert_array_equal(mu[:,0],[0,1,-1,5])
        np.testing.assert_array_equal(mu[:,1],mu[:,72])
        np.testing.assert_array_equal(bins[:,0] >= 0,mu[:,0]>=0)
        self.assertEqual(bins[1,0],bins[1,72]+1)


if __name__ == "__main__":
    unittest.main()
