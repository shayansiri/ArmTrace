import unittest

import numpy as np

from armtrace import ROOT, read_trace, settling_time


class TestTraces(unittest.TestCase):
    def test_brief_crossing_is_not_settling(self):
        time = np.array([0, .1, .2, .5, .6])
        force = np.array([0, 20, 21, 20, 20])
        self.assertEqual(settling_time(time, force, 20, .4), .5)
        self.assertIsNone(settling_time(time[:3], force[:3], 20, .4))

    def test_contact(self):
        time, force = read_trace(ROOT / "force_control_Bc320.csv", 11)[:2]
        self.assertEqual(time[-1], 3)
        self.assertAlmostEqual(force[-1], 20, places=6)
        self.assertAlmostEqual(settling_time(time, force, 20, .4), .665, places=3)

    def test_same_target_and_start(self):
        pd, gravity = [read_trace(ROOT / f"run_{i}.csv", 13) for i in (1, 2)]
        np.testing.assert_allclose(pd[1:7, 0], gravity[1:7, 0])
        for run in (pd, gravity):
            np.testing.assert_allclose(run[3] + run[-1], .2, atol=1e-4)
        self.assertGreater(abs(pd[-1, -1]), 2)
        self.assertLess(abs(gravity[-1, -1]), 1e-6)
