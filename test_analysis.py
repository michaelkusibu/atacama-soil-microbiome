import unittest
import numpy as np
import analysis as a


class TestRichness(unittest.TestCase):
    def test_two_of_three(self):
        self.assertAlmostEqual(a.expected([2, 1], 2), 5/3)

    def test_full_depth(self):
        self.assertEqual(a.expected([5, 1, 4], 10), 3)

    def test_insufficient_depth(self):
        self.assertTrue(np.isnan(a.expected([3], 4)))

    def test_snapshot(self):
        samples, counts = a.load_counts()
        self.assertEqual(len(samples), 61)
        samples["reads"] = list(map(sum, counts))
        frame, sites = a.summarize(samples, counts, 150)
        self.assertEqual(frame.status.value_counts().to_dict(),
                         {"used": 45, "low reads": 13, "missing RH": 3})
        self.assertEqual(sites.site.nunique(), 15)
        self.assertEqual(len(sites), 15)
        self.assertAlmostEqual(a.rho(sites), 0.409, places=3)
