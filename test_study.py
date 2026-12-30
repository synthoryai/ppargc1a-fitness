import hashlib
import unittest
from xml.etree import ElementTree as ET

import numpy as np

import study


class FitnessTests(unittest.TestCase):
    def test_subseries_source_beats_misleading_title(self):
        x = ET.fromstring('<Sample><Source>trained</Source><Platform-Ref ref="x"/>'
                          '<Characteristics tag="oxygen">5</Characteristics></Sample>')
        self.assertEqual(study.measures(x, "trained", "x", ["oxygen"]), [5])
        with self.assertRaises(ValueError):
            study.measures(x, "resting", "x", ["oxygen"])
        ET.SubElement(x, "Characteristics", tag="oxygen").text = "3"
        with self.assertRaises(ValueError):
            study.measures(x, "trained", "x", ["oxygen"])

    def test_roster_reordering(self):
        digest = hashlib.sha256(b"first\nsecond").hexdigest()
        with self.assertRaises(ValueError):
            study.check_order(["second", "first"], digest)

    def test_direct_relative_endpoint_and_scale_disagreement(self):
        values = np.ones((6, 2, 3)) * [40, 3, 75]
        values[:, 1, 0] += [1, 0, 1, -2, -4, -3]
        values[:, 1, 1] += [0, .1, .2, .1, .4, .5]
        record = dict(feature="g", visits=["baseline", "followup"], rna_log2=[[3, k] for k in range(6)])
        answer = study.analyze(record, "g", values)
        self.assertLess(answer["r"], 0)
        self.assertGreater(answer["r_absolute"], 0)
        self.assertEqual(answer["same_listed_mass"], 6)
        self.assertEqual(answer["baseline_over_one_pct"], 0)
        self.assertEqual(answer["followup_over_one_pct"], 6)
        self.assertAlmostEqual(answer["mean_rna"], -.5)
        for changed in (dict(visits=["followup", "baseline"]), dict(feature="other"),
                        dict(rna_log2=[[1, 1]] * 6)):
            with self.assertRaises(ValueError):
                study.analyze(record | changed, "g", values)

    def test_strict_margin_and_influence(self):
        good = dict(r=.5, ci_low=.01, ci_high=.9, loo_min=.01)
        self.assertEqual(study.decide([good, good]), "Supported as a pilot signal")
        self.assertEqual(study.decide([good, good | dict(loo_min=0)]), "Inconclusive")
        weak = good | dict(r=0, ci_low=-.5, ci_high=.5)
        self.assertEqual(study.decide([weak, good]), "Inconclusive")
        self.assertTrue(study.decide([weak | dict(ci_high=.49), good]).startswith("Weakened"))
