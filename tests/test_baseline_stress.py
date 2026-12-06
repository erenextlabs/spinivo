import subprocess
import sys
import unittest
from hashlib import sha256
from unittest.mock import patch

import numpy as np

from spinivo.integral_components import check_region
from spinivo.processing import QUANTITATIVE_SETTINGS
from tests import test_scoring
from tests.integral_fixtures import FIXTURES, SEEDS, load_cases, make_raw
from tools.baseline_stress import analytic_target_area, check_case, stress_cases

PROJECT = FIXTURES.parents[1]


class BaselineStressTests(unittest.TestCase):
    def test_clean_control(self):
        clean = next(case for case in stress_cases() if case["id"] == "clean_control")
        result = check_case(clean)
        with patch.object(test_scoring, "SETTINGS", QUANTITATIVE_SETTINGS):
            prepared, _ = test_scoring.prepare_fixture_v2([{**clean, "kind": "synthetic"}])
        self.assertEqual(result.evidence, prepared[clean["id"]]["components"])
        self.assertAlmostEqual(result.nominal_area / analytic_target_area(clean), 1, delta=0.005)
        self.assertEqual(result.status, "pass")
        self.assertIsNone(result.baseline.details.recovery.flag)

    def test_known_miss(self):
        cases = {case["id"]: case for case in stress_cases()}
        case = cases["hump_3pct_30hz_20hz"]
        frozen = next(case for case in load_cases()["cases"] if case["id"] == "local_baseline")
        np.testing.assert_array_equal(make_raw(case, SEEDS[0]).fid, make_raw(frozen, SEEDS[0]).fid)

        control, raised = check_case(cases["clean_control"]), check_case(case)
        extra = 100 * (raised.nominal_area - control.nominal_area) / analytic_target_area(case)
        self.assertAlmostEqual(extra, 3.007, delta=0.005)
        with patch.object(test_scoring, "SETTINGS", QUANTITATIVE_SETTINGS):
            prepared, _ = test_scoring.prepare_fixture_v2([frozen])
        row = prepared[frozen["id"]]
        frozen_result = check_region(
            row["spectrum"], row["bounds"], row["components"], raw=row["raw"], noise_bounds_ppm=row["noise_bounds_ppm"],
        )
        self.assertEqual(raised.evidence, frozen_result.evidence)
        reason = "Measured area exceeds the declared in-window target area by 2.6080% (limit 1.7%)"
        for result in (raised, frozen_result):
            self.assertEqual(result.status, "flag")
            self.assertEqual(result.flags, (("baseline", reason),))
            self.assertEqual((result.baseline.status, result.baseline.reason), ("flag", reason))
            self.assertIsNone(result.baseline.details.recovery.flag)

    def test_frozen_fixture_hash(self):
        digest = sha256((FIXTURES / "integral_cases.json").read_bytes()).hexdigest()
        self.assertEqual(digest, "a8d70433bd900b9a8e3280ea6edb4c64e961d203534a95b7d940ba611e63d951")

    def test_documented_table_matches_tool(self):
        completed = subprocess.run([sys.executable, "tools/baseline_stress.py"], cwd=PROJECT,
                                   capture_output=True, text=True, check=True, timeout=60)
        self.assertEqual(completed.stdout.splitlines()[0], "Synthetic development evidence. No accuracy claim.")
        doc = (PROJECT / "docs/baseline-stress.md").read_text(encoding="utf-8")
        _, start, rest = doc.partition("<!-- baseline-stress:start -->\n")
        table, end, _ = rest.partition("<!-- baseline-stress:end -->")
        self.assertTrue(start and end)
        self.assertEqual(table, completed.stdout)
