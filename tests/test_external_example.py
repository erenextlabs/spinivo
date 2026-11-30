import json
import os
import subprocess
import sys
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from spinivo.readers.model import RawFID
from tests.integral_fixtures import ANCHORS, CARRIER_PPM, NOISE_BOUNDS_HZ
from tests.test_cli import write_synthetic_bruker
from tests.test_readers import FIXTURES, PROJECT


def write_external_example(root):
    case = json.loads((FIXTURES / "external_calibration_cases.json").read_text(encoding="utf-8"))
    assay, transfer = case["assay"], case["illustrative_transfer"]
    settings = transfer["runs"]
    frequency = settings["observe_frequency_mhz"]
    width, points = settings["spectral_width_hz"], settings["complex_points"]
    time = np.arange(points) / width
    # Use the same noise-free line and baseline anchors for both FIDs so the measured area ratio
    # comes from the fixture amplitudes. The noise window contains only the wings.
    fid = sum(2 * area * np.exp(np.pi * (-fwhm + 2j * center) * time)
              for center, area, fwhm in ((0, 1, 1), *ANCHORS))
    pair_file = root / "pair.json"
    pair_file.write_text(json.dumps(transfer["pair"]), encoding="utf-8")
    data = {
        "schema": "spinivo.assay/1", "mode": "external_calibration", "assay_id": "synthetic-external-passing",
        **{name: assay[name] for name in ("N_a", "N_s", "c_s_route", "R_relative_u", "R_u_source", "correlations", "k")},
        "quantities": {name: assay[name] for name in ("m_s", "w_s", "M_s", "V_s", "M_a", "V_a", "m_a", "K", "D")},
        "pair": {**transfer["pair"], "source": pair_file.name},
        # The synthetic Bruker writer uses NC=0. The fixture's unity reader scale still applies.
        "scale": {"direction": "sample/calibrant", "S": transfer["S"], "gains": transfer["S_gains"],
                  "storage_scales": ["NC=0", "NC=0"]},
        "signals": {},
    }
    for role in ("sample", "calibrant"):
        run = assay[role]
        raw = RawFID(
            vendor="synthetic", source=root / role, nucleus="1H", carrier_ppm=CARRIER_PPM,
            observe_frequency_mhz=frequency, spectral_width_hz=width, complex_points=points,
            acquisition_time_s=settings["acquisition_time_s"], relaxation_delay_s=settings["relaxation_delay_s"],
            pulse_width_us=10, flip_angle_deg=None, pulse_90_us=None, scans=run["scans"], dummy_scans=0,
            receiver_gain=run["receiver_gain"], temperature_k=run["temperature"] + 273.15,
            pulse_program=run["pulse_sequence"], digital_filter=None, intensity_note="Synthetic example",
            fid=run["area"] * fid, source_fields={}, missing=(),
        )
        write_synthetic_bruker(raw.source, raw)
        data[role] = {
            "file": role, "run_id": run["run_id"], "preparation_id": run["preparation_id"],
            "noise_bounds_ppm": [CARRIER_PPM + hz / frequency for hz in NOISE_BOUNDS_HZ],
            "reference": {"shift_ppm": 0, "source": "Synthetic carrier"},
            "recovery": {"calibrated_flip_angle_deg": settings["calibrated_flip_angle_deg"],
                         "calibration_source": "Illustrative pulse log", "extra_recovery_s": 0},
            "conditions": {
                **{name: value for name, value in run.items() if name not in ("run_id", "preparation_id", "area")},
                **{name: value for name, value in settings.items()
                   if name not in ("storage_scale", "calibrated_flip_angle_deg")},
                "reader_scale_source": "Synthetic Bruker storage",
            },
        }
        name, = assay[f"{role}_signals"]
        data["signals"][role] = [{
            "name": name, "bounds_ppm": [CARRIER_PPM + hz / frequency for hz in (-50, 50)],
            "t1_s": 2.0, "t1_source": "Illustrative T1 log",
            "evidence": {
                "target_lines": [{"ppm": CARRIER_PPM, "area": run["area"], "fwhm_hz": 1}],
                "target_source": "Synthetic singlet", "foreign_source": "Synthetic line recipe",
                "satellite_convention": "absent", "satellite_source": "Synthetic line recipe",
            },
        }]
    record = root / "record.json"
    record.write_text(json.dumps(data), encoding="utf-8")
    return record, transfer["expected"]


def assess_example(record, *args):
    return subprocess.run(
        [sys.executable, "-m", "spinivo", "assess", str(record), *args], cwd=PROJECT, timeout=30,
        env={**os.environ, "PYTHONPATH": "src"}, capture_output=True, text=True,
    )


class ExternalExampleTests(unittest.TestCase):
    def assess(self, record, *args):
        result = assess_example(record, *args)
        self.assertEqual((result.returncode, result.stderr), (0, ""), result.stdout)
        return result.stdout

    def test_passing_external_example_and_missing_pair(self):
        root = Path(self.enterContext(TemporaryDirectory()))
        record, expected = write_external_example(root)
        lines = self.assess(record).splitlines()
        self.assertEqual(lines[0], "synthetic-external-passing (external_calibration, external_calibration mode): pass")
        self.assertIn("    Purity = 97.35 %, u_c = 0.66 %", lines)
        original = self.assess(record, "--format", "json")
        passing = json.loads(original)
        self.assertEqual((passing["status"], passing["reasons"]), ("pass", []))
        for actual, value in ((passing["purity"]["value"], expected["purity"]),
                              (passing["method_report"]["u_c"], expected["standard_u"])):
            self.assertAlmostEqual(actual, value, delta=1e-9 * value)

        saved = record.read_text(encoding="utf-8")
        data = json.loads(saved)
        del data["pair"]
        record.write_text(json.dumps(data), encoding="utf-8")
        lines = self.assess(record).splitlines()
        self.assertIn("  Checked purity: cannot be assessed", lines)
        self.assertIn("    pair record is missing", lines)
        blocked = json.loads(self.assess(record, "--format", "json"))
        self.assertEqual((blocked["status"], blocked["reasons"]), ("cannot be assessed", ["pair record is missing"]))
        self.assertIsNone(blocked["purity"]["value"])
        method, passing_method = blocked["method_report"], passing["method_report"]
        self.assertIsNone(method["purity"]["value"])
        self.assertIsNone(method["u_c"])
        for name in ("runs", "capture_pairs", "baseline_shape"):
            self.assertEqual(blocked[name], passing[name])
        for name in ("prerequisites", "J_a", "J_s", "R", "c_s"):
            self.assertEqual(method[name], passing_method[name])

        record.write_text(saved, encoding="utf-8")
        self.assertEqual(self.assess(record, "--format", "json"), original)
