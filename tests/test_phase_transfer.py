import unittest
from dataclasses import replace
from math import inf, nan
from unittest.mock import patch

import numpy as np

from spinivo import read
from spinivo.integral_checks import check_region_stability
from spinivo.measurement import measure_region
from spinivo.processing import QUANTITATIVE_SETTINGS, ProcessingSettings, integrate, process
from tests.integral_fixtures import make_raw, ppm_bounds
from tests.test_readers import JEOL


REGIONS = ((2.90, 3.01), (6.17, 6.28))
NOISE = (1.55, 1.85)
SETTINGS = ProcessingSettings(autophase_method="lineshape", smooth_baseline=True, pivot_ppm=4.25)


class PhaseTransferTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.raw = read(JEOL)

    def process(self, settings):
        return process(self.raw, settings, regions_ppm=REGIONS)

    def two_pass(self, settings):
        phase = self.process(replace(settings, lb_hz=settings.phase_lb_hz, phase_lb_hz=None))
        manual = replace(phase.settings, lb_hz=settings.lb_hz, autophase_method=None)
        return phase, self.process(manual)

    def assert_trace_matches(self, transferred, expected):
        np.testing.assert_allclose(transferred.data, expected.data, rtol=1e-10, atol=0)
        np.testing.assert_allclose(transferred.smooth_baseline_curve, expected.smooth_baseline_curve,
                                   rtol=1e-10, atol=0)
        np.testing.assert_allclose([integrate(transferred, bounds).area for bounds in REGIONS],
                                   [integrate(expected, bounds).area for bounds in REGIONS], rtol=1e-10, atol=0)
        self.assertEqual(transferred.smooth_baseline_fit, expected.smooth_baseline_fit)

    def test_matches_two_pass(self):
        for method, lb, phase_lb in (("lineshape", 0, 1), ("acme", 0, 1), ("acme", 1, 0)):
            with self.subTest(method=method, lb_hz=lb, phase_lb_hz=phase_lb):
                settings = replace(SETTINGS, autophase_method=method, lb_hz=lb, phase_lb_hz=phase_lb)
                phase, expected = self.two_pass(settings)
                transferred = self.process(settings)
                self.assert_trace_matches(transferred, expected)
                self.assertEqual(transferred.settings,
                                 replace(expected.settings, autophase_method=method, phase_lb_hz=phase_lb))
                self.assertEqual(transferred.lineshape_phase_fit, phase.lineshape_phase_fit)

    def test_acme_uses_broadened_peak_for_polarity(self):
        settings = replace(SETTINGS, autophase_method="acme", phase_lb_hz=1)
        # At -102 degrees the 1 Hz peak is negative and the 0 Hz peak is positive.
        with patch("spinivo.processing.autops", return_value=(None, (-102.0, 0.0))):
            phase, expected = self.two_pass(settings)
            transferred = self.process(settings)
            quantitative_phase = self.process(replace(settings, phase_lb_hz=None))
        self.assertEqual(phase.settings.p0_deg, 78.0)
        self.assertEqual(quantitative_phase.settings.p0_deg, -102.0)
        self.assertEqual(transferred.settings.p0_deg, 78.0)
        self.assert_trace_matches(transferred, expected)

    def test_invalid_phase_broadening(self):
        for lb in (nan, inf, -inf, -1):
            with self.subTest(phase_lb_hz=lb):
                with self.assertRaisesRegex(ValueError, "phase_lb_hz must be finite and nonnegative"):
                    self.process(replace(SETTINGS, phase_lb_hz=lb))
        with self.assertRaisesRegex(ValueError, "phase_lb_hz requires an autophase_method"):
            self.process(replace(SETTINGS, phase_lb_hz=0, autophase_method=None))

    def test_linewidth_and_phase_check_on_quantitative_trace(self):
        spectrum = self.process(replace(SETTINGS, phase_lb_hz=1))
        self.assertEqual(spectrum.settings.lb_hz, 0)
        for bounds in REGIONS:
            with self.subTest(bounds=bounds):
                measured = measure_region(spectrum, "fixture peak", bounds, NOISE)
                self.assertIsNone(measured.fwhm_reason)
                self.assertGreater(measured.fwhm_hz, 0)
                phase = check_region_stability(spectrum, bounds, raw=self.raw, noise_bounds_ppm=NOISE).phase
                self.assertIn(phase.status, ("pass", "flag"), phase.reason)
                self.assertIsNotNone(phase.value)
                self.assertTrue(phase.details)

    def phase_alias(self):
        raw = make_raw({"id": "phase_alias"}, ideal=True)
        size = 8192
        time = np.arange(size) / raw.spectral_width_hz
        lines = ((-1536, 1.0, 1.0), (1536, 1.0, 1.0), (0, 0.05, 50.0))
        fid = sum(amplitude * np.exp(np.pi * (-width + 2j * center) * time)
                  for center, amplitude, width in lines)
        raw = replace(raw, fid=fid, complex_points=size, acquisition_time_s=size / raw.spectral_width_hz)
        settings = ProcessingSettings(zero_fill_factor=1)
        clean = process(raw, settings)
        slope = 240.0
        ramp = -slope * clean.hz / clean.spectral_width_hz
        rotated = clean.data * np.exp(-1j * np.deg2rad(ramp))
        fid = np.fft.fft(np.fft.ifftshift(rotated)) / (size * clean.dwell_s)
        fid[0] *= 2  # Invert first-point half weighting.
        return replace(raw, fid=fid), settings, clean, slope

    def test_lineshape_rejects_phase_alias_inside_window(self):
        raw, settings, clean, slope = self.phase_alias()
        bounds = (1.11, 8.89)
        restored = process(raw, replace(settings, p1_deg=slope))
        self.assertAlmostEqual(integrate(restored, bounds).area, integrate(clean, bounds).area, places=12)
        # The rival ramps agree modulo 360 at the edges and oppose at the center.
        automatic = replace(settings, autophase_method="lineshape")
        with self.assertRaisesRegex(ValueError, "ambiguous phase"):
            process(raw, automatic, regions_ppm=(bounds,))

    def test_lineshape_checks_phase_alias_at_actual_integration_bounds(self):
        raw, settings, clean, _ = self.phase_alias()
        narrow = ((1.15, 1.17), (8.83, 8.85))
        wide = (1.11, 8.89)
        self.assertAlmostEqual(integrate(clean, wide).area, 1.0175, places=4)
        automatic = replace(settings, autophase_method="lineshape")
        for regions, profile in (
            (narrow, automatic),
            ((*narrow, wide), replace(automatic, smooth_baseline=True)),
            ((*narrow, wide), replace(automatic, baseline_windows_ppm=((0.2, 0.8), (9.2, 9.8)))),
        ):
            with self.subTest(regions=regions, settings=profile):
                spectrum = process(raw, profile, regions_ppm=regions)
                for bounds in narrow:
                    self.assertGreater(integrate(spectrum, bounds).area, 0)
                with self.assertRaisesRegex(ValueError, "ambiguous phase"):
                    integrate(spectrum, wide)
                result = check_region_stability(spectrum, wide)
                self.assertIsNone(result.nominal_area)
                self.assertEqual(result.phase.status, "cannot be assessed")
                self.assertIn("ambiguous phase", result.phase.reason)

    def test_small_edge_phase_disagreement_can_change_baseline_corrected_areas(self):
        raw = make_raw({"id": "rival_ramp"}, ideal=True)
        size, slope = 16384, 240.0
        time = np.arange(size) / raw.spectral_width_hz
        fid = sum(2 * np.exp(np.pi * (-8 + 2j * center) * time) for center in (-1536, 1536))
        raw = replace(raw, fid=fid, complex_points=size, acquisition_time_s=size / raw.spectral_width_hz)
        clean = process(raw, ProcessingSettings(zero_fill_factor=1))
        rotated = clean.data * np.exp(1j * np.deg2rad(slope * clean.hz / clean.spectral_width_hz))
        fid = np.fft.fft(np.fft.ifftshift(rotated)) / (size * clean.dwell_s)
        fid[0] *= 2
        rng = np.random.default_rng(1)
        fid += 0.001 * (rng.normal(size=size) + 1j * rng.normal(size=size))
        raw = replace(raw, fid=fid)
        regions = tuple(ppm_bounds((center - 30, center + 30)) for center in (-1536, 1536))
        settings = replace(QUANTITATIVE_SETTINGS, zero_fill_factor=1)
        spectrum = process(raw, settings, regions_ppm=regions)
        manual = replace(settings, autophase_method=None, phase_lb_hz=None)
        known = process(raw, replace(manual, p1_deg=slope), regions_ppm=regions)
        (p0, p1), = spectrum.lineshape_phase_fit.rival_ramps
        rival = process(raw, replace(manual, p0_deg=p0, p1_deg=p1), regions_ppm=regions)
        self.assertLess(spectrum.settings.p1_deg, 0)
        for bounds in regions:
            with self.subTest(bounds=bounds):
                area = integrate(spectrum, bounds).area
                self.assertLess(area / integrate(known, bounds).area, 0.96)
                change = abs(integrate(rival, bounds).area / area - 1)
                result = check_region_stability(spectrum, bounds, raw=raw, noise_bounds_ppm=ppm_bounds((-300, -100)))
                self.assertGreater(change, result.phase.limit)
                self.assertEqual(result.phase.status, "flag", result.phase.reason)
                self.assertAlmostEqual(result.phase.value, change, places=12)

    def test_none_matches_omitted_phase_broadening(self):
        settings = replace(SETTINGS, lb_hz=1)
        default = self.process(settings)
        explicit = self.process(replace(settings, phase_lb_hz=None))
        self.assertIsNone(default.settings.phase_lb_hz)
        np.testing.assert_array_equal(explicit.data, default.data)
        np.testing.assert_array_equal(explicit.smooth_baseline_curve, default.smooth_baseline_curve)
        self.assertEqual(explicit.lineshape_phase_fit, default.lineshape_phase_fit)
        self.assertEqual(explicit.smooth_baseline_fit, default.smooth_baseline_fit)
        # Areas from the default path before phase_lb_hz existed.
        np.testing.assert_allclose([integrate(default, bounds).area for bounds in REGIONS],
                                   [0.34859669436599183, 0.25871718794247456], rtol=1e-10, atol=0)
