import unittest
from dataclasses import replace
from pathlib import Path

import numpy as np

from spinivo import RawFID, read
from spinivo.acquisition import SignalEvidence, SignalMeasurement, check_resolution, check_snr
from spinivo.integral_checks import check_region_stability
from spinivo.integral_components import ComponentEvidence, check_region
from spinivo.measurement import measure_region
from spinivo.processing import ProcessingSettings, integrate, process
from tests.test_readers import JEOL
from tools.compare_references import load_references


class MeasurementTests(unittest.TestCase):
    def setUp(self):
        self.rate = 24.0
        self.amplitude = 3.0
        size = 4096
        sw = 4096.0
        frequency = 200.0
        observe = 400.0
        carrier = 5.0
        time = np.arange(size) / sw
        fid = self.amplitude * np.exp((-self.rate + 2j * np.pi * frequency) * time)
        self.raw = RawFID(
            vendor="jeol", source=Path("synthetic"), nucleus="1H", observe_frequency_mhz=observe,
            spectral_width_hz=sw, carrier_ppm=carrier, complex_points=size, acquisition_time_s=size / sw,
            relaxation_delay_s=None, pulse_width_us=None, flip_angle_deg=None, pulse_90_us=None,
            scans=None, dummy_scans=None, receiver_gain=None, temperature_k=None, pulse_program=None,
            digital_filter={"digital_filter": False}, intensity_note="synthetic", fid=fid,
            source_fields={}, missing=(),
        )
        self.center = carrier + frequency / observe
        self.signal_bounds = (5.4, 5.6)
        self.noise_bounds = (0.5, 2.5)

    def test_lorentzian_width_position_and_signed_area(self):
        spectrum = process(self.raw)
        result = measure_region(spectrum, "analyte", self.signal_bounds[::-1], self.noise_bounds[::-1])
        integral = integrate(spectrum, self.signal_bounds)
        width = self.rate / np.pi
        self.assertEqual(result.name, "analyte")
        self.assertEqual(result.signal_bounds_ppm, self.signal_bounds)
        self.assertEqual(result.noise_bounds_ppm, self.noise_bounds)
        self.assertEqual(result.peak_ppm, self.center)
        self.assertEqual(result.area, integral.area)
        self.assertEqual(result.area_unit, integral.unit)
        self.assertAlmostEqual(result.fwhm_hz, width, delta=0.02 * width)
        self.assertIsNone(result.fwhm_reason)

    def test_smooth_baseline_removes_curvature_and_preserves_area_ratio(self):
        settings = ProcessingSettings(zero_fill_factor=1, smooth_baseline=True)
        grid = process(self.raw, replace(settings, smooth_baseline=False))
        peaks = 3 * np.exp(-0.5 * ((grid.hz - 200) / 4) ** 2) + 7.5 * np.exp(-0.5 * ((grid.hz - 1200) / 4) ** 2)
        desired = peaks + 0.25 + 0.002 * (grid.ppm - 5) ** 2
        fid = np.fft.fft(np.fft.ifftshift(desired)) / (grid.transformed_points * grid.dwell_s)
        fid[0] *= 2
        regions = (self.signal_bounds, (7.9, 8.1))
        spectrum = process(replace(self.raw, fid=fid), settings, regions_ppm=regions)
        first, second = [measure_region(spectrum, "line", bounds, self.noise_bounds) for bounds in regions]
        self.assertAlmostEqual(second.area / first.area, 2.5, delta=0.005 * 2.5)
        self.assertAlmostEqual(first.height, 3.0, delta=0.001)
        np.testing.assert_allclose(spectrum.data.real, peaks, atol=0.001, rtol=0)
        fit = spectrum.smooth_baseline_fit
        self.assertFalse(any(low <= center <= high for center, _ in fit.anchors for low, high in regions))
        for result, diagnostic in zip((first, second), fit.regions):
            self.assertEqual(result.area, integrate(spectrum, result.signal_bounds_ppm).area)
            self.assertEqual(result.baseline_region, diagnostic)
            self.assertTrue(all(distance > 0 for distance in diagnostic.anchor_distances_ppm))
            self.assertLess(abs(diagnostic.half_block_relative_change), 0.005)

    def test_height_noise_and_acquisition_checks(self):
        size = self.raw.complex_points
        rng = np.random.default_rng(42)
        sigma = 0.01
        fid = self.raw.fid + sigma * (rng.standard_normal(size) + 1j * rng.standard_normal(size))
        raw = replace(self.raw, fid=fid)
        spectrum = process(raw)
        result = measure_region(spectrum, "analyte", self.signal_bounds, self.noise_bounds)
        height = self.amplitude / self.rate
        # Half weighting the first point gives noise variance proportional to N - 3/4.
        noise_sd = sigma * np.sqrt(size - 0.75) * spectrum.dwell_s
        self.assertAlmostEqual(result.height, height, delta=0.1 * height)
        self.assertAlmostEqual(result.noise_sd, noise_sd, delta=0.1 * noise_sd)
        low, high = self.noise_bounds
        noise = spectrum.data.real[(low <= spectrum.ppm) & (spectrum.ppm <= high)]
        self.assertAlmostEqual(result.noise_sd, noise.std(ddof=1), places=16)
        stride = spectrum.settings.zero_fill_factor
        ppm, real = spectrum.ppm[::stride], spectrum.data.real[::stride]
        acquired_noise = real[(low <= ppm) & (ppm <= high)]
        acquired_noise_sd = acquired_noise[::-1].std(ddof=1)

        measurement = result.to_signal_measurement()
        self.assertEqual(measurement, SignalMeasurement(
            height=result.height, noise_sd=acquired_noise_sd, fwhm_hz=result.fwhm_hz,
            source=result.source, noise_bounds_ppm=self.noise_bounds,
            transformed_points=spectrum.transformed_points,
        ))
        signal = SignalEvidence(result.name, measurement=measurement)
        self.assertEqual(check_snr(raw, signal).status, "pass")
        self.assertEqual(check_resolution(raw, signal).status, "pass")

    def test_zero_filling_preserves_acquired_grid_noise(self):
        for size in (4095, 4096):
            with self.subTest(acquired_points=size):
                rng = np.random.default_rng(42)
                time = np.arange(size) / size
                fid = self.amplitude * np.exp((-self.rate + 2j * np.pi * 200) * time)
                fid += 0.01 * (rng.standard_normal(size) + 1j * rng.standard_normal(size))
                raw = replace(self.raw, fid=fid, spectral_width_hz=float(size), complex_points=size)
                settings = ProcessingSettings(reference_shift_ppm=20.0, reference_source="reference log")
                signal_bounds = tuple(bound + 20 for bound in self.signal_bounds)
                noise_bounds = tuple(bound + 20 for bound in self.noise_bounds)
                measurements, snrs = [], []
                for factor in (1, 2, 3):
                    spectrum = process(raw, replace(settings, zero_fill_factor=factor))
                    measured = measure_region(spectrum, "analyte", signal_bounds, noise_bounds)
                    measurements.append(measured.to_signal_measurement())
                    signal = SignalEvidence(measured.name, measurement=measurements[-1])
                    snrs.append(check_snr(raw, signal))
                self.assertEqual([snr.status for snr in snrs], ["pass"] * 3)
                for measurement, snr in zip(measurements[1:], snrs[1:]):
                    self.assertAlmostEqual(measurement.noise_sd, measurements[0].noise_sd, places=16)
                    self.assertAlmostEqual(snr.value, snrs[0].value, places=10)
                edge = measure_region(spectrum, "analyte", signal_bounds, (spectrum.ppm[-1], noise_bounds[0]))
                self.assertGreater(edge.noise_sd, 0)
                signal = SignalEvidence(edge.name, measurement=edge.to_signal_measurement())
                snr = check_snr(raw, signal)
                self.assertEqual((snr.status, snr.value), ("cannot be assessed", None))
                self.assertIn("outside the computed spectral grid", snr.reason)

    def test_roundoff_in_noise_window_cannot_qualify_snr(self):
        spectrum = process(self.raw)
        low, high = self.noise_bounds
        in_noise = (low <= spectrum.ppm) & (spectrum.ppm <= high)
        acquired = np.arange(spectrum.transformed_points) % spectrum.settings.zero_fill_factor == 0
        gaussian = np.random.default_rng(42).normal(0, 0.0001, in_noise.sum())
        for case in ("flat", "roundoff", "acquired flat", "Gaussian"):
            with self.subTest(case=case):
                data = spectrum.data.copy()
                data[in_noise] = 0.42
                if case == "roundoff":
                    data[np.flatnonzero(in_noise)[::2]] = np.nextafter(0.42, 1.0)
                if case in ("acquired flat", "Gaussian"):
                    data[in_noise] += gaussian
                    if case == "acquired flat":
                        data[in_noise & acquired] = 0.42
                result = measure_region(replace(spectrum, data=data), "analyte", self.signal_bounds,
                                        self.noise_bounds)
                signal = SignalEvidence(result.name, measurement=result.to_signal_measurement())
                snr = check_snr(self.raw, signal)
                self.assertGreater(result.fwhm_hz, 0)
                if case == "Gaussian":
                    self.assertEqual(snr.status, "pass")
                    self.assertAlmostEqual(signal.measurement.noise_sd, data[in_noise & acquired].real.std(ddof=1),
                                           places=16)
                else:
                    if case == "acquired flat":
                        self.assertGreater(result.noise_sd, 0)
                    else:
                        self.assertIsNone(result.noise_sd)
                    self.assertEqual((snr.status, snr.value), ("cannot be assessed", None))
                    self.assertIn("noise window", snr.reason.lower())

    def test_noise_window_outside_acquired_bins_reports_which_grid_failed(self):
        raw = replace(self.raw, fid=self.raw.fid[:-1], complex_points=4095)
        spectrum = process(raw, ProcessingSettings(zero_fill_factor=3))
        for low, status in ((spectrum.ppm[-1], "cannot be assessed"), (self.noise_bounds[0], "pass")):
            with self.subTest(low=low):
                result = measure_region(spectrum, "analyte", self.signal_bounds, (low, self.noise_bounds[1]))
                self.assertGreater(result.noise_sd, 0)
                self.assertIsNone(result.noise_sd_reason)
                snr = check_snr(raw, SignalEvidence(result.name, measurement=result.to_signal_measurement()))
                self.assertEqual(snr.status, status)
                if status == "pass":
                    self.assertGreater(snr.value, 0)
                else:
                    self.assertIsNone(snr.value)
                    self.assertIn("acquired FFT bins", snr.reason)

    def test_noise_window_wholly_outside_grid_reports_grid_reason(self):
        spectrum = process(self.raw)
        for bounds in ((-2.0, -1.0), (11.0, 12.0)):
            with self.subTest(bounds=bounds):
                result = measure_region(spectrum, "analyte", self.signal_bounds, bounds)
                self.assertIsNone(result.noise_sd)
                self.assertEqual(result.noise_sd_reason, "Noise window reaches outside the computed spectral grid")
                signal = SignalEvidence(result.name, measurement=result.to_signal_measurement())
                snr = check_snr(self.raw, signal)
                self.assertEqual((snr.status, snr.value, snr.reason),
                                 ("cannot be assessed", None, result.noise_sd_reason))

    def test_unavailable_noise_keeps_signal_measurements(self):
        spectrum = process(self.raw)
        for bounds, reason in (((5.5, 5.7), "overlaps"), ((5.6, 5.7), "overlaps"),
                               ((1.9999, 2.0001), "fewer than two"), ((-0.5, 2.5), "outside")):
            with self.subTest(bounds=bounds):
                result = measure_region(spectrum, "analyte", self.signal_bounds, bounds)
                self.assertIsNone(result.noise_sd)
                self.assertIn(reason, result.noise_sd_reason)
                self.assertGreater(result.height, 0)
                self.assertGreater(result.fwhm_hz, 0)

    def test_absent_noise_window_keeps_area_linewidth_and_provenance(self):
        spectrum = process(self.raw)
        measured = measure_region(spectrum, "analyte", self.signal_bounds, self.noise_bounds)
        result = measure_region(spectrum, "analyte", self.signal_bounds, None)
        self.assertEqual(result, replace(measured, noise_bounds_ppm=None, noise_sd=None,
                                         noise_sd_reason="Missing noise window", acquired_noise=None))
        self.assertGreater(measured.noise_sd, 0)
        self.assertGreater(result.fwhm_hz, 0)
        signal = SignalEvidence(result.name, measurement=result.to_signal_measurement())
        snr = check_snr(self.raw, signal)
        self.assertEqual((snr.status, snr.value, snr.reason), ("cannot be assessed", None, "noise_sd is missing"))
        measured_signal = SignalEvidence(measured.name, measurement=measured.to_signal_measurement())
        self.assertEqual(check_resolution(self.raw, signal), check_resolution(self.raw, measured_signal))

    def test_zero_width_signal_overlaps_noise(self):
        spectrum = process(self.raw)
        result = measure_region(spectrum, "analyte", (2.0, 2.0), self.noise_bounds)
        self.assertIsNone(result.noise_sd)
        self.assertEqual(result.noise_sd_reason, "Noise window overlaps the signal bounds")

    def test_noise_window_validates_declared_signal_bounds_in_either_order(self):
        spectrum = process(self.raw)
        other = (7.9, 8.3)
        overlap = "Noise window overlaps another declared signal's bounds"
        invalid = "Declared signal bounds must be two finite numbers"
        for bounds, reason in ((other, overlap), (other[::-1], overlap), ((5.0,), invalid),
                               ((None, 5.0), invalid), ((np.nan, 5.0), invalid)):
            with self.subTest(bounds=bounds):
                result = measure_region(spectrum, "analyte", self.signal_bounds, (8.0, 8.1),
                                        declared_signal_bounds=(self.signal_bounds, bounds))
                self.assertEqual((result.noise_sd, result.noise_sd_reason), (None, reason))
        quiet = measure_region(spectrum, "analyte", self.signal_bounds, self.noise_bounds,
                               declared_signal_bounds=(other, other[::-1]))
        self.assertGreater(quiet.noise_sd, 0)

    def test_direct_checks_use_regions_recorded_during_processing(self):
        bounds, noise = self.signal_bounds, (8.0, 8.1)
        reason = "Noise window overlaps another declared signal's bounds"
        for settings in (ProcessingSettings(smooth_baseline=True),
                         ProcessingSettings(baseline_windows_ppm=((0.0, 0.1), (9.8, 10.0)))):
            with self.subTest(settings=settings):
                spectrum = process(self.raw, settings, regions_ppm=(bounds, (7.9, 8.3)))
                measured = measure_region(spectrum, "analyte", bounds, noise)
                region = check_region(spectrum, bounds, ComponentEvidence(foreign_source="fixture"),
                                      raw=self.raw, noise_bounds_ppm=noise)
                self.assertEqual((measured.noise_sd, measured.noise_sd_reason), (None, reason))
                for snr in (region.snr, check_region_stability(spectrum, bounds, raw=self.raw, noise_bounds_ppm=noise).snr):
                    self.assertEqual((snr.status, snr.value, snr.reason), ("cannot be assessed", None, reason))
                self.assertEqual(region.neighbour.gaps, (reason,))
                self.assertGreater(measure_region(spectrum, "analyte", bounds, self.noise_bounds).noise_sd, 0)

    def test_negative_line_keeps_negative_area(self):
        spectrum = process(replace(self.raw, fid=-self.raw.fid))
        result = measure_region(spectrum, "analyte", self.signal_bounds, self.noise_bounds)
        self.assertLess(result.area, 0)
        self.assertGreater(result.noise_sd, 0)
        self.assertIsNone(result.peak_ppm)
        self.assertIsNone(result.height)
        self.assertIsNone(result.fwhm_hz)
        for reason in (result.peak_ppm_reason, result.height_reason, result.fwhm_reason):
            self.assertIn("positive", reason)

    def test_nearly_balanced_dispersion_withholds_height_and_width(self):
        for phase in (0, 89):
            with self.subTest(phase=phase):
                raw = replace(self.raw, fid=self.raw.fid * np.exp(1j * np.deg2rad(phase)))
                spectrum = process(raw)
                result = measure_region(spectrum, "analyte", self.signal_bounds, self.noise_bounds)
                self.assertGreater(result.area, 0)
                signal = SignalEvidence(result.name, measurement=result.to_signal_measurement())
                for check in (check_snr, check_resolution):
                    with self.subTest(check=check.__name__):
                        observation = check(raw, signal)
                        self.assertEqual(observation.status, "cannot be assessed" if phase else "pass")
                        if phase:
                            self.assertIn("positive and negative lobes", observation.reason)

    def test_region_without_supported_phase_withholds_height_and_width(self):
        spectrum = process(self.raw, ProcessingSettings(autophase_method="lineshape"),
                           regions_ppm=(self.signal_bounds,))
        fit = spectrum.lineshape_phase_fit
        rival = (spectrum.settings.p0_deg + 20, spectrum.settings.p1_deg)
        ambiguous = replace(spectrum, lineshape_phase_fit=replace(fit, rival_ramps=(rival,)))
        for trace, bounds, reason in (
            (spectrum, self.signal_bounds, None),
            (ambiguous, self.signal_bounds, "ambiguous phase"),
            (spectrum, (5.25, 5.75), "insufficient peak span"),
        ):
            with self.subTest(reason=reason):
                result = measure_region(trace, "analyte", bounds, self.noise_bounds)
                signal = SignalEvidence(result.name, measurement=result.to_signal_measurement())
                snr, resolution = check_snr(self.raw, signal), check_resolution(self.raw, signal)
                if reason is None:
                    self.assertEqual((snr.status, resolution.status), ("pass", "pass"))
                else:
                    self.assertIsNone(result.area)
                    self.assertIn(reason, result.area_reason)
                    self.assertEqual((result.height, result.fwhm_hz), (None, None))
                    self.assertEqual((result.height_reason, result.fwhm_reason), (result.area_reason,) * 2)
                    for observation in (snr, resolution):
                        self.assertEqual((observation.status, observation.value), ("cannot be assessed", None))
                        self.assertIn(result.area_reason, observation.reason)

    def test_near_zero_signed_area_withholds_peak(self):
        spectrum = process(self.raw, ProcessingSettings(zero_fill_factor=1))
        bounds = tuple(float(spectrum.ppm[spectrum.hz == hz][0]) for hz in (195, 205))
        for left, right in ((-0.5, -0.5), (-0.5, -0.499), (0, 0)):
            with self.subTest(left=left, right=right):
                data = spectrum.data.copy()
                data[(195 <= spectrum.hz) & (spectrum.hz <= 205)] = 0
                for hz, intensity in ((196, left), (200, 1), (204, right)):
                    data[spectrum.hz == hz] = intensity
                result = measure_region(replace(spectrum, data=data), "analyte", bounds, self.noise_bounds)
                self.assertAlmostEqual(result.area, 1 + left + right)
                signal = SignalEvidence(result.name, measurement=result.to_signal_measurement())
                snr, resolution = check_snr(self.raw, signal), check_resolution(self.raw, signal)
                if left == 0:
                    self.assertEqual(result.height, 1)
                    self.assertGreater(result.fwhm_hz, 0)
                    self.assertEqual(snr.status, "pass")
                else:
                    self.assertEqual((result.peak_ppm, result.height, result.fwhm_hz), (None, None, None))
                    for observation in (snr, resolution):
                        self.assertEqual((observation.status, observation.value), ("cannot be assessed", None))
                        self.assertIn("signed area", observation.reason)

    def test_blended_lorentzian_width_cannot_qualify_resolution(self):
        time = np.arange(self.raw.complex_points) / self.raw.spectral_width_hz
        fid = self.amplitude * np.exp((-10 + 2j * np.pi * 200) * time)
        for factor, second in ((1, 0), (1, 0.8), (1, 1.0), (4, 1.0)):
            with self.subTest(zero_fill=factor, second=second):
                raw = replace(self.raw, fid=fid * (1 + second * np.exp(2j * np.pi * 4 * time)))
                spectrum = process(raw, ProcessingSettings(zero_fill_factor=factor))
                result = measure_region(spectrum, "analyte", self.signal_bounds, self.noise_bounds)
                signal = SignalEvidence(result.name, measurement=result.to_signal_measurement())
                resolution = check_resolution(raw, signal)
                self.assertGreater(result.height, 0)
                if second:
                    self.assertIsNone(result.fwhm_hz)
                    self.assertEqual((resolution.status, resolution.value), ("cannot be assessed", None))
                    self.assertIn("shoulder", resolution.reason)
                else:
                    self.assertAlmostEqual(result.fwhm_hz, 10 / np.pi, delta=0.005)
                    self.assertEqual(resolution.status, "flag")

    def test_off_grid_lorentzian_width_brackets_five_acquired_spacings(self):
        time = np.arange(self.raw.complex_points) / self.raw.spectral_width_hz
        for factor, below in ((1, 4.8), (2, 4.99)):
            center = 200 + 0.5 / factor
            for width in (below, 5.01):
                with self.subTest(zero_fill=factor, width=width):
                    fid = self.amplitude * np.exp(np.pi * (-width + 2j * center) * time)
                    raw = replace(self.raw, fid=fid)
                    spectrum = process(raw, ProcessingSettings(zero_fill_factor=factor))
                    result = measure_region(spectrum, "analyte", self.signal_bounds, self.noise_bounds)
                    signal = SignalEvidence(result.name, measurement=result.to_signal_measurement())
                    resolution = check_resolution(raw, signal)
                    self.assertEqual(resolution.status, "flag" if width < 5 else "pass")
                    self.assertAlmostEqual(result.fwhm_hz, width, delta=0.005)

    def test_resolution_uses_points_retained_after_filter_correction(self):
        size = self.raw.complex_points
        time = np.arange(size) / self.raw.spectral_width_hz
        fid = self.amplitude * np.exp(np.pi * (-5 + 2j * 200) * time)
        control = replace(self.raw, fid=fid)
        delayed = replace(control, vendor="bruker", digital_filter={"GRPDLY": 68}, fid=np.roll(fid, 68))
        for raw, trim, status in ((control, 0, "pass"), (delayed, 68, "flag")):
            with self.subTest(trim=trim):
                spectrum = process(raw)
                measured = measure_region(spectrum, "analyte", self.signal_bounds, self.noise_bounds)
                signal = SignalEvidence(measured.name, measurement=measured.to_signal_measurement())
                resolution = check_resolution(raw, signal)
                inputs = {item.name: item.value for item in resolution.inputs}
                self.assertEqual((raw.complex_points, raw.acquisition_time_s), (4096, 1.0))
                self.assertEqual((spectrum.acquired_points, spectrum.tail_trim_points), (size, trim))
                self.assertEqual((inputs["complex_points"], spectrum.transformed_points), (size, 2 * size))
                self.assertAlmostEqual(measured.fwhm_hz, 5.000008, places=6)
                self.assertEqual(resolution.status, status)
                self.assertAlmostEqual(resolution.value, 5.000008 * (size - trim) / size, places=6)

    def test_negative_jeol_line_cannot_get_snr_from_a_positive_side_lobe(self):
        raw = read(JEOL)
        references = load_references()
        low, high = references["fixtures"]["jeol"]["regions_ppm"]["MA"]
        noise = references["noise_windows_ppm"]["jeol"]
        for polarity, offset, reason in (
            (-1, 0.0, "Signal window has negative signed area"),
            (-1, 0.006, "Signal window has a dominant negative excursion"),
            (1, 0.0, None),
        ):
            with self.subTest(polarity=polarity, offset=offset):
                spectrum = process(replace(raw, fid=polarity * raw.fid))
                spectrum = replace(spectrum, data=spectrum.data + offset)
                result = measure_region(spectrum, "MA", (low, high), noise)
                real = spectrum.data.real[(low <= spectrum.ppm) & (spectrum.ppm <= high)]
                self.assertGreater(real.max() / result.to_signal_measurement().noise_sd, 150)
                self.assertEqual(result.area > 0, offset > 0 or polarity > 0)
                snr = check_snr(raw, SignalEvidence(result.name, measurement=result.to_signal_measurement()))
                if reason:
                    self.assertGreater(-real.min(), real.max())
                    self.assertIsNone(result.height)
                    self.assertEqual((snr.status, snr.value, snr.reason), ("cannot be assessed", None, reason))
                else:
                    self.assertEqual(snr.status, "pass")
                    self.assertGreater(snr.value, 150)

    def test_acquisition_snr_keeps_the_measured_height_reason(self):
        spectrum = process(self.raw)
        reason = "Signal window reaches outside the computed spectral grid"
        for bounds, expected in (((5.5, 12.0), reason), (self.signal_bounds, None)):
            with self.subTest(bounds=bounds):
                measured = measure_region(spectrum, "analyte", bounds, self.noise_bounds)
                measurement = measured.to_signal_measurement()
                snr = check_snr(self.raw, SignalEvidence(measured.name, measurement=measurement))
                self.assertEqual((measurement.height_reason, measured.height_reason), (expected, expected))
                self.assertEqual(snr.status, "cannot be assessed" if expected else "pass")
                if expected:
                    self.assertEqual((snr.value, snr.reason), (None, expected))

    def test_crossing_must_be_inside_bounds_even_between_points(self):
        spectrum = process(self.raw)
        observe = self.raw.observe_frequency_mhz
        narrow = (self.center - 3.9 / observe, self.center + 3.9 / observe)
        result = measure_region(spectrum, "analyte", narrow, self.noise_bounds)
        width = self.rate / np.pi
        self.assertAlmostEqual(result.fwhm_hz, width, delta=0.02 * width)
        for bounds in ((narrow[0], self.center + 3.7 / observe),
                       (self.center - 3.7 / observe, narrow[1])):
            with self.subTest(bounds=bounds):
                result = measure_region(spectrum, "analyte", bounds, self.noise_bounds)
                self.assertIsNone(result.fwhm_hz)
                self.assertIn("crossing", result.fwhm_reason)
                self.assertGreater(result.height, 0)

    def test_line_broadening_blocks_fwhm_only(self):
        spectrum = process(self.raw, ProcessingSettings(lb_hz=2.0))
        result = measure_region(spectrum, "analyte", self.signal_bounds, self.noise_bounds)
        self.assertIsNone(result.fwhm_hz)
        self.assertEqual(result.fwhm_reason, "FWHM requires lb_hz = 0")
        self.assertEqual(result.to_signal_measurement().fwhm_reason, result.fwhm_reason)
        self.assertGreater(result.area, 0)
        self.assertGreater(result.height, 0)
        self.assertGreater(result.noise_sd, 0)

    def test_between_samples_area_does_not_require_a_sampled_peak(self):
        spectrum = process(self.raw)
        bounds = (self.center + 0.0001, self.center + 0.0002)
        result = measure_region(spectrum, "analyte", bounds, self.noise_bounds)
        self.assertGreater(result.area, 0)
        self.assertIsNone(result.peak_ppm)
        self.assertIsNone(result.height)
        self.assertIn("no spectrum points", result.height_reason)

    def test_signal_window_outside_grid_blocks_peak_and_width(self):
        for lb_hz in (0.0, 2.0):
            with self.subTest(lb_hz=lb_hz):
                spectrum = process(self.raw, ProcessingSettings(lb_hz=lb_hz))
                result = measure_region(spectrum, "analyte", (5.4, 12.0), self.noise_bounds)
                for value, reason in ((result.peak_ppm, result.peak_ppm_reason),
                                      (result.height, result.height_reason),
                                      (result.fwhm_hz, result.fwhm_reason)):
                    self.assertIsNone(value)
                    self.assertEqual(reason, "Signal window reaches outside the computed spectral grid")
                self.assertGreater(result.noise_sd, 0)
