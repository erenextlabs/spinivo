import unittest
import warnings
from dataclasses import asdict, replace
from math import cos, inf, log, nan, nextafter, radians
from pathlib import Path

import numpy as np

from spinivo import RawFID
from spinivo.acquisition import (
    PILOT_THRESHOLDS, RecoveryEvidence, SignalEvidence, SignalMeasurement, ThresholdProfile, check_acquisition,
    check_acquisition_pair, check_recovery, check_resolution, check_snr,
)


class AcquisitionTests(unittest.TestCase):
    def setUp(self):
        self.raw = RawFID(
            vendor="bruker", source=Path("sample"), nucleus="1H", observe_frequency_mhz=512.0,
            spectral_width_hz=128.0, carrier_ppm=4.6, complex_points=128, acquisition_time_s=1.0,
            relaxation_delay_s=4.0, pulse_width_us=10.0, flip_angle_deg=90.0, pulse_90_us=10.0,
            scans=32, dummy_scans=4, receiver_gain=1.0, temperature_k=298.15, pulse_program="zg",
            digital_filter=None, intensity_note="", fid=np.zeros(128, dtype=np.complex128),
            source_fields={"scans": "NS", "dummy_scans": "DS"}, missing=(),
        )
        self.angle = RecoveryEvidence(calibrated_flip_angle_deg=90.0, calibration_source="pulse log")
        self.width = RecoveryEvidence(calibrated_90_us=10.0, calibration_source="pulse log")
        self.measurement = SignalMeasurement(height=150.0, noise_sd=1.0, fwhm_hz=5.0,
                                             noise_bounds_ppm=(4.5, 4.5625), transformed_points=256)
        self.signal = SignalEvidence("analyte", 1.0, "T1 log", self.measurement)

    def test_thresholds(self):
        for side, status in ((-inf, "flag"), (None, "pass"), (inf, "pass")):
            with self.subTest(side=side):
                tr, height, fwhm = (v if side is None else nextafter(v, side) for v in (log(100), 150., 5.))
                raw = replace(self.raw, relaxation_delay_s=tr - 1.0)
                signal = replace(self.signal, measurement=replace(self.measurement, height=height, fwhm_hz=fwhm))
                recovery, snr, resolution = check_acquisition(raw, [signal], self.angle)
                self.assertEqual([r.status for r in (recovery, snr, resolution)], [status] * 3)
                self.assertAlmostEqual(recovery.value, 0.01)
                self.assertEqual((snr.value, resolution.value), (height, fwhm))

    def test_profile_requires_positive_integer_noise_points(self):
        for value in (0, -1, nan, 32.0, True, None):
            with self.subTest(value=value), self.assertRaisesRegex(ValueError, "min_noise_points must be a positive integer"):
                ThresholdProfile(min_noise_points=value)
        self.assertEqual(ThresholdProfile(min_noise_points=1).min_noise_points, 1)

    def test_profile_rejects_invalid_limits(self):
        for field, invalid_values in (
            ("max_recovery_loss", (-0.01, 1.01)),
            ("min_snr", (-1, 0)),
            ("min_points_per_fwhm", (-1, 0)),
        ):
            for value in (*invalid_values, -inf, inf, nan, True, "1"):
                with self.subTest(field=field, value=value), self.assertRaisesRegex(ValueError, field):
                    ThresholdProfile(**{field: value})
        self.assertEqual(ThresholdProfile(max_recovery_loss=0).max_recovery_loss, 0)

    def test_recovery_timing_and_calibration(self):
        short = replace(self.raw, relaxation_delay_s=3.0)
        full = check_recovery(self.raw, self.signal, self.width)
        reduced = check_recovery(short, self.signal, self.width)
        self.assertEqual((full.status, reduced.status), ("pass", "flag"))
        for result in (full, reduced):
            self.assertIn("steady-state bound", result.reason)
            inputs = {i.name: (i.value, i.source) for i in result.inputs}
            self.assertEqual((inputs["scans"], inputs["dummy_scans"]), ((32, "NS"), (4, "DS")))
        self.assertAlmostEqual(full.value, np.exp(-5))
        extra = replace(self.width, extra_recovery_s=1.0, extra_recovery_source="timing log")
        self.assertEqual(check_recovery(short, self.signal, extra).value, full.value)
        thirty = replace(self.width, calibrated_90_us=30.0)
        self.assertEqual(check_recovery(short, self.signal, thirty).status, "pass")
        for program in ("zg30", "zgig30"):
            raw = replace(short, pulse_program=program)
            result = check_recovery(raw, self.signal, self.width)
            self.assertEqual(result.status, "pass")
            inputs = {i.name: (i.value, i.source) for i in result.inputs}
            self.assertEqual(inputs["effective_pulse_width_us"],
                             (10.0 * 0.33, "Bruker zg30/zgig30 pulse program: p1*0.33"))
            self.assertEqual(check_recovery(raw, self.signal, self.angle).value, reduced.value)
            self.assertEqual(check_recovery(replace(raw, vendor="jeol"), self.signal, self.width).value, reduced.value)

    def test_nonfinite_recovery_ratio_is_not_assessed(self):
        for t1 in (1e-320, np.float64(1e-320)):
            with self.subTest(t1_type=type(t1)), np.errstate(over="raise"):
                result = check_recovery(self.raw, replace(self.signal, t1_s=t1), self.angle)
                self.assertEqual((result.status, result.value), ("cannot be assessed", None))
                self.assertEqual(result.reason, "tr_s / t1_s must be finite to evaluate recovery")
        result = check_recovery(replace(self.raw, relaxation_delay_s=1e-320, acquisition_time_s=1e-320),
                                replace(self.signal, t1_s=1e-320), self.angle)
        self.assertEqual(result.status, "flag")
        self.assertAlmostEqual(result.value, np.exp(-2))

    def test_overflip_bounds_the_acquired_scan_transient(self):
        angle = replace(self.angle, calibrated_flip_angle_deg=150.0)
        steady_loss = 0.00999
        cosine = cos(radians(angle.calibrated_flip_angle_deg))
        decay = steady_loss / (1 - (1 - steady_loss) * cosine)
        loss = 0.0
        losses = [loss]
        for _ in range(4):
            loss = decay * (1 - cosine + cosine * loss)
            losses.append(loss)
        for dummy, count, peak_scan, status in (
            (None, 32, 1, "flag"), (0, None, 1, "flag"), (0, 32, 1, "flag"), (1, 32, 1, "flag"),
            (2, 32, 3, "pass"), (0, 1, 0, "pass"), (0, 2, 1, "flag"), (1, 1, 1, "flag"), (2, 1, 2, "pass"),
        ):
            with self.subTest(dummy=dummy, count=count):
                raw = replace(self.raw, relaxation_delay_s=-log(decay) - 1, dummy_scans=dummy, scans=count)
                result = check_recovery(raw, self.signal, angle)
                self.assertEqual(result.status, status)
                self.assertAlmostEqual(result.value, losses[peak_scan], places=14)
                self.assertIn("acquired-scan bound", result.reason)

    def test_recovery_requires_a_positive_whole_acquired_scan_count_when_recorded(self):
        for scans in (0, -1, 1.5, inf, nan, True, np.bool_(False), "32", 1 + 0j,
                      np.datetime64("2026-11-30"), np.timedelta64(1, "ns"), np.timedelta64(1, "s")):
            with self.subTest(scans=scans):
                raw = replace(self.raw, scans=scans, dummy_scans=0)
                result = check_recovery(raw, self.signal, self.angle)
                self.assertEqual((result.status, result.value), ("cannot be assessed", None))
                self.assertEqual(result.reason, "scans must be a positive whole count")
        control = check_recovery(self.raw, self.signal, self.angle)
        for scans, dummy in ((32, 0), (1, 0), (32.0, 0), (np.int64(32), 0), (np.float32(32), 0), (None, None)):
            with self.subTest(scans=scans, dummy=dummy):
                result = check_recovery(replace(self.raw, scans=scans, dummy_scans=dummy), self.signal, self.angle)
                self.assertEqual((result.status, result.value), (control.status, control.value))

    def test_recovery_requires_a_nonnegative_whole_dummy_scan_count_when_recorded(self):
        reason = "dummy_scans must be a nonnegative whole count"
        for dummy in (-1, 0.5):
            with self.subTest(dummy=dummy):
                result = check_recovery(replace(self.raw, dummy_scans=dummy), self.signal, self.angle)
                self.assertEqual((result.status, result.value, result.reason), ("cannot be assessed", None, reason))
        for dummy in (0, 4, 4.0, np.int64(4)):
            with self.subTest(dummy=dummy):
                result = check_recovery(replace(self.raw, dummy_scans=dummy), self.signal, self.angle)
                self.assertEqual(result.status, "pass")

    def test_fixed_width_integer_timings_use_python_arithmetic(self):
        signal = replace(self.signal, t1_s=np.float32(5))
        for d1, aq, extra, expected_tr in ((250, 10, 0, 260), (240, 10, 10, 260)):
            with self.subTest(d1=d1, extra=extra), np.errstate(over="raise"):
                raw = replace(self.raw, relaxation_delay_s=np.uint8(d1), acquisition_time_s=np.uint8(aq))
                timing = replace(self.angle, extra_recovery_s=np.uint8(extra), extra_recovery_source="timing log")
                result = check_recovery(raw, signal, timing)
                tr, = (item.value for item in result.inputs if item.name == "tr_s")
                self.assertEqual((result.status, tr), ("pass", expected_tr))
                self.assertIs(type(tr), float)
                self.assertAlmostEqual(result.value / np.exp(-expected_tr / 5), 1.0)

    def test_recovery_overflow_is_reported_with_warnings_as_errors(self):
        signal = replace(self.signal, t1_s=np.float64(1e-320))
        with warnings.catch_warnings(), np.errstate(over="warn"):
            warnings.simplefilter("error")
            result = check_recovery(self.raw, signal, self.angle)
        self.assertEqual((result.status, result.value), ("cannot be assessed", None))
        self.assertEqual(result.reason, "tr_s / t1_s must be finite to evaluate recovery")

    def test_zg30_recovery_boundary(self):
        angle = radians(90 * 10.0 * 0.33 / 10.0)
        boundary = log(100 - 99 * cos(angle))
        raw = replace(self.raw, pulse_program="zg30")
        for scale, status in ((1 - 1e-9, "flag"), (1 + 1e-9, "pass")):
            with self.subTest(status=status):
                result = check_recovery(replace(raw, relaxation_delay_s=boundary * scale - 1.0), self.signal, self.width)
                self.assertEqual(result.status, status)
                self.assertAlmostEqual(result.value, 0.01, places=9)

    def test_unchecked_acquisition_reasons_have_printable_overrides(self):
        private = "/zz_acquisition_7f3/pulse"
        recovery = check_recovery(replace(self.raw, pulse_program=private), self.signal, self.angle)
        measurement = replace(self.measurement, fwhm_hz=None, fwhm_reason=private)
        resolution = check_resolution(self.raw, replace(self.signal, measurement=measurement))
        for result, display in (
            (recovery, "Pulse program is unsupported for 1D pulse-acquire recovery"),
            (resolution, "fwhm_hz is missing"),
        ):
            with self.subTest(check=result.check):
                self.assertIn(private, result.reason)
                self.assertEqual(result.display_reason, display)
                self.assertNotIn("zz_acquisition_7f3", result.display_reason)
                plain = replace(result, display_reason=None)
                self.assertIsNone(plain.display_reason)
                self.assertEqual(result, plain)
                self.assertNotIn("display_reason", asdict(result))
                self.assertEqual(asdict(result), asdict(plain))

    def test_pulse_program_and_calibration_abstain(self):
        reasons = set()
        for program, vendor in ((None, "bruker"), ("", "bruker"), ("  ", "jeol"),
                                ("cosygpqf", "bruker"), ("proton.jxp", "jeol")):
            with self.subTest(program=program):
                raw = replace(self.raw, vendor=vendor, pulse_program=program)
                result = check_recovery(raw, self.signal, self.angle)
                self.assertEqual((result.status, result.value), ("cannot be assessed", None))
                reasons.add(result.reason)
        self.assertEqual(reasons, {
            "pulse_program is missing, so the excitation scheme is unknown",
            "pulse_program 'cosygpqf' is not a supported 1D pulse-acquire program",
            "pulse_program 'proton.jxp' is not a supported 1D pulse-acquire program",
        })
        for raw in (self.raw, replace(self.raw, vendor="jeol", pulse_program="proton.jxp")):
            result = check_recovery(raw, self.signal)
            self.assertEqual((raw.flip_angle_deg, raw.pulse_90_us, result.status), (90.0, 10.0, "cannot be assessed"))
        self.assertEqual(result.reason, "pulse_program 'proton.jxp' is not a supported 1D pulse-acquire program")
        self.assertEqual(check_recovery(self.raw, self.signal).reason,
                         "calibrated_flip_angle_deg or calibrated_90_us is required")

    def test_required_inputs_and_invalid_values(self):
        for record, evaluate, fields in (
            (self.raw, lambda r: check_recovery(r, self.signal, self.angle),
             {"pulse_program": "ZG", "relaxation_delay_s": 0., "acquisition_time_s": nan, "pulse_width_us": -1.}),
            (self.signal, lambda s: check_recovery(self.raw, s, self.angle), {"t1_s": inf, "t1_source": " "}),
            (self.angle, lambda e: check_recovery(self.raw, self.signal, e),
             {"calibrated_flip_angle_deg": 181., "calibration_source": ""}),
            (self.width, lambda e: check_recovery(self.raw, self.signal, e),
             {"calibrated_90_us": 0., "calibration_source": " "}),
            (self.raw, lambda r: check_resolution(r, self.signal), {"spectral_width_hz": 0., "complex_points": 0}),
            (self.raw, lambda r: check_snr(r, self.signal),
             {"observe_frequency_mhz": inf, "spectral_width_hz": 0., "complex_points": 0}),
            (self.measurement, lambda m: check_resolution(self.raw, replace(self.signal, measurement=m)),
             {"fwhm_hz": 0.}),
            (self.measurement, lambda m: check_snr(self.raw, replace(self.signal, measurement=m)),
             {"height": 0., "noise_sd": -1.}),
        ):
            original = evaluate(record)
            self.assertEqual(original.status, "pass")
            for field, invalid in fields.items():
                values = (invalid,) if field == "pulse_width_us" else (None, invalid)
                for value in values:
                    with self.subTest(check=original.check, field=field, value=value):
                        changed = replace(record, **{field: value})
                        result = evaluate(changed)
                        self.assertEqual(result.status, "cannot be assessed")
                        self.assertIsNone(result.value)
                        self.assertIn(field, result.reason)
                        self.assertEqual(evaluate(replace(changed, **{field: getattr(record, field)})), original)

    def test_numeric_inputs_reject_booleans(self):
        for record, evaluate, fields in (
            (self.raw, lambda r: check_recovery(r, self.signal, self.angle),
             ("relaxation_delay_s", "acquisition_time_s", "pulse_width_us", "scans", "dummy_scans")),
            (self.signal, lambda s: check_recovery(self.raw, s, self.angle), ("t1_s",)),
            (self.angle, lambda e: check_recovery(self.raw, self.signal, e),
             ("calibrated_flip_angle_deg", "extra_recovery_s")),
            (self.width, lambda e: check_recovery(self.raw, self.signal, e), ("calibrated_90_us",)),
            (self.raw, lambda r: check_snr(r, self.signal),
             ("observe_frequency_mhz", "spectral_width_hz", "complex_points", "carrier_ppm")),
            (self.measurement, lambda m: check_snr(self.raw, replace(self.signal, measurement=m)),
             ("height", "noise_sd", "reference_shift_ppm")),
            (self.measurement, lambda m: check_resolution(self.raw, replace(self.signal, measurement=m)),
             ("fwhm_hz", "transformed_points")),
        ):
            for field in fields:
                for value in (True, np.bool_(False)):
                    with self.subTest(field=field, value=value):
                        result = evaluate(replace(record, **{field: value}))
                        self.assertEqual((result.status, result.value), ("cannot be assessed", None))
                        self.assertIn(field, result.reason)
        measurement = replace(self.measurement, noise_bounds_ppm=(True, 4.5625))
        result = check_snr(self.raw, replace(self.signal, measurement=measurement))
        self.assertEqual(result.status, "cannot be assessed")
        self.assertIn("noise_bounds_ppm requires", result.reason)

    def test_recovery_requires_transverse_signal(self):
        raw = replace(self.raw, relaxation_delay_s=67.0)
        for run, evidence in ((raw, replace(self.angle, calibrated_flip_angle_deg=180.0)),
                              (replace(raw, pulse_width_us=20.0), self.width)):
            with self.subTest(evidence=evidence):
                result = check_recovery(run, self.signal, evidence)
                self.assertEqual((result.status, result.value), ("cannot be assessed", None))
                self.assertIn("transverse signal", result.reason)
        near = replace(self.angle, calibrated_flip_angle_deg=nextafter(180.0, 0.0))
        self.assertEqual(check_recovery(raw, self.signal, near).status, "pass")

    def test_extra_recovery_requires_source(self):
        raw = replace(self.raw, relaxation_delay_s=0.1)
        extra = replace(self.angle, extra_recovery_s=5.0)
        self.assertEqual(check_recovery(raw, self.signal, self.angle).status, "flag")
        sourced = replace(extra, extra_recovery_source="timing log")
        self.assertEqual(check_recovery(raw, self.signal, sourced).status, "pass")
        for source in (None, " "):
            with self.subTest(source=source):
                result = check_recovery(raw, self.signal, replace(extra, extra_recovery_source=source))
                self.assertEqual((result.status, result.value), ("cannot be assessed", None))
                self.assertEqual(result.reason, "extra_recovery_source is missing")

    def test_recovery_requires_documented_sources(self):
        raw = replace(self.raw, relaxation_delay_s=0.1)
        evidence = replace(self.width, extra_recovery_s=5.0, extra_recovery_source="timing log")
        self.assertEqual(check_recovery(raw, self.signal, evidence).status, "pass")
        for source in ("nil", "T.B.D.", "NF"):
            for field, signal, recovery in (
                ("t1_source", replace(self.signal, t1_source=source), evidence),
                ("calibration_source", self.signal, replace(evidence, calibration_source=source)),
                ("extra_recovery_source", self.signal, replace(evidence, extra_recovery_source=source)),
            ):
                with self.subTest(field=field, source=source):
                    result = check_recovery(raw, signal, recovery)
                    self.assertEqual((result.status, result.value), ("cannot be assessed", None))
                    self.assertEqual(result.reason, f"{field} is missing")

    def test_recovery_rejects_spreadsheet_errors_and_placeholder_phrases(self):
        for source in (
            "#REF!", "#N/A", "#NAME?", "#VALUE!", "#DIV/0!", "#NUM!", "#NULL!", "#SPILL!", "#CALC!",
            "#FIELD!", "#BLOCKED!", "#CONNECT!", "#BUSY!", "#UNKNOWN!", "#GETTING_DATA", "  #rEf!  ",
            "Pending", "TBC", "not yet available", "yet to be measured", "To be determined", "to be confirmed",
        ):
            with self.subTest(source=source):
                result = check_recovery(self.raw, replace(self.signal, t1_source=source), self.angle)
                self.assertEqual((result.status, result.value, result.reason),
                                 ("cannot be assessed", None, "t1_source is missing"))

        for source in ("Smith 2019, Table 2", "#REF! notes", "#REF2026", "To be published in Smith 2019"):
            with self.subTest(source=source):
                result = check_recovery(self.raw, replace(self.signal, t1_source=source), self.angle)
                self.assertEqual(result.status, "pass")

    def test_recovery_uses_direct_angle_without_pulse_width(self):
        raw = replace(self.raw, pulse_width_us=None)
        result = check_recovery(raw, self.signal, self.angle)
        self.assertEqual(result.status, "pass")
        self.assertEqual(result.value, check_recovery(self.raw, self.signal, self.angle).value)
        self.assertEqual(check_recovery(raw, self.signal, self.width).reason, "pulse_width_us is missing")
        unsourced = replace(self.angle, calibration_source=None)
        self.assertEqual(check_recovery(raw, self.signal, unsourced).reason, "calibration_source is missing")

    def test_missing_extra_recovery_is_reported_as_missing(self):
        result = check_recovery(self.raw, self.signal, replace(self.angle, extra_recovery_s=None))
        self.assertEqual((result.status, result.value), ("cannot be assessed", None))
        extra, = (item for item in result.inputs if item.name == "extra_recovery_s")
        self.assertEqual((extra.value, extra.source), (None, "missing"))

    def test_resolution_reports_missing_fwhm_reason(self):
        for reason, expected in (
            (None, "fwhm_hz is missing"),
            ("FWHM requires lb_hz = 0", "fwhm_hz is missing: FWHM requires lb_hz = 0"),
        ):
            with self.subTest(reason=reason):
                measurement = replace(self.measurement, fwhm_hz=None, fwhm_reason=reason)
                signal = replace(self.signal, measurement=measurement)
                result = check_resolution(self.raw, signal)
                self.assertEqual(result.status, "cannot be assessed")
                self.assertEqual(result.reason, expected)

    def test_resolution_requires_integral_transformed_points(self):
        for points, status in ((256.5, "cannot be assessed"), (256, "pass")):
            with self.subTest(points=points):
                signal = replace(self.signal, measurement=replace(self.measurement, transformed_points=points))
                result = check_resolution(self.raw, signal)
                inputs = {item.name: item.value for item in result.inputs}
                self.assertEqual(result.status, status)
                if status == "pass":
                    self.assertEqual((result.value, inputs["transformed_spacing_hz"]), (5.0, 0.5))
                else:
                    self.assertIsNone(result.value)
                    self.assertNotIn("transformed_spacing_hz", inputs)
                    self.assertEqual(result.reason, "transformed_points must be a positive integer")

    def test_noise_window_and_acquired_grid(self):
        before = check_acquisition(self.raw, [self.signal], self.angle)
        for bounds in (None, (4.5, 4.5), (nan, 4.5), (4.5, 4.8)):
            measurement = replace(self.measurement, noise_bounds_ppm=bounds)
            during = check_acquisition(self.raw, [replace(self.signal, measurement=measurement)], self.angle)
            self.assertEqual((during[0], during[2]), (before[0], before[2]))
            self.assertEqual(during[1].status, "cannot be assessed")
            self.assertIn("noise_bounds_ppm", during[1].reason)
            restored = replace(measurement, noise_bounds_ppm=self.measurement.noise_bounds_ppm)
            self.assertEqual(check_snr(self.raw, replace(self.signal, measurement=restored)), before[1])
        raw = replace(self.raw, complex_points=16, acquisition_time_s=0.125, fid=self.raw.fid[:16])
        snr = check_snr(raw, self.signal)
        self.assertEqual(snr.status, "cannot be assessed")
        inputs = {i.name: i.value for i in snr.inputs}
        self.assertEqual((inputs["window_hz"], inputs["noise_points"]), (32.0, 4.0))

    def test_snr_uses_profile_noise_points(self):
        raw = replace(self.raw, complex_points=16, acquisition_time_s=0.125, fid=self.raw.fid[:16])
        profile = replace(PILOT_THRESHOLDS, min_noise_points=4)
        self.assertEqual(check_snr(raw, self.signal, profile).status, "pass")
        result = check_snr(raw, self.signal, replace(profile, min_noise_points=5))
        self.assertEqual(result.status, "cannot be assessed")
        self.assertEqual(result.reason, "noise_points must be at least 5 acquired points")

    def test_snr_rejects_nonfinite_ratio(self):
        for noise in (1e-320, np.float64(1e-320)):
            with self.subTest(noise_type=type(noise)), np.errstate(over="raise"):
                measurement = replace(self.measurement, noise_sd=noise)
                result = check_snr(self.raw, replace(self.signal, measurement=measurement))
                self.assertEqual((result.status, result.value), ("cannot be assessed", None))
                self.assertIn("S/N must be finite", result.reason)

    def test_snr_rejects_off_band_noise_window(self):
        for bounds in ((30.0, 30.0625), (-30.0, -29.9375), (4.7, 4.7625)):
            with self.subTest(bounds=bounds):
                measurement = replace(self.measurement, noise_bounds_ppm=bounds)
                result = check_snr(self.raw, replace(self.signal, measurement=measurement))
                self.assertEqual((result.status, result.value), ("cannot be assessed", None))
                self.assertIn("outside the spectral band", result.reason)

    def test_snr_band_ends_at_acquired_fft_bins(self):
        odd = replace(self.raw, complex_points=127, spectral_width_hz=127.0, fid=self.raw.fid[:127])
        grid_low = 4.476953125
        for raw, grid_high in ((self.raw, 4.725), (odd, 4.723046875)):
            for bounds, status in (
                ((4.475, 4.5375), "cannot be assessed"),
                ((grid_low, grid_low + 0.0625), "pass"),
                ((grid_high - 0.0625, grid_high), "pass"),
                ((grid_high - 0.0625, nextafter(grid_high, inf)), "cannot be assessed"),
            ):
                with self.subTest(points=raw.complex_points, bounds=bounds):
                    measurement = replace(self.measurement, noise_bounds_ppm=bounds)
                    result = check_snr(raw, replace(self.signal, measurement=measurement))
                    self.assertEqual(result.status, status)
                    if status == "cannot be assessed":
                        self.assertIn("outside the spectral band", result.reason)

    def test_checks_with_unusable_acquired_spacing_abstain(self):
        for sw, points, reason in (
            (nextafter(0.0, inf), 128, "Acquired point spacing must be finite and positive"),
            (1e308, 0.5, "complex_points must be a positive integer"),
        ):
            raw = replace(self.raw, spectral_width_hz=sw, complex_points=points)
            with self.subTest(spectral_width_hz=sw, complex_points=points):
                snr, resolution = check_snr(raw, self.signal), check_resolution(raw, self.signal)
                for result in (snr, resolution):
                    self.assertEqual((result.status, result.value), ("cannot be assessed", None))
                    self.assertEqual(result.reason, reason)

    def test_checks_require_integral_acquired_points(self):
        for check in (check_snr, check_resolution):
            for points in (np.uint64(128), 128.5, 128.0):
                with self.subTest(check=check.__name__, points=points), np.errstate(over="raise"):
                    result = check(replace(self.raw, complex_points=points), self.signal)
                    if isinstance(points, np.uint64):
                        self.assertEqual(result, check(self.raw, self.signal))
                    else:
                        self.assertEqual((result.status, result.value), ("cannot be assessed", None))
                        self.assertEqual(result.reason, "complex_points must be a positive integer")

    def test_resolution_rejects_nonfinite_ratio(self):
        raw = replace(self.raw, spectral_width_hz=1e-305)
        for width in (25.0, np.float64(25.0)):
            with self.subTest(width_type=type(width)), np.errstate(over="raise"):
                signal = replace(self.signal, measurement=replace(self.measurement, fwhm_hz=width))
                result = check_resolution(raw, signal)
                self.assertEqual((result.status, result.value), ("cannot be assessed", None))
                self.assertEqual(result.reason, "Points per FWHM must be finite")

    def test_pair_preserves_independent_checks(self):
        weak = replace(self.measurement, fwhm_hz=4.0)
        pair = check_acquisition_pair(
            self.raw, [replace(self.signal, t1_s=None, measurement=weak)],
            replace(self.raw, source=Path("calibrant")), [replace(self.signal, name="standard")],
            sample_evidence=self.angle, calibrant_evidence=self.angle,
        )
        self.assertEqual([r.status for r in pair.sample], ["cannot be assessed", "pass", "flag"])
        self.assertEqual([r.status for r in pair.calibrant], ["pass", "pass", "pass"])
        self.assertEqual({(r.run, r.signal) for r in pair.sample}, {("sample", "analyte")})
        self.assertEqual({(r.run, r.signal) for r in pair.calibrant}, {("calibrant", "standard")})
        inputs = {i.name: i.value for i in pair.sample[2].inputs}
        self.assertEqual((inputs["spacing_hz"], inputs["transformed_spacing_hz"]), (1.0, 0.5))
