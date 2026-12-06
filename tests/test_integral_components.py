import unittest
from dataclasses import replace
from math import atan, inf, pi

import numpy as np

from spinivo.integral_checks import PILOT
from spinivo.integral_components import (
    ComponentEvidence, Line, _outside_tail_gaps, _satellites, check_capture_pair, check_region,
)
from spinivo.measurement import measure_region
from spinivo.processing import QUANTITATIVE_SETTINGS, process
from tests.integral_fixtures import (
    FOREIGN, NOISE_BOUNDS_HZ, OBSERVE_MHZ, SETTINGS, _fid, component_area, load_cases, make_raw, ppm_bounds,
    target_lines,
)


def _assigned_lines(group, lb_hz=SETTINGS.lb_hz):
    return tuple(Line(ppm_bounds((hz,))[0], area, width + lb_hz) for hz, area, width in group)


class IntegralComponentTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        manifest = load_cases()
        cls.cases = {case["id"]: case for case in manifest["cases"] + manifest["variants"]}
        cls.noise = ppm_bounds(NOISE_BOUNDS_HZ)

    def inputs(self, name, settings=SETTINGS):
        case = self.cases[name]
        bounds, raw = ppm_bounds(case["bounds"]), make_raw(case)
        spectrum = process(raw, settings, regions_ppm=(bounds,))

        satellites = case.get("target") == "satellites"
        foreign = () if case.get("withheld") == "extra_line_assignment" else FOREIGN.get(case.get("foreign"), ())
        evidence = ComponentEvidence(
            target_lines=_assigned_lines(target_lines(case)[1:2] if satellites else target_lines(case), settings.lb_hz),
            target_source="fixture",
            foreign_lines=_assigned_lines(foreign, settings.lb_hz),
            foreign_source=None if case.get("withheld") == "extra_line_assignment" else "fixture",
            satellite_convention="include" if satellites else "absent",
            coupling_hz=130 if satellites else None, satellite_source="fixture",
            satellite_fraction=0.0055 if satellites else None,
        )
        return spectrum, bounds, evidence, raw

    def check(self, name, **changes):
        spectrum, bounds, evidence, raw = self.inputs(name)
        return check_region(spectrum, bounds, replace(evidence, **changes), raw=raw, noise_bounds_ppm=self.noise)

    def test_fixture_statuses(self):
        for name, status, cause in (
            ("clean_singlet", "pass", None), ("assigned_triplet", "pass", None), ("satellites_inside", "pass", None),
            ("foreign_line", "flag", "neighbour"), ("foreign_tail", "flag", "neighbour"),
            ("clipped_triplet", "flag", "capture"), ("narrow_singlet", "flag", "capture"),
            ("satellites_outside", "flag", "satellites"),
        ):
            with self.subTest(name=name):
                result = self.check(name)
                self.assertEqual(result.status, status)
                if cause:
                    self.assertIn(cause, dict(result.flags))
                else:
                    self.assertEqual([obs.status for obs in result.observations], ["pass"] * 8)
        result = self.check("unassigned_line")
        self.assertEqual(result.status, "cannot be assessed")
        self.assertIn(("neighbour", "Unexpected peak at 5.07000 ppm"), result.gaps)

    def test_target_area_excess_is_one_sided_and_limited_to_isolated_singlets(self):
        for name, changes, area_scale, status in (
            ("clean_singlet", {}, 0.95, "flag"),
            ("clean_singlet", {}, 1.05, "pass"),
            ("clean_singlet", {"foreign_lines": _assigned_lines(((125, 0.001, 1),), 0)}, 0.95, "pass"),
            ("assigned_triplet", {}, 0.95, "pass"),
            ("satellites_inside", {}, 0.95, "pass"),
            ("satellites_outside", {"satellite_convention": "exclude"}, 0.95, "pass"),
        ):
            with self.subTest(name=name, changes=changes, area_scale=area_scale):
                spectrum, bounds, evidence, raw = self.inputs(name, QUANTITATIVE_SETTINGS)
                lines = tuple(replace(line, area=line.area * area_scale) for line in evidence.target_lines)
                result = check_region(spectrum, bounds, replace(evidence, target_lines=lines, **changes),
                                      raw=raw, noise_bounds_ppm=self.noise)
                checks = (result.area, result.capture, result.neighbour, result.phase, result.snr, result.satellites)
                self.assertEqual([check.status for check in checks], ["pass"] * len(checks))
                expected_area = sum(line.area for line in lines) * (1 - result.capture.value)
                excess = result.nominal_area / expected_area - 1
                if area_scale > 1:
                    self.assertLess(excess, -0.017)
                else:
                    self.assertGreater(excess, 0.017)
                self.assertEqual(result.status, status, (result.flags, result.gaps))
                if status == "pass":
                    self.assertEqual(result.flags, ())
                else:
                    self.assertEqual(tuple(check for check, _ in result.flags), ("baseline",))

    def test_target_area_excess_flags_hump_with_spike_anchor_lock_off(self):
        settings = replace(QUANTITATIVE_SETTINGS, lock_spike_anchors=False)
        spectrum, bounds, evidence, raw = self.inputs("local_baseline", settings)
        result = check_region(spectrum, bounds, evidence, raw=raw, noise_bounds_ppm=self.noise)
        self.assertFalse(result.lock_spike_anchors)
        self.assertEqual(result.status, "flag")
        reason = "Measured area exceeds the declared in-window target area by 2.6080% (limit 1.7%)"
        self.assertEqual(result.flags, (("baseline", reason),))

    def test_satellite_asymmetry_and_exclusion(self):
        result = self.check("one_satellite_clipped")
        self.assertEqual(result.status, "flag")
        self.assertIn(("satellites", "satellite_asymmetric"), result.flags)
        self.assertLess(result.satellites.value, 0.01)
        self.assertEqual([band.status for band in result.satellites.bands], ["inside", "clipped"])
        for name, status in (("satellites_inside", "flag"), ("satellites_outside", "pass")):
            case = self.cases[name]
            result = self.check(name, satellite_convention="exclude").satellites
            self.assertEqual(result.status, status)
            self.assertAlmostEqual(result.value, component_area(target_lines(case)[::2], case["bounds"]))

    def test_one_sided_capture_when_both_satellites_are_clipped(self):
        _, _, evidence, _ = self.inputs("satellites_inside")
        raw = make_raw(dict(self.cases["satellites_inside"], snr=30000))
        for bounds_hz, captures, flags in (
            ((-65.005, 63), (0.499, 0.145), ("satellite_asymmetric",)),
            ((-65, 63), (0.498, 0.145), ("satellite_asymmetric",)),
            ((-64.995, 63), (0.496, 0.145), ()),
            ((-68, 62), (0.895, 0.100), ("satellite_asymmetric",)),
            ((-62, 68), (0.100, 0.895), ("satellite_asymmetric",)),
            ((-68, 68), (0.895, 0.895), ()),
        ):
            bounds = ppm_bounds(bounds_hz)
            spectrum = process(raw, SETTINGS, regions_ppm=(bounds,))
            for convention in ("include", "exclude"):
                with self.subTest(bounds_hz=bounds_hz, convention=convention):
                    result = check_region(spectrum, bounds, replace(evidence, satellite_convention=convention),
                                          raw=raw, noise_bounds_ppm=self.noise)
                    self.assertEqual([band.status for band in result.satellites.bands], ["clipped", "clipped"])
                    np.testing.assert_allclose([band.captured for band in result.satellites.bands], captures,
                                               atol=0.001, rtol=0)
                    self.assertLess(result.satellites.value, PILOT.max_relative_change)
                    self.assertEqual(result.satellites.flags, flags)
                    self.assertEqual(result.status, "flag" if flags else "pass")

    def test_two_parent_satellite_error_exceeds_limit(self):
        bounds_hz = (-60, 60)
        parents = ((-10, 0.5, 1), (10, 0.5, 1))
        satellites = ((-60, 0.00275, 1), (40, 0.00275, 1), (-40, 0.00275, 1), (60, 0.00275, 1))
        evidence = ComponentEvidence(
            target_lines=_assigned_lines(parents), target_source="fixture",
            satellite_convention="include", coupling_hz=100, satellite_source="fixture", satellite_fraction=0.0055,
        )
        thresholds = replace(PILOT, max_relative_change=0.001)
        result = _satellites(evidence, OBSERVE_MHZ, ppm_bounds(bounds_hz), (), thresholds)
        expected = 0.011 - component_area(satellites, bounds_hz)
        self.assertAlmostEqual(expected, 0.00286956, places=8)
        self.assertAlmostEqual(result.value, expected, places=14)
        self.assertEqual(result.status, "flag")
        self.assertEqual(result.flags, ("Satellite area error exceeds the limit", "satellite_asymmetric"))
        self.assertEqual([band.status for band in result.bands], ["clipped", "inside", "inside", "clipped"])

    def test_satellite_error_weights_unequal_parents(self):
        bounds_hz = (-70, 60)
        parents = ((0, 1, 1), (10, 3, 3))
        satellites = ((-50, 0.001375, 1), (50, 0.001375, 1), (-40, 0.004125, 3), (60, 0.004125, 3))
        evidence = ComponentEvidence(
            target_lines=_assigned_lines(parents), target_source="fixture", coupling_hz=100, satellite_source="fixture",
            satellite_fraction=0.0055,
        )
        included = component_area(satellites, bounds_hz)
        for convention, expected in (("include", 0.011 - included), ("exclude", included)):
            with self.subTest(convention=convention):
                result = _satellites(replace(evidence, satellite_convention=convention), OBSERVE_MHZ,
                                     ppm_bounds(bounds_hz), (), PILOT)
                self.assertAlmostEqual(result.value, expected, places=14)
                self.assertEqual(result.status, "flag")
                self.assertEqual(result.flags, ("satellite_asymmetric",))
                self.assertEqual([band.status for band in result.bands], ["inside", "inside", "inside", "clipped"])
                for band, (hz, _, width) in zip(result.bands, satellites, strict=True):
                    self.assertAlmostEqual(band.ppm, ppm_bounds((hz,))[0])
                    self.assertEqual(band.fwhm_hz, width + SETTINGS.lb_hz)
                    self.assertAlmostEqual(band.captured, component_area(((hz, 1, width),), bounds_hz), places=13)

    def test_singlet_satellite_inclusion_matches_line_model(self):
        case = self.cases["satellites_inside"]
        result = self.check("satellites_inside").satellites
        self.assertAlmostEqual(result.value, 0.011 - component_area(target_lines(case)[::2], case["bounds"]), places=14)
        self.assertEqual(result.status, "pass")
        self.assertEqual([band.status for band in result.bands], ["inside", "inside"])

    def test_decoupled_satellites_need_no_parent_or_coupling(self):
        evidence = ComponentEvidence(satellite_convention="absent", satellite_source="decoupled control")
        result = _satellites(evidence, OBSERVE_MHZ, ppm_bounds((-60, 60)), (), PILOT)
        self.assertEqual((result.status, result.value, result.bands), ("pass", 0.0, ()))

    def test_coupled_satellites_need_a_fraction(self):
        spectrum, bounds, assigned, raw = self.inputs("satellites_inside")
        for convention in ("include", "exclude"):
            with self.subTest(convention=convention):
                evidence = ComponentEvidence(
                    target_lines=assigned.target_lines, target_source="fixture", foreign_source="fixture",
                    satellite_convention=convention, coupling_hz=130, satellite_source="fixture",
                )
                result = check_region(spectrum, bounds, evidence, raw=raw, noise_bounds_ppm=self.noise)
                self.assertEqual(result.status, "cannot be assessed")
                self.assertEqual(result.gaps, (("satellites", "Missing satellite fraction"),))
                self.assertIsNone(result.satellites.value)
                self.assertEqual([band.status for band in result.satellites.bands], ["inside", "inside"])

    def test_zero_fraction_satellites_do_not_mask_unexpected_peak(self):
        _, full_bounds, evidence, _ = self.inputs("clean_singlet")
        raw = make_raw(dict(self.cases["clean_singlet"], snr=30000))
        with_peak = replace(raw, fid=raw.fid + _fid(((65, 0.02, 1),)))
        for signal, bounds, status, gaps in (
            (raw, full_bounds, "pass", ()),
            (raw, ppm_bounds((-68, 62)), "pass", ()),
            (with_peak, full_bounds, "cannot be assessed", (("neighbour", "Unexpected peak at 5.16250 ppm"),)),
        ):
            spectrum = process(signal, SETTINGS, regions_ppm=(bounds,))
            for convention in ("include", "exclude"):
                with self.subTest(bounds=bounds, status=status, convention=convention):
                    assigned = replace(evidence, satellite_convention=convention, coupling_hz=130,
                                       satellite_fraction=0.0)
                    result = check_region(spectrum, bounds, assigned, raw=signal, noise_bounds_ppm=self.noise)
                    self.assertEqual(len(result.satellites.bands), 2)
                    self.assertEqual(result.satellites.flags, ())
                    self.assertEqual(result.gaps, gaps)
                    self.assertEqual(result.status, status)

    def test_clean_assigned_triplet_with_satellites_passes(self):
        case = dict(self.cases["assigned_triplet"], snr=30000)
        parents = target_lines(case)
        satellites = tuple((hz + offset, area * 0.0055, width)
                           for hz, area, width in parents for offset in (-65, 65))
        raw = make_raw(case)
        raw = replace(raw, fid=raw.fid + _fid(satellites))
        bounds = ppm_bounds(case["bounds"])
        spectrum = process(raw, SETTINGS, regions_ppm=(bounds,))
        evidence = ComponentEvidence(
            target_lines=_assigned_lines(parents), target_source="fixture", foreign_source="fixture",
            satellite_convention="include", coupling_hz=130, satellite_source="fixture", satellite_fraction=0.0055,
        )
        result = check_region(spectrum, bounds, evidence, raw=raw, noise_bounds_ppm=self.noise)
        self.assertEqual(result.status, "pass", result.flags + result.gaps)
        self.assertEqual(result.neighbour.status, "pass")
        self.assertAlmostEqual(result.satellites.value, 0.011 - component_area(satellites, case["bounds"]), places=14)
        self.assertEqual([band.status for band in result.satellites.bands], ["inside"] * 6)

    def test_empty_foreign_lines_need_a_source(self):
        sourced = self.check("clean_singlet")
        self.assertEqual(sourced.evidence.foreign_lines, ())
        self.assertEqual((sourced.neighbour.status, sourced.neighbour.value), ("pass", 0.0))
        for source in (None, " \t"):
            with self.subTest(source=source):
                result = self.check("clean_singlet", foreign_source=source)
                self.assertEqual(result.status, "cannot be assessed")
                self.assertEqual(result.gaps, (("neighbour", "Missing foreign source"),))
                self.assertIsNone(result.neighbour.value)

    def test_missing_evidence_and_flag_precedence(self):
        spectrum, bounds, evidence, raw = self.inputs("foreign_line")
        result = check_region(spectrum, bounds, evidence, raw=raw)
        self.assertEqual(result.status, "flag")
        self.assertIn("neighbour", dict(result.flags))
        self.assertIn(("neighbour", "Missing noise window"), result.gaps)
        self.assertIn("Missing foreign source", self.check("foreign_line", foreign_source=" ").neighbour.reason)
        spectrum, bounds, evidence, raw = self.inputs("clean_singlet")
        for changed, noise, gap in (
            (replace(evidence, target_source=" \t"), self.noise, ("capture", "Missing target source")),
            (replace(evidence, satellite_source=""), self.noise, ("satellites", "Missing satellite source")),
            (replace(evidence, satellite_convention=None), self.noise, ("satellites", "Missing satellite convention")),
            (evidence, None, ("neighbour", "Missing noise window")),
        ):
            result = check_region(spectrum, bounds, changed, raw=raw, noise_bounds_ppm=noise)
            self.assertEqual(result.status, "cannot be assessed")
            self.assertIn(gap, result.gaps)
        self.assertEqual(check_region(spectrum, bounds, evidence, raw=raw, noise_bounds_ppm=self.noise).status, "pass")

    def test_check_region_rejects_noise_bounds_with_wrong_arity(self):
        spectrum, bounds, evidence, raw = self.inputs("clean_singlet")
        for noise in (self.noise[:1], (*self.noise, self.noise[1])):
            with self.subTest(noise=noise):
                result = check_region(spectrum, bounds, evidence, raw=raw, noise_bounds_ppm=noise)
                self.assertEqual(result.area.status, "pass")
                self.assertEqual(result.status, "cannot be assessed")
                self.assertEqual(result.neighbour.gaps, ("Noise bounds must contain exactly two values",))

    def test_check_region_shares_noise_bounds_from_iterator(self):
        spectrum, bounds, evidence, raw = self.inputs("clean_singlet")
        expected = check_region(spectrum, bounds, evidence, raw=raw, noise_bounds_ppm=self.noise)
        result = check_region(spectrum, bounds, evidence, raw=raw, noise_bounds_ppm=iter(self.noise))
        self.assertEqual(result.snr, expected.snr)
        self.assertEqual(result.neighbour, expected.neighbour)
        self.assertEqual(result.status, "pass")

    def test_pair_capture(self):
        clean = self.check("clean_singlet")
        self.assertEqual(check_capture_pair(clean, clean).status, "pass")
        self.assertEqual(check_capture_pair(self.check("narrow_singlet"), clean).status, "flag")
        total_loss = replace(clean, capture=replace(clean.capture, value=1.0))
        flagged = check_capture_pair(total_loss, clean)
        self.assertEqual((flagged.status, flagged.value), ("flag", 1.0))
        for missing in (None, 1.0, 1.1):
            result = check_capture_pair(clean, replace(clean, capture=replace(clean.capture, value=missing)))
            self.assertEqual(result.status, "cannot be assessed")
            self.assertIn("standard capture", result.reason)
        limit = replace(clean, capture=replace(clean.capture, value=PILOT.max_pair_capture_mismatch))
        full = replace(clean, capture=replace(clean.capture, value=0.0))
        self.assertEqual(check_capture_pair(limit, full).status, "pass")

    def test_pair_capture_accounts_for_included_satellites(self):
        standard = self.check("satellites_inside")
        bounds_hz = self.cases["satellites_inside"]["bounds"]
        raw = make_raw(dict(self.cases["satellites_inside"], snr=30000))
        parent = target_lines(self.cases["satellites_inside"])[1:2]
        wide_satellites = ((-100, 0.0055, 1), (100, 0.0055, 1))
        raw = replace(raw, fid=raw.fid - _fid(target_lines(self.cases["satellites_inside"])[::2])
                      + _fid(wide_satellites))
        spectrum = process(raw, SETTINGS, regions_ppm=(standard.bounds_ppm,))
        evidence = replace(standard.evidence, coupling_hz=200)
        analyte = check_region(spectrum, standard.bounds_ppm, evidence, raw=raw, noise_bounds_ppm=self.noise)
        self.assertEqual((analyte.status, standard.status), ("pass", "pass"), analyte.flags + analyte.gaps)
        self.assertEqual(analyte.capture.value, standard.capture.value)
        expected = component_area((*parent, *wide_satellites), bounds_hz) / component_area(
            target_lines(self.cases["satellites_inside"]), bounds_hz)
        pair = check_capture_pair(analyte, standard)
        self.assertEqual(pair.status, "flag")
        self.assertAlmostEqual(pair.value, 1 - expected, places=14)
        self.assertEqual(check_capture_pair(standard, standard).status, "pass")
        missing = replace(analyte, satellites=replace(analyte.satellites, value=None))
        self.assertEqual(check_capture_pair(missing, standard).status, "cannot be assessed")

    def excluded_satellite_regions(self):
        case = dict(self.cases["clean_singlet"], snr=10000)
        bounds = ppm_bounds(case["bounds"])
        fraction = 0.0055
        parent = ((0, 1 - 2 * fraction, 1),)
        raw = make_raw(case)
        without_satellites = raw.fid - _fid(target_lines(case)) + _fid(parent)
        for coupling in (200, 400):
            satellites = ((-coupling / 2, fraction, 1), (coupling / 2, fraction, 1))
            coupled = replace(raw, fid=without_satellites + _fid(satellites))
            spectrum = process(coupled, QUANTITATIVE_SETTINGS, regions_ppm=(bounds,))
            evidence = ComponentEvidence(
                target_lines=_assigned_lines(parent, 0), target_source="synthetic target model",
                foreign_source="synthetic foreign-line model", satellite_convention="exclude",
                satellite_source="synthetic target model", coupling_hz=coupling, satellite_fraction=fraction,
            )
            yield spectrum, bounds, evidence, coupled

    def test_pair_capture_accounts_for_excluded_satellite_residuals(self):
        regions, responses = [], []
        for spectrum, bounds, evidence, raw in self.excluded_satellite_regions():
            region = check_region(spectrum, bounds, evidence, raw=raw, noise_bounds_ppm=self.noise)
            self.assertEqual(region.status, "pass", (region.flags, region.gaps))
            regions.append(region)
            offset = evidence.coupling_hz / 2
            captured_satellite = (atan(2 * (100 - offset)) + atan(2 * (100 + offset))) / pi
            responses.append(0.989 * (2 * atan(200) / pi) + 2 * 0.0055 * captured_satellite)
        analyte, standard = regions
        self.assertEqual(check_capture_pair(standard, standard).status, "pass")
        pair = check_capture_pair(analyte, standard)
        self.assertEqual(pair.status, "flag")
        self.assertAlmostEqual(pair.value, responses[0] / responses[1] - 1, places=14)

    def test_pair_capture_requires_excluded_satellite_fraction(self):
        spectrum, bounds, evidence, raw = next(self.excluded_satellite_regions())
        standard = check_region(spectrum, bounds, evidence, raw=raw, noise_bounds_ppm=self.noise)
        self.assertEqual(check_capture_pair(standard, standard).status, "pass")
        missing = check_region(spectrum, bounds, replace(evidence, satellite_fraction=None),
                               raw=raw, noise_bounds_ppm=self.noise)
        self.assertEqual(missing.capture.status, "pass")
        for pair in ((missing, standard), (standard, missing)):
            result = check_capture_pair(*pair)
            self.assertEqual((result.status, result.value), ("cannot be assessed", None))
            self.assertIn("satellite fraction", result.reason)

    def test_pair_capture_requires_a_satellite_convention_on_both_sides(self):
        clean = self.check("clean_singlet")
        missing = self.check("clean_singlet", satellite_convention=None)
        self.assertEqual(missing.capture.status, "pass")
        for analyte, standard, side in ((missing, clean, "analyte"), (clean, missing, "standard")):
            with self.subTest(side=side):
                result = check_capture_pair(analyte, standard)
                self.assertEqual((result.status, result.value), ("cannot be assessed", None))
                self.assertEqual(result.gaps, (f"Missing or unusable {side} capture",))

    def test_pair_capture_roundoff_at_the_half_percent_limit(self):
        clean = self.check("clean_singlet")
        for standard_loss, loss, status in (
            (0.1, 0.10449999, "pass"), (0.1, 0.1045, "pass"), (0.1, 0.10450001, "flag"),
            (0.1, 0.09550001, "pass"), (0.1, 0.0955, "pass"), (0.1, 0.09549999, "flag"),
            (0.995, 0.99502499999, "pass"), (0.995, 0.995025, "pass"), (0.995, 0.99502500001, "flag"),
        ):
            with self.subTest(standard_loss=standard_loss, loss=loss):
                standard = replace(clean, capture=replace(clean.capture, value=standard_loss))
                analyte = replace(clean, capture=replace(clean.capture, value=loss))
                result = check_capture_pair(analyte, standard)
                self.assertEqual((result.status, result.limit), (status, 0.005))
                self.assertAlmostEqual(result.value, result.limit, places=7)

    def test_unexpected_peak_limit_equality(self):
        spectrum, bounds, evidence, raw = self.inputs("clean_singlet")
        noise = (self.noise[0] <= spectrum.ppm) & (spectrum.ppm <= self.noise[1])
        data = np.where(noise, spectrum.data, 0)
        spectrum = replace(spectrum, data=data)
        noise_sd = measure_region(spectrum, "fixture", bounds, self.noise).noise_sd
        cutoff = PILOT.unexpected_peak_sd * noise_sd
        peak = np.argmin(abs(spectrum.hz - 80))
        # Both flanks must clear the prominence screen even at exactly the cutoff.
        data[[peak - 1, peak + 1]] = -cutoff / 4
        for height, status in ((cutoff, "pass"), (np.nextafter(cutoff, inf), "cannot be assessed")):
            with self.subTest(height=height):
                data[peak] = height
                result = check_region(spectrum, bounds, evidence, raw=raw, noise_bounds_ppm=self.noise)
                self.assertEqual(result.neighbour.status, status, result.neighbour.reason)

    def test_unassigned_outside_tail_requires_material_area(self):
        case = self.cases["clean_singlet"]
        bounds = ppm_bounds(case["bounds"])
        evidence = ComponentEvidence(
            target_lines=_assigned_lines(target_lines(case), 0), target_source="synthetic target model",
            foreign_source="synthetic foreign-line model", satellite_convention="absent",
            satellite_source="synthetic target model",
        )
        for configured in (case, dict(case, snr=10000)):
            raw = make_raw(configured)
            for area, status in ((0, "pass"), (0.01, "pass"), (0.10, "cannot be assessed")):
                with self.subTest(snr=configured.get("snr", "default"), area=area):
                    contaminated = replace(raw, fid=raw.fid + _fid(((150, area, 80),)))
                    spectrum = process(contaminated, QUANTITATIVE_SETTINGS, regions_ppm=(bounds,))
                    result = check_region(spectrum, bounds, evidence, raw=contaminated, noise_bounds_ppm=self.noise)
                    if area == 0:
                        clean_area = result.nominal_area
                    self.assertEqual(result.bounds.status, "pass")
                    self.assertEqual(result.neighbour.status, status, result.neighbour.reason)
                    self.assertEqual(result.status, status, (result.flags, result.gaps))
                    if area == 0.10:
                        self.assertGreater(result.nominal_area / clean_area - 1, result.neighbour.limit)
                        self.assertIn("tail", result.neighbour.reason)
                        reversed_noise = check_region(spectrum, bounds, evidence, raw=contaminated,
                                                      noise_bounds_ppm=self.noise[::-1])
                        self.assertEqual(reversed_noise, result)

    def test_outside_tail_screen_requires_smoothed_noise_points(self):
        _, bounds, evidence, raw = self.inputs("clean_singlet", QUANTITATIVE_SETTINGS)
        raw = replace(raw, fid=raw.fid + _fid(((150, 0.10, 80),)))
        spectrum = process(raw, QUANTITATIVE_SETTINGS, regions_ppm=(bounds,))

        result = check_region(spectrum, bounds, evidence, raw=raw, noise_bounds_ppm=ppm_bounds((2043, 2048)))
        self.assertEqual(result.snr.status, "pass")
        self.assertEqual(result.status, "cannot be assessed", (result.flags, result.gaps))
        self.assertEqual(result.neighbour.gaps, ("Outside tail screen cannot run: too few smoothed noise points",))

    def test_outside_tail_screen_requires_a_kernel_that_fits(self):
        _, bounds, evidence, raw = self.inputs("clean_singlet")
        points = 96
        raw = replace(raw, fid=raw.fid[:points], complex_points=points, acquisition_time_s=points / raw.spectral_width_hz)
        spectrum = process(raw)
        gaps = _outside_tail_gaps(spectrum, bounds, self.noise, evidence.target_lines, PILOT, 0.01, broad=True)
        self.assertEqual(gaps, ("Outside tail screen cannot run: smoothing kernel does not fit the spectrum",))

    def test_resolved_unassigned_negative_line_requires_review(self):
        case = dict(self.cases["clean_singlet"], snr=10000)
        bounds, raw = ppm_bounds(case["bounds"]), make_raw(case)
        evidence = ComponentEvidence(
            target_lines=_assigned_lines(target_lines(case), 0), target_source="synthetic target model",
            foreign_source="synthetic foreign-line model", satellite_convention="absent",
            satellite_source="synthetic target model",
        )
        for area, status in ((0, "pass"), (-0.10, "cannot be assessed")):
            with self.subTest(area=area):
                contaminated = replace(raw, fid=raw.fid + _fid(((28, area, 1),)))
                spectrum = process(contaminated, QUANTITATIVE_SETTINGS, regions_ppm=(bounds,))
                result = check_region(spectrum, bounds, evidence, raw=contaminated, noise_bounds_ppm=self.noise)
                self.assertEqual(result.neighbour.status, status, result.neighbour.reason)
                self.assertEqual(result.status, status, (result.flags, result.gaps))
                if area:
                    self.assertIn("negative", result.neighbour.reason)

    def test_resolved_neighbour_inside_assignment_radius(self):
        case = dict(self.cases["assigned_triplet"], snr=30000)
        bounds, raw = ppm_bounds(case["bounds"]), make_raw(case)
        foreign = ((1.95, 0.5, 1),)
        raw = replace(raw, fid=raw.fid + _fid(foreign))
        spectrum = process(raw, SETTINGS, regions_ppm=(bounds,))
        evidence = ComponentEvidence(
            target_lines=_assigned_lines(target_lines(case)), target_source="fixture", foreign_source="fixture",
            satellite_convention="absent", satellite_source="fixture",
        )

        result = check_region(spectrum, bounds, evidence, raw=raw, noise_bounds_ppm=self.noise)
        self.assertEqual(result.neighbour.status, "cannot be assessed")
        self.assertEqual(result.neighbour.gaps, ("Unexpected peak at 5.00469 ppm",))

        evidence = replace(evidence, foreign_lines=_assigned_lines(foreign), foreign_source="fixture")
        result = check_region(spectrum, bounds, evidence, raw=raw, noise_bounds_ppm=self.noise)
        self.assertEqual(result.neighbour.status, "flag")
        self.assertEqual(result.neighbour.gaps, ())

    def test_neighbour_matches_target_before_prominence_screen(self):
        spectrum, bounds, evidence, raw = self.inputs("clean_singlet")
        noise = (self.noise[0] <= spectrum.ppm) & (spectrum.ppm <= self.noise[1])
        noise_sd = np.std(spectrum.data.real[noise], ddof=1)
        hz = spectrum.hz
        # The shallow dip beside the 2 Hz FWHM target is under 5 noise SD.
        target = 1 / (1 + hz**2)
        foreign = 2.3 / (1 + ((hz - 1.875) / 0.75)**2)
        data = np.where(noise, spectrum.data, 200 * noise_sd * (target + foreign))
        result = check_region(replace(spectrum, data=data), bounds, replace(evidence, foreign_source="fixture"),
                              raw=raw, noise_bounds_ppm=self.noise)
        self.assertEqual(result.neighbour.status, "cannot be assessed")
        self.assertEqual(result.neighbour.gaps, ("Unexpected peak at 5.00469 ppm",))

    def test_neighbour_matches_competing_doublet_assignments(self):
        bounds, raw = ppm_bounds((-100, 100)), make_raw({"id": "doublet", "snr": 100000})
        raw = replace(raw, fid=raw.fid - _fid(((0, 1, 1),)) + _fid(((1.25, 0.5, 1), (3.25, 0.5, 1))))
        spectrum = process(raw, SETTINGS, regions_ppm=(bounds,))
        # Both assignments are closer to the 1.3125 Hz maximum than to the one at 3.1875 Hz.
        lines = _assigned_lines(((0, 0.5, 1), (2, 0.5, 1)))
        for assigned in (lines, lines[::-1]):
            evidence = ComponentEvidence(
                target_lines=assigned, target_source="fixture", foreign_source="fixture",
                satellite_convention="absent", satellite_source="fixture",
            )
            result = check_region(spectrum, bounds, evidence, raw=raw, noise_bounds_ppm=self.noise)
            self.assertEqual(result.neighbour.status, "pass", result.neighbour.gaps)
