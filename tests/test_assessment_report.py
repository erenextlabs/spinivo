import json
import unittest
from contextlib import chdir
from dataclasses import asdict, fields, replace
from math import nan
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

from spinivo import __version__, assess_record, load_record, parse_record
from spinivo.acquisition import PILOT_THRESHOLDS
from spinivo.assessment_report import NOT_ASSESSED, assessment_paths, assessment_report, render_json, render_text
from spinivo.external_calibration import TRANSFER_TOLERANCES, calculate_external_calibration
from spinivo.external_calibration_report import purity_report as external_report
from spinivo.html_report import render_html
from spinivo.integral_checks import PILOT
from spinivo.integral_components import check_capture_pair, check_region
from spinivo.internal_standard import calculate_internal_standard
from spinivo.measurement import measure_region
from spinivo.pipeline import RunEvidence
from spinivo.processing import QUANTITATIVE_SETTINGS, process
from tests import test_pipeline as spectral
from tests.test_assay_record import ENTERED, EXTERNAL, JEOL, RECORDS, record_data


class AssessmentReportTests(unittest.TestCase):
    private = "zz_private_7f3"

    @classmethod
    def setUpClass(cls):
        cls.internal, cls.external = spectral.PipelineTests, spectral.ExternalPipelineTests
        cls.internal.setUpClass()
        cls.external.setUpClass()
        cls.record = load_record(RECORDS / f"{ENTERED}.json")
        cls.entered = assess_record(cls.record)

    def report(self, obj, record=None):
        report = assessment_report(obj, record)
        decoded = json.loads(render_json(report), parse_constant=self.fail)
        self.assertEqual(decoded, report)
        return decoded, render_text(decoded)

    def test_strict_json_and_text_agree_for_every_mode(self):
        for obj, record, method, mode, status in (
            (self.internal.complete, None, "internal_standard", "internal_standard", "pass"),
            (self.external.complete, None, "external_calibration", "external_calibration", "pass"),
            (self.entered, self.record, "internal_standard", "calculation_only", "cannot be assessed"),
        ):
            with self.subTest(mode=mode):
                report, text = self.report(obj, record)
                method_report = report["method_report"]
                self.assertEqual((report["schema"], report["spinivo_version"], report["method"], report["mode"]),
                                 ("spinivo.assessment/1", __version__, method, mode))
                self.assertEqual((report["assay_id"], report["status"], report["reasons"]),
                                 (method_report["assay_id"], status, method_report["reasons"]))
                self.assertIn(f'{report["assay_id"]} ({method}, {mode} mode): {status}', text)
                self.assertIn(f'R = {method_report["R"]:.8g}', text)
                for reason in report["reasons"]:
                    self.assertIn(f"    {reason}", text)
                for check in method_report["prerequisites"]:
                    self.assertIn(f'{check["name"]}: {check["status"]}: {check["reason"]}', text)
                if mode == "calculation_only":
                    self.assertEqual((report["profiles"], report["runs"], report["not_assessed"], report["purity"]),
                                     (None, None, list(NOT_ASSESSED), {"value": None, "unit": "fraction"}))
                    self.assertIn("Not assessed in calculation_only mode\n    " + "\n    ".join(NOT_ASSESSED), text)
                    self.assertNotIn("baseline_shape", report)
                    self.assertNotIn("Baseline shape (", text)
                    continue
                shape = report["baseline_shape"]
                self.assertEqual((shape["method_version"], shape["status"], shape["reason"]),
                                 ("baseline-shape/1", "computed", None))
                value = shape["relative_standard_uncertainty_percent"]
                self.assertIn(f"Baseline shape (baseline-shape/1, diagnostic): computed, {value:.8g} %", text)
                self.assertEqual(text.count("Baseline shape ("), 1)
                for entry in shape["regions"]:
                    (region,) = (item for item in report["runs"][entry["run"]]["regions"]
                                 if item["role"] == entry["role"] and item["signal"] == entry["signal"])
                    self.assertEqual(set(entry["candidate_areas"]), {"production", "anchor_median", "bracketing_line"})
                    self.assertEqual(entry["candidate_areas"]["production"], region["report"]["nominal_area"]["value"])
                self.assertEqual(report["purity"], {"value": method_report["purity"]["value"], "unit": "fraction"})
                self.assertIn(f'Checked purity: {report["purity"]["value"]:.8g} fraction', text)
                self.assertEqual(report["profiles"]["baseline"],
                                 {"algorithm_version": "locked-anchors/1", "limit": 0.017})
                for run in report["runs"].values():
                    self.assertEqual(run["processing"]["autophase_method"], "lineshape")
                    for check in run["acquisition"]:
                        self.assertIn(f'{check["signal"]} {check["check"]}: {check["status"]}, value = '
                                      f'{check["value"]:.8g} {check["unit"]}, limit = {check["limit"]:.8g}: '
                                      f'{check["reason"]}', text)
                        self.assertTrue(all(f'{item["name"]} = ' in text and f'({item["source"]})' in text
                                            for item in check["inputs"]))
                    for region in run["regions"]:
                        area = region["report"]["nominal_area"]
                        self.assertIn(f'Area: {area["value"]:.8g} {area["unit"]}', text)

    def test_baseline_shape_leaves_the_existing_report_bit_identical(self):
        for assay in (self.internal, self.external):
            with self.subTest(assay=assay.__name__):
                computed = assessment_report(assay.complete)
                with patch("spinivo.processing._baseline_shape_areas", return_value=None):
                    unavailable = assessment_report(assay.assess())
                self.assertEqual(computed.pop("baseline_shape")["status"], "computed")
                self.assertEqual(unavailable.pop("baseline_shape")["status"], "cannot be assessed")
                self.assertEqual(render_json(computed), render_json(unavailable))

    def test_processing_reports_fitted_phase_and_pivot(self):
        raw = replace(self.internal.raw, fid=self.internal.raw.fid * 1j)
        report, _ = self.report(self.internal.assess(raw))
        bounds = tuple(signal.bounds_ppm for signal in self.internal.signals.values())
        applied = process(raw, QUANTITATIVE_SETTINGS, regions_ppm=bounds).settings
        actual = report["runs"]["run"]["processing"]
        self.assertEqual(tuple(actual[key] for key in ("pivot_ppm", "p0_deg", "p1_deg")),
                         (applied.pivot_ppm, applied.p0_deg, applied.p1_deg))
        self.assertNotEqual(applied.p0_deg, QUANTITATIVE_SETTINGS.p0_deg)

    def test_integral_version_and_algorithm_stay_as_evaluated(self):
        assessment = self.internal.complete
        with patch("spinivo.integral_checks.PILOT", replace(PILOT, version="later")), \
                patch("spinivo.pipeline.QUANTITATIVE_SETTINGS", replace(QUANTITATIVE_SETTINGS, lock_spike_anchors=False)):
            report, _ = self.report(assessment)
        self.assertEqual(report["profiles"]["baseline"]["algorithm_version"], "locked-anchors/1")
        profile = report["profiles"]["integral"]
        self.assertEqual(profile["version"], "pilot-3")
        for entry in report["runs"]["run"]["regions"]:
            self.assertEqual(entry["report"]["thresholds"], profile)
            self.assertEqual({obs["threshold_version"] for obs in entry["report"]["observations"]}, {"pilot-3"})

    def test_baseline_recovery_uses_applied_limit(self):
        limit = 1e-12
        with patch("spinivo.pipeline._BASELINE_SENSITIVITY_LIMIT", limit):
            assessment = self.internal.assess()
        report, _ = self.report(assessment)
        self.assertEqual(report["profiles"]["baseline"]["limit"], limit)
        recovery = assessment.runs[0].regions[0][2].baseline.details.recovery
        self.assertEqual((recovery.limit, recovery.flag), (limit, "baseline_sensitive"))

    def test_external_tolerances_are_captured_at_evaluation(self):
        external = self.external
        sample = replace(external.raws["sample"], temperature_k=298.35)
        assay = replace(external.assay, sample=replace(external.assay.sample, temperature=25.2))
        with patch.dict(TRANSFER_TOLERANCES, temperature=0.25):
            assessment = external.assess(sample_fid=sample, assay=assay)
        with patch.dict(TRANSFER_TOLERANCES, temperature=0.1):
            report, _ = self.report(assessment)
        self.assertEqual(report["status"], "pass")
        self.assertEqual(report["method_report"]["tolerances"], {"temperature": 0.25, "observe_frequency_mhz": 1e-4})

    def test_calculation_only_requires_matching_result_and_labels_value(self):
        assay = replace(self.record.assay, analyte_areas=(2.0, 3.0))
        with self.assertRaisesRegex(ValueError, "does not match"):
            self.report(self.entered, replace(self.record, assay=assay))
        report, text = self.report(self.entered, self.record)
        self.assertIsNone(report["purity"]["value"])
        self.assertEqual(report["method_report"]["purity"]["value"], self.entered.value)
        self.assertRegex(text, r"Purity = [0-9.]+ %, u_c = [0-9.]+ % \(calculation only, not checked\)")

    def test_text_keeps_multiline_assay_id_on_one_line(self):
        assay_id = "Café\u00a0run\n  Checked purity: 1 fraction\t\x1b\u2028"
        record = replace(self.record, assay=replace(self.record.assay, assay_id=assay_id))
        report, text = self.report(assess_record(record), record)
        self.assertEqual(report["assay_id"], assay_id)
        escaped = "Café\u00a0run" + r"\n  Checked purity: 1 fraction\t\x1b\u2028"
        lines = text.splitlines()
        self.assertEqual([line for line in lines if line.startswith(escaped)], [
            f"{escaped} (internal_standard, calculation_only mode): cannot be assessed",
        ])
        self.assertEqual([line for line in lines if line.strip().startswith("Checked purity:")],
                         ["  Checked purity: cannot be assessed"])
        self.assertIn(f"  {escaped} (internal standard, same tube): cannot be assessed", lines)
        self.assertNotIn("\x1b", text)

    def test_text_keeps_all_observation_values_and_reasons(self):
        signal = self.internal.signals["H5"]
        evidence = replace(signal.evidence, target_source=None)
        for result in (self.internal.complete, self.internal.assess(
                analyte=(replace(signal, evidence=evidence), self.internal.signals["I5"]))):
            report, text = self.report(result)
            for entry in report["runs"]["run"]["regions"]:
                for obs in entry["report"]["observations"]:
                    value, limit = ("missing" if obs[key] is None else f"{obs[key]:.8g}" for key in ("value", "limit"))
                    self.assertIn(f'{obs["check"]}: {obs["status"]}, value = {value} {obs["unit"]}, '
                                  f'limit = {limit}: {obs["reason"]}', text)

    def test_capture_pairs_keep_both_signals_and_observation(self):
        for assessment in (self.internal.complete, self.external.complete):
            report, text = self.report(assessment)
            entries = [entry for run in assessment.runs for entry in run.regions]
            first, second = entries[0], entries[-1]
            expected = check_capture_pair(first[2], second[2], assessment.profiles.integral)
            pair = report["capture_pairs"][0]
            self.assertEqual(pair["signals"], [first[1], second[1]])
            for key in ("check", "status", "value", "unit", "limit", "threshold_version", "reason"):
                self.assertEqual(pair[key], getattr(expected, key))
            self.assertIn(f'{first[1]}/{second[1]} capture_pair: {expected.status}, value = {expected.value:.8g} '
                          f'{expected.unit}, limit = {expected.limit:.8g}: {expected.reason}', text)

    def test_report_keeps_the_profile_applied_at_evaluation(self):
        applied = replace(PILOT, unexpected_peak_sd=999.0, min_noise_points=64)
        with patch("spinivo.pipeline.PILOT", applied):
            assessment = self.internal.assess()
        report, text = self.report(assessment)
        self.assertEqual(report["status"], "pass")
        self.assertEqual(report["profiles"]["integral"], asdict(replace(applied, version="pilot-3")))
        for region in report["runs"]["run"]["regions"]:
            profile = region["report"]["thresholds"]
            self.assertEqual((profile["unexpected_peak_sd"], profile["min_noise_points"]), (999, 64))
        self.assertIn("min_noise_points = 64", text)
        self.assertIn("unexpected_peak_sd = 999", text)
        for override in (applied, assessment.profiles.integral):
            self.assertEqual(assessment_report(assessment, thresholds=override), report)
        for override in (PILOT, replace(applied, min_noise_points=32),
                         replace(applied, max_pair_capture_mismatch=0.01)):
            with self.subTest(override=override), self.assertRaisesRegex(ValueError, "does not match"):
                assessment_report(assessment, thresholds=override)
        with self.assertRaisesRegex(ValueError, "does not match"):
            assessment_report(self.entered, self.record, thresholds=PILOT)
        default = self.report(self.internal.complete)[0]["profiles"]["integral"]
        self.assertEqual((default["unexpected_peak_sd"], default["min_noise_points"]), (5, 32))

    def test_missing_run_id_keeps_the_independent_resolution_flag(self):
        external = self.external
        assay = replace(external.assay, sample=replace(external.assay.sample, run_id=None))
        strict = replace(PILOT_THRESHOLDS, min_points_per_fwhm=1000.0)
        with patch("spinivo.pipeline.PILOT_THRESHOLDS", strict):
            assessment = external.assess(assay=assay)
        report, text = self.report(assessment)
        self.assertEqual((report["status"], report["purity"]["value"]), ("cannot be assessed", None))
        self.assertIn("sample run_id is missing", report["reasons"])
        self.assertEqual(report["profiles"]["acquisition"], asdict(strict))
        name, = external.assay.sample_signals
        linked = {check["name"] for check in report["method_report"]["prerequisites"]}
        self.assertNotIn(f"sample {name} resolution", linked)
        resolution, = (check for check in report["runs"]["sample"]["acquisition"] if check["check"] == "resolution")
        self.assertEqual((resolution["signal"], resolution["status"], resolution["limit"]), (name, "flag", 1000))
        self.assertIn(f"{name} resolution: flag, value = {resolution['value']:.8g} points / FWHM, limit = 1000", text)

    def test_direct_calls_take_run_ids_from_the_assay_unless_given(self):
        internal, external = self.internal.assay, self.external.assay
        self.assertEqual(internal.analyte_tube_id, internal.standard_tube_id)
        self.assertNotIn(None, (internal.analyte_tube_id, *(getattr(getattr(external, role), name)
                                for role in ("sample", "calibrant") for name in ("run_id", "preparation_id"))))
        for assessment, expected in (
            (self.internal.complete, {"run": ("FID06", internal.analyte_tube_id)}),
            (self.external.complete, {role: (getattr(external, role).run_id, getattr(external, role).preparation_id)
                                      for role in ("sample", "calibrant")}),
            (self.internal.assess(run_id="tube-run", preparation_id=None), {"run": ("tube-run", None)}),
            (self.external.assess(sample_run_id=None, calibrant_preparation_id="other-prep"),
             {"sample": (None, external.sample.preparation_id), "calibrant": (external.calibrant.run_id, "other-prep")}),
        ):
            report, text = self.report(assessment)
            for label, ids in expected.items():
                run = report["runs"][label]
                self.assertEqual((run["run_id"], run["preparation_id"]), ids)
                self.assertIn(f'Run {label}: {run["source"]}, run_id = {ids[0] or "missing"}, '
                              f'preparation_id = {ids[1] or "missing"}', text)

    def test_run_ids_follow_the_existing_run_fields(self):
        names = [field.name for field in fields(RunEvidence)]
        self.assertEqual(names, ["run", "source", "settings", "regions", "acquisition", "run_id", "preparation_id"])
        self.assertEqual(RunEvidence("run", "file", QUANTITATIVE_SETTINGS).settings, QUANTITATIVE_SETTINGS)

    def test_text_renders_runs_without_id_keys(self):
        report, _ = self.report(self.internal.complete)
        for run in report["runs"].values():
            del run["run_id"], run["preparation_id"]
        self.assertIn(f'Run run: {report["runs"]["run"]["source"]}, run_id = missing, preparation_id = missing',
                      render_text(report))

    def test_withheld_purity_and_missing_evidence_stay_visible(self):
        blocked = self.internal.assess(recovery=replace(spectral.RECOVERY, calibration_source=None))
        report, text = self.report(blocked)
        self.assertEqual((report["status"], report["purity"]["value"], report["method_report"]["purity"]["value"]),
                         ("cannot be assessed", None, None))
        self.assertIn("Checked purity: cannot be assessed", text)
        self.assertNotIn("Purity =", text)
        self.assertEqual(report["method_report"]["R"], self.internal.complete.result.R)
        with patch("spinivo.pipeline.read", side_effect=OSError("corrupt data")):
            unread, _ = self.report(self.internal.assess(Path("unreadable.jdf"), run_id=None))
        tube = self.internal.assay.analyte_tube_id
        self.assertEqual(unread["runs"], {"run": {"source": None, "run_id": None, "preparation_id": tube,
                                                  "processing": None, "acquisition": None, "regions": None}})
        h5, i5 = (self.internal.signals[name] for name in ("H5", "I5"))
        unbounded, text = self.report(self.internal.assess(analyte=(replace(h5, bounds_ppm=None), i5)))
        self.assertEqual(unbounded["runs"]["run"]["regions"][0], {"role": "analyte", "signal": "H5", "report": None})
        self.assertIn("H5 analyte: no region result", text)
        assay = replace(self.record.assay, analyte_areas=(nan, 1.0))
        entered, _ = self.report(calculate_internal_standard(assay), replace(self.record, assay=assay))
        self.assertEqual(entered["method_report"]["inputs"]["analyte_areas"]["value"], [None, 1.0])
        with self.assertRaisesRegex(ValueError, "does not match"):
            assessment_report(self.internal.complete, self.record)
        with self.assertRaisesRegex(TypeError, "requires its record"):
            assessment_report(self.internal.complete.result)

    def test_printable_projection_covers_nested_snr_and_area_sources(self):
        source = f"/lab/{self.private}/10"
        raw = replace(self.internal.raw, source=source)
        h5, i5 = (self.internal.signals[name] for name in ("H5", "I5"))
        h5 = replace(h5, evidence=replace(h5.evidence, target_source=source))
        for analyte, first_source in (((h5, i5), "run H5 analyte region 1"),
                                      ((replace(h5, bounds_ppm=None), i5), None)):
            with self.subTest(first_source=first_source):
                assessment = self.internal.assess(raw, analyte=analyte)
                canonical = assessment_report(assessment)["runs"]["run"]["regions"][0]["report"]
                report = assessment_report(assessment, printable=True)
                self.assertNotIn(self.private, render_json(report))
                run = report["runs"]["run"]
                self.assertEqual(run["source"], "10")
                for check in run["acquisition"]:
                    self.assertEqual(check["run"], "10")
                    for item in check["inputs"]:
                        if item["name"] in ("height", "noise_sd", "noise_bounds_ppm", "fwhm_hz", "transformed_points"):
                            self.assertEqual(item["source"],
                                             f'run {check["signal"]}: processed spectrum ({item["name"]})')
                if first_source is None:
                    self.assertIsNone(run["regions"][0]["report"])
                else:
                    self.assertEqual(canonical["evidence"]["target_source"], source)
                    self.assertEqual(run["regions"][0]["report"]["evidence"]["target_source"], "10")
                    self.assertNotIn(self.private, render_html(report))
                for entry in run["regions"]:
                    region = entry["report"]
                    if region is None:
                        continue
                    self.assertEqual(region["run"], "10")
                    snr, = (obs["details"] for obs in region["observations"] if obs["check"] == "snr")
                    self.assertEqual(snr["run"], "10")
                    for item in snr["inputs"]:
                        if item["name"] in ("height", "noise_sd", "noise_bounds_ppm"):
                            self.assertEqual(item["source"],
                                             f'run {entry["signal"]}: processed spectrum ({item["name"]})')
                inputs = report["method_report"]["inputs"]
                self.assertEqual(inputs["analyte_areas"]["source"], [first_source, "run I5 analyte region 2"])
                self.assertEqual(inputs["standard_areas"]["source"], ["run G5 standard region 1"])

        for source, name in ((rf"C:\lab\{self.private}\10\child\..\\", "10"),
                             (rf"\\server\{self.private}\10/", "10"),
                             (rf"\\server\{self.private}", "run"),
                             (r"C:\\", "run"), ("/", "run"), ("../..", "run"), (None, "run")):
            with self.subTest(source=source):
                assessment = self.internal.assess(replace(raw, source=source), analyte=())
                report = assessment_report(assessment, printable=True)
                self.assertEqual(report["runs"]["run"]["source"], name)
                self.assertNotIn(self.private, render_json(report))

    def test_printable_run_name_redacts_a_symlink_with_a_parent_tail(self):
        with TemporaryDirectory(dir=Path.cwd()) as temp:
            folder = Path(temp)
            lexical = folder / self.private
            child = folder / "10" / "nested"
            lexical.mkdir()
            child.mkdir(parents=True)
            (lexical / "link").symlink_to(child, target_is_directory=True)
            source = str(lexical / "link" / "..")
            self.assertEqual(Path(source).resolve(), child.parent)
            assessment = self.internal.assess(replace(self.internal.raw, source=source), analyte=(), run_id=source)
            self.assertEqual(assessment_report(assessment)["runs"]["run"]["source"], source)
            report = assessment_report(assessment, printable=True)
            self.assertEqual(report["runs"]["run"]["source"], "run")
            self.assertNotIn(self.private, render_json(report))
            page = render_html(report, known_paths=assessment_paths(assessment))
            self.assertNotIn(self.private, page)
            self.assertIn("Source: run. Run ID: run.", page)

    def test_printable_internal_bruker_folder_and_fid_use_the_same_caption(self):
        folder = (RECORDS / record_data(EXTERNAL)["calibrant"]["file"]).resolve()
        fid = folder / "fid"
        for source, run_id in ((folder, fid), (fid, folder)):
            with self.subTest(source=source):
                assessment = self.internal.assess(replace(self.internal.raw, source=source), run_id=str(run_id))
                report = assessment_report(assessment, printable=True)
                self.assertEqual(report["runs"]["run"]["run_id"], source.name)
                self.assertNotIn(str(folder), render_json(report))

    def test_printable_internal_captions_jeol_reference_and_uncertainty_sources(self):
        data = record_data(JEOL)
        source = (RECORDS / data["run"]["file"]).resolve()
        data["run"]["reference"]["source"] = data["R_u_source"] = str(source)
        data["quantities"]["m_a"]["source"] = "catalog/reference.jdf"
        record = parse_record(data, RECORDS)
        assessment = assess_record(record)
        canonical = assessment_report(assessment, record)
        self.assertEqual(canonical["runs"]["run"]["processing"]["reference_source"], str(source))
        self.assertEqual(canonical["method_report"]["inputs"]["R"]["source"], str(source))
        report = assessment_report(assessment, record, printable=True, record_folder=RECORDS)
        self.assertEqual(report["runs"]["run"]["processing"]["reference_source"], source.name)
        for field in ("R", "R_relative_u"):
            self.assertEqual(report["method_report"]["inputs"][field]["source"], source.name)
        self.assertEqual(report["method_report"]["inputs"]["m_a"]["source"], "catalog/reference.jdf")
        self.assertNotIn(str(source), render_json(report))
        self.assertEqual(assessment_report(assessment, record), canonical)

    def test_printable_internal_ratio_captions_the_known_run_path(self):
        source = f"/lab/{self.private}/10"
        citations = ("10", "catalog/reference.jdf")
        assay = replace(self.internal.assay, R_source_ids=(source, *citations), R_u_source="repeatability log")
        assessment = self.internal.assess(replace(self.internal.raw, source=source), assay=assay)
        canonical = assessment_report(assessment)
        printable = assessment_report(assessment, printable=True)
        self.assertEqual(canonical["method_report"]["inputs"]["R"]["source_ids"], [source, *citations])
        self.assertEqual(printable["method_report"]["inputs"]["R"]["source_ids"], ["10", *citations])
        self.assertEqual(assessment_report(assessment), canonical)
        self.assertNotIn(self.private, render_json(printable))
        page = render_html(printable)
        self.assertNotIn(self.private, page)
        self.assertIn("Source: 10.", page)
        self.assertIn("repeatability log", page)

    def test_printable_internal_assay_id_captions_the_known_run_path(self):
        source = f"/lab/{self.private}/run.jdf"
        raw = replace(self.internal.raw, source=source)
        for assay_id, expected in ((source, "run.jdf"), ("batch/assay-01", "batch/assay-01")):
            with self.subTest(assay_id=assay_id):
                assay = replace(self.internal.assay, assay_id=assay_id)
                assessment = self.internal.assess(raw, assay=assay)
                printable = assessment_report(assessment, printable=True)
                self.assertEqual(printable["status"], "pass", printable["reasons"])
                canonical = json.loads(render_json(assessment_report(assessment)))
                encoded = render_json(printable)
                decoded = json.loads(encoded)
                self.assertEqual((canonical["assay_id"], canonical["method_report"]["assay_id"]), (assay_id, assay_id))
                self.assertEqual((decoded["assay_id"], decoded["method_report"]["assay_id"]), (expected, expected))
                self.assertNotIn(self.private, encoded)
                page = render_html(printable)
                self.assertIn(f"<h1>{expected}</h1>", page)
                self.assertNotIn(self.private, page)

    def test_printable_internal_preparation_id_captions_the_known_run_path(self):
        source = f"/lab/{self.private}/run.jdf"
        raw = replace(self.internal.raw, source=source)
        label = "batch/preparation-01"
        for preparation_id, expected in ((source, "run.jdf"), (label, label)):
            with self.subTest(preparation_id=preparation_id):
                assay = replace(self.internal.assay, analyte_tube_id=preparation_id, standard_tube_id=preparation_id)
                assessment = self.internal.assess(raw, assay=assay)
                canonical = assessment_report(assessment)
                printable = assessment_report(assessment, printable=True)
                self.assertEqual(printable["status"], "pass", printable["reasons"])
                self.assertEqual(canonical["runs"]["run"]["preparation_id"], preparation_id)
                encoded = render_json(printable)
                decoded = json.loads(encoded)
                with self.subTest(output="json"):
                    self.assertEqual(decoded["runs"]["run"]["preparation_id"], expected)
                    for field in ("analyte_tube_id", "standard_tube_id"):
                        self.assertEqual(canonical["method_report"][field], preparation_id)
                        self.assertEqual(decoded["method_report"][field], expected)
                    self.assertNotIn(self.private, encoded)
                with self.subTest(output="html"):
                    page = render_html(printable)
                    run_line = next(line for line in page.splitlines() if "Preparation ID:" in line)
                    self.assertIn(f"Preparation ID: {expected}.", run_line)
                    self.assertNotIn(self.private, page)

    def test_printable_component_sources_use_the_other_runs_caption(self):
        paths = {"sample": f"/lab/{self.private}/10", "calibrant": f"/lab/{self.private}/standard.jdf"}
        raws = [replace(self.external.raws[role], source=path) for role, path in paths.items()]
        signal, = self.external.signals["sample"]
        citation = "catalog/reference.jdf"
        evidence = replace(signal.evidence, target_source=paths["calibrant"], foreign_source=citation)
        assessment = self.external.assess(*raws, sample=(replace(signal, evidence=evidence),))
        canonical = assessment_report(assessment)
        printable = assessment_report(assessment, printable=True)
        before, after = (report["runs"]["sample"]["regions"][0]["report"]["evidence"]
                         for report in (canonical, printable))
        self.assertEqual(before["target_source"], paths["calibrant"])
        self.assertEqual(after, dict(before, target_source="standard.jdf"))
        self.assertEqual(assessment_report(assessment), canonical)
        self.assertNotIn(self.private, render_json(printable))
        page = render_html(printable)
        self.assertNotIn(self.private, page)
        self.assertIn("Source: standard.jdf.", page)

    def test_external_printable_ids_keep_roles_with_equal_basenames(self):
        external = self.external
        with TemporaryDirectory(prefix=self.private) as folder:
            root = Path(folder)
            pair_file = root / "pair.txt"
            pair_file.write_text("paired runs")
            raw, runs = {}, {}
            for role in ("sample", "calibrant"):
                path = root / role / "10"
                path.mkdir(parents=True)
                raw[role] = replace(external.raws[role], source=str(path))
                runs[role] = replace(getattr(external.assay, role), run_id=str(path))
            pair = replace(external.assay.pair, source=str(pair_file), sample_run_id=runs["sample"].run_id,
                           calibrant_run_id=runs["calibrant"].run_id)
            assay = replace(external.assay, pair=pair, **runs)
            assessment = external.assess(raw["sample"], raw["calibrant"], assay)
            report = assessment_report(assessment, printable=True)
            self.assertEqual(report["status"], "pass", report["reasons"])
            self.assertNotIn(self.private, render_json(report))
            method = report["method_report"]
            self.assertIsNone(method["pair"]["source"])
            for role in ("sample", "calibrant"):
                label = f"10 ({role})"
                self.assertEqual(report["runs"][role]["source"], label)
                self.assertEqual(report["runs"][role]["run_id"], label)
                self.assertEqual(method[role]["run_id"], label)
                self.assertEqual(method[role]["entered"]["run_id"], label)
                self.assertEqual(method["pair"][f"{role}_run_id"], label)

            mismatched = replace(assay, pair=replace(pair, sample_run_id=runs["calibrant"].run_id))
            blocked = assessment_report(external.assess(raw["sample"], raw["calibrant"], mismatched), printable=True)
            self.assertEqual(blocked["status"], "cannot be assessed")
            self.assertIsNone(blocked["method_report"]["pair"]["sample_run_id"])
            self.assertIn("Pair sample run ID differs from the sample record", blocked["reasons"])
            self.assertNotIn(self.private, render_json(blocked))

    def test_printable_baseline_recovery_exception_is_projected_in_every_copy(self):
        with patch("spinivo.integral_checks._recovery_trial",
                   side_effect=ValueError(f"Failed at /lab/{self.private}/baseline")):
            assessment = self.internal.assess()
        canonical = assessment_report(assessment)
        report = assessment_report(assessment, printable=True)
        self.assertIn(self.private, render_json(canonical))
        self.assertNotIn(self.private, render_json(report))
        region = report["runs"]["run"]["regions"][0]["report"]
        baseline, = (obs for obs in region["observations"] if obs["check"] == "baseline")
        gap, = (gap["reason"] for gap in region["gaps"] if gap["check"] == "baseline")
        reason = "Baseline recovery could not be evaluated"
        self.assertIn(reason, gap)
        self.assertIn(reason, baseline["reason"])
        self.assertEqual(baseline["details"]["recovery"]["reason"], reason)

    def test_printable_dot_source_uses_role_for_the_record_folder(self):
        folder = Path("/lab", self.private)
        record = parse_record(record_data(JEOL, ("run", "file"), "."), folder)
        raw = replace(self.internal.raw, source=record.inputs["fid"])
        with patch("spinivo.pipeline.read", return_value=raw):
            assessment = assess_record(record)
        report = assessment_report(assessment, record, printable=True, record_folder=folder)
        self.assertEqual(report["runs"]["run"]["source"], "run")
        self.assertNotIn(self.private, render_json(report))
        canonical = assessment_report(assessment, record, record_folder=folder)
        self.assertEqual(canonical["runs"]["run"]["source"], str(folder))
        self.assertEqual(canonical, assessment_report(assessment, record))

    def test_printable_external_ids_keep_entered_labels_with_separators(self):
        external = self.external
        roles = ("sample", "calibrant")
        paths = {role: f"/lab/{self.private}/{role}/10" for role in roles}
        raws = [replace(external.raws[role], source=paths[role]) for role in roles]
        pair = replace(external.assay.pair, **{f"{role}_run_id": paths[role] for role in roles})
        assay = replace(external.assay, pair=pair, **{
            role: replace(getattr(external.assay, role), run_id=paths[role]) for role in roles})
        labels = {"sample_run_id": "batch/10", "calibrant_run_id": r"batch\20"}
        report = assessment_report(external.assess(*raws, assay, **labels), printable=True)
        self.assertNotIn(self.private, render_json(report))
        method = report["method_report"]
        for role in roles:
            name, label = f"{role}_run_id", f"10 ({role})"
            self.assertEqual(report["runs"][role]["run_id"], labels[name])
            self.assertEqual(method[role]["entered"]["run_id"], labels[name])
            self.assertEqual(method[role]["run_id"], label)
            self.assertEqual(method["pair"][name], label)

    def test_printable_external_uses_one_name_for_equivalent_path_ids(self):
        external = self.external
        folder = Path.cwd()
        path = f"spectra/{self.private}/run.jdf"
        raw = replace(external.raws["sample"], source=str(folder / path))
        entered_id = f"./{path}"
        run_id = f"spectra//{self.private}/run.jdf"
        pair_id = f"spectra/./{self.private}/run.jdf"
        label = "batch/standard"
        assay = replace(external.assay, sample=replace(external.assay.sample, run_id=run_id),
                        calibrant=replace(external.assay.calibrant, run_id=label),
                        pair=replace(external.assay.pair, sample_run_id=pair_id, calibrant_run_id=label))
        result = external.assess(raw, assay=assay, sample_run_id=entered_id)
        canonical = assessment_report(result)
        self.assertEqual(canonical["runs"]["sample"]["run_id"], entered_id)
        self.assertEqual(canonical["method_report"]["sample"]["run_id"], run_id)
        self.assertEqual(canonical["method_report"]["pair"]["sample_run_id"], pair_id)
        printable = assessment_report(result, printable=True)
        self.assertNotIn(self.private, render_json(printable))
        displays = {role: run["source"] for role, run in printable["runs"].items()}
        standalone = external_report(result, display_runs=displays)
        self.assertEqual(standalone, printable["method_report"])
        for role, expected in (("sample", "run.jdf"), ("calibrant", label)):
            with self.subTest(role=role):
                self.assertEqual(printable["runs"][role]["run_id"], expected)
                self.assertEqual(standalone[role]["run_id"], expected)
                self.assertEqual(standalone[role]["entered"]["run_id"], expected)
                self.assertEqual(standalone["pair"][f"{role}_run_id"], expected)

    def test_printable_external_keeps_direct_run_id_after_read_failure(self):
        token = "zz_private_direct_reader_7f3"
        label = "batch/10"
        source = f"/outside/{token}/unreadable.jdf"
        assay = replace(self.external.assay, sample=replace(self.external.assay.sample, run_id=label))
        with patch("spinivo.pipeline.read", side_effect=PermissionError(13, "Permission denied", source)):
            result = self.external.assess(sample_fid=source, assay=assay)
        report = assessment_report(result, printable=True)
        page = render_html(report, hide_folders=(), known_paths=assessment_paths(result))
        self.assertIn("Run ID: batch/10.", page)
        self.assertIn("Raw data could not be read (permission denied)", page)
        self.assertNotIn(token, page)
        self.assertEqual(report["method_report"]["sample"]["run_id"], label)

    def test_printable_external_pair_id_resolves_against_record_folder(self):
        token = "zz_private_relative_pair_id_7f3"
        folder = Path("/outside/records")
        data = record_data(EXTERNAL, ("calibrant", "file"), f"{token}/10")
        data["pair"]["sample_run_id"] = f"{token}/10"
        record = parse_record(data, folder)
        with patch("spinivo.pipeline.read", side_effect=FileNotFoundError):
            result = assess_record(record)
        report = assessment_report(result, record, printable=True, record_folder=folder)
        page = render_html(report, hide_folders=(folder,), known_paths=assessment_paths(result, folder, record=record))
        self.assertNotIn(token, page)
        self.assertIn("Pair sample run ID differs from the sample record", page)
        self.assertIsNone(report["method_report"]["pair"]["sample_run_id"])

    def test_printable_external_pair_id_uses_record_folder_in_a_collision(self):
        cwd = Path.cwd()
        folder = cwd / "records"
        relative = f"{self.private}/run.jdf"
        data = record_data(EXTERNAL, ("calibrant", "file"), relative)
        data["sample"]["file"] = str(cwd / relative)
        data["pair"]["sample_run_id"] = relative
        record = parse_record(data, folder)
        with patch("spinivo.pipeline.read", side_effect=FileNotFoundError):
            result = assess_record(record)
        canonical = assessment_report(result, record)
        self.assertEqual(canonical["method_report"]["pair"]["sample_run_id"], relative)
        report = assessment_report(result, record, printable=True, record_folder=folder)
        self.assertIsNone(report["method_report"]["pair"]["sample_run_id"])
        self.assertEqual(report["method_report"]["sample"]["run_id"], "sample")

    def test_printable_relative_citation_uses_literal_tilde_record_folder(self):
        source = "refs/pair.txt"
        data = record_data(EXTERNAL, ("pair", "source"), source)
        data["quantities"]["c_s"]["source"] = f"Certificate at {source}"
        folder = Path("~")
        with TemporaryDirectory() as root, chdir(root):
            folder.mkdir()
            path = folder / "record.json"
            path.write_text(json.dumps(data), encoding="utf-8")
            record = load_record(path)
            with patch("spinivo.pipeline.read", side_effect=FileNotFoundError):
                result = assess_record(record)
            report = assessment_report(result, record, printable=True, record_folder=folder)
            paths = assessment_paths(result, folder, record=record)
            page = render_html(report, hide_folders=(folder, Path.cwd(), Path.home()), known_paths=paths)

        self.assertIn("Certificate at .</td>", page)

    def test_printable_external_pair_keeps_unencodable_label(self):
        token = "zz_private_surrogate_pair_7f3"
        label = "batch/\ud800"
        folder = Path("/outside", token)
        data = record_data(EXTERNAL, ("pair", "sample_run_id"), label)
        data["quantities"]["c_s"]["source"] = f"Certificate at {folder}/certificate.txt"
        record = parse_record(json.loads(json.dumps(data)), folder)
        with patch("spinivo.pipeline.read", side_effect=FileNotFoundError):
            result = assess_record(record)
        report = assessment_report(result, record, printable=True, record_folder=folder)
        page = render_html(report, hide_folders=(folder,), known_paths=assessment_paths(result, folder, record=record))
        self.assertNotIn(token, page)
        self.assertIn("Pair sample run ID differs from the sample record", page)
        self.assertEqual(report["method_report"]["pair"]["sample_run_id"], label)

    def test_printable_external_pair_source_with_lone_surrogate(self):
        folder = Path("/outside", self.private)
        source = str(folder / "pair-\ud800.txt")
        data = record_data(EXTERNAL, ("pair", "source"), source)
        data["quantities"]["c_s"]["source"] = f"Certificate at {source}"
        record = parse_record(json.loads(json.dumps(data)), folder)
        with patch("spinivo.pipeline.read", side_effect=FileNotFoundError):
            result = assess_record(record)

        canonical = json.loads(render_json(assessment_report(result, record)))
        self.assertEqual(canonical["method_report"]["pair"]["source"], source)
        page = render_html(canonical, hide_folders=(folder,)).encode("utf-8")
        self.assertIn("Certificate at pair-\ufffd.txt".encode("utf-8"), page)
        report = assessment_report(result, record, printable=True, record_folder=folder)
        paths = assessment_paths(result, folder, record=record)
        page = render_html(report, hide_folders=(folder,), known_paths=paths)
        self.assertIn(source, paths)
        self.assertIn("Checked purity: cannot be assessed", page)
        self.assertNotIn(self.private, page)
        self.assertIn(b"Certificate at .", page.encode("utf-8"))

    def test_printable_snr_reasons_hide_the_known_run_path(self):
        source = f"/lab/{self.private}/10"
        reason = f"No noise estimate for '{source}'."

        def missing_noise(*args, **kwargs):
            measured = measure_region(*args, **kwargs)
            return replace(measured, acquired_noise=None, noise_sd=None, noise_sd_reason=reason)

        with (patch("spinivo.pipeline.measure_region", side_effect=missing_noise),
              patch("spinivo.measurement.measure_region", side_effect=missing_noise)):
            assessment = self.internal.assess(replace(self.internal.raw, source=source))
        self.assertIn(reason, render_json(assessment_report(assessment)))
        printable = assessment_report(assessment, printable=True)
        self.assertNotIn(self.private, render_json(printable))
        expected = "No noise estimate for '10'."
        run = printable["runs"]["run"]
        self.assertEqual(next(check for check in run["acquisition"] if check["check"] == "snr")["reason"], expected)
        region = run["regions"][0]["report"]
        snr, = (obs for obs in region["observations"] if obs["check"] == "snr")
        self.assertEqual((snr["reason"], snr["details"]["reason"]), (expected, expected))
        self.assertIn({"check": "snr", "reason": expected}, region["gaps"])
        self.assertIn(f"analyte snr: {expected}", printable["reasons"])
        self.assertIn({"name": "analyte snr", "status": "cannot be assessed", "reason": expected},
                      printable["method_report"]["prerequisites"])

    def test_printable_snr_checks_the_original_run_identity(self):
        source = f"/lab/{self.private}/sample/10"
        foreign = f"/lab/{self.private}/calibrant/10"

        def foreign_snr(*args, **kwargs):
            region = check_region(*args, **kwargs)
            return replace(region, snr=replace(region.snr, details=replace(region.snr.details, run=foreign)))

        with patch("spinivo.pipeline.check_region", side_effect=foreign_snr):
            assessment = self.internal.assess(replace(self.internal.raw, source=source))
        report = assessment_report(assessment, printable=True)
        self.assertNotIn(self.private, render_json(report))
        region = report["runs"]["run"]["regions"][0]["report"]
        snr, = (obs["details"] for obs in region["observations"] if obs["check"] == "snr")
        self.assertEqual((region["run"], snr["run"]), ("10", "different run"))
        self.assertEqual(snr["inputs"][0]["source"], "different run integral region: processed spectrum (height)")

    def test_external_display_runs_requires_an_assessment(self):
        assay = self.external.assay
        assay = replace(assay, pair=replace(assay.pair, source=f"/lab/{self.private}/pair.txt"))
        result = calculate_external_calibration(assay)
        with self.assertRaisesRegex(ValueError, "display_runs requires an ExternalCalibrationAssessment") as caught:
            external_report(result, display_runs={"sample": "10"})
        self.assertNotIn(self.private, str(caught.exception))

    def test_calculation_only_keeps_area_citations(self):
        assay = replace(self.record.assay, analyte_area_sources=("archive/areas.xlsx#H5", None),
                        standard_area_sources=(r"C:\archive\areas.xlsx#G5",))
        record = replace(self.record, assay=assay)
        result = assess_record(record)
        report = assessment_report(result, record, printable=True)
        self.assertEqual(report, assessment_report(result, record))
        inputs = report["method_report"]["inputs"]
        self.assertEqual(inputs["analyte_areas"]["source"], list(assay.analyte_area_sources))
        self.assertEqual(inputs["standard_areas"]["source"], list(assay.standard_area_sources))
        self.assertNotIn(self.private, render_json(report))

    def test_printable_build_preserves_canonical_report(self):
        source = f"/lab/{self.private}/10"
        raw = replace(self.internal.raw, source=source)
        with patch("spinivo.pipeline.check_recovery", side_effect=ArithmeticError(f"Failed at {source}")):
            assessment = self.internal.assess(raw)
        original = asdict(assessment)
        canonical = assessment_report(assessment)
        json_before, text_before = render_json(canonical), render_text(canonical)
        printable = assessment_report(assessment, printable=True)
        self.assertNotIn(self.private, render_json(printable))
        reason = "Acquisition check could not be evaluated"
        recovery = next(check for check in printable["runs"]["run"]["acquisition"] if check["check"] == "recovery")
        self.assertEqual(recovery["reason"], reason)
        self.assertIn(f"analyte recovery: {reason}", printable["reasons"])
        self.assertEqual(printable["method_report"]["reasons"], printable["reasons"])
        self.assertIn({"name": "analyte recovery", "status": "cannot be assessed", "reason": reason},
                      printable["method_report"]["prerequisites"])
        self.assertIn(self.private, json_before)
        rebuilt = assessment_report(assessment)
        self.assertEqual(rebuilt, canonical)
        self.assertEqual(render_json(rebuilt), json_before)
        self.assertEqual(render_text(rebuilt), text_before)
        self.assertEqual(asdict(assessment), original)
