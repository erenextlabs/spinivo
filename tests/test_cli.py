import json
import os
import subprocess
import sys
import unittest
from contextlib import redirect_stderr, redirect_stdout
from copy import deepcopy
from dataclasses import replace
from errno import EACCES
from html import escape
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

from spinivo import RecordError, UnsupportedInput, assess_record, load_record, read
from spinivo.assessment_report import assessment_report, render_json, render_text
from spinivo.cli import main
from tests import test_assay_record as records
from tests.test_readers import BRUKER, JEOL, JEOL_ARRAY, PROJECT


def write_synthetic_bruker(path, raw):
    """Store the assay test's synthetic trace so both CLI entry points can read it."""
    path.mkdir()
    parameters = {
        "NUC1": "<1H>", "AQ_mod": 3, "TD": 2 * raw.complex_points, "BYTORDA": 0, "DTYPA": 2,
        "SW_h": raw.spectral_width_hz, "SFO1": raw.observe_frequency_mhz, "BF1": raw.observe_frequency_mhz,
        "O1": raw.carrier_ppm * raw.observe_frequency_mhz, "PULPROG": f"<{raw.pulse_program}>",
        "D": f"(0..1)\n0 {raw.relaxation_delay_s}", "P": f"(0..1)\n0 {raw.pulse_width_us}",
        "GRPDLY": 1e-9, "NC": 0, "DS": 0, "NS": raw.scans or 32,
        "RG": raw.receiver_gain or 30, "TE": raw.temperature_k or 298.15,
    }
    (path / "acqus").write_text("".join(f"##${key}= {value}\n" for key, value in parameters.items()) + "##END=\n",
                               encoding="utf-8")
    (path / "fid").write_bytes(raw.fid.astype("<c16").tobytes())


class CLITests(unittest.TestCase):
    def setUp(self):
        self.root = Path(self.enterContext(TemporaryDirectory()))

    def run_cli(self, *args, env=None, **kwargs):
        return subprocess.run(
            [sys.executable, "-m", "spinivo", *map(str, args)], cwd=PROJECT, timeout=30,
            env={**os.environ, "PYTHONPATH": "src", **(env or {})}, **kwargs,
        )

    def invoke(self, *args):
        argv = list(map(str, args))
        stdout, stderr = StringIO(), StringIO()
        with redirect_stdout(stdout), redirect_stderr(stderr):
            code = main(argv)
        result = code, stdout.getvalue(), stderr.getvalue()
        completed = self.run_cli(*argv, capture_output=True, text=True)
        self.assertEqual((completed.returncode, completed.stdout, completed.stderr), result)
        for output in result[1:]:
            if output:
                self.assertTrue(output.endswith("\n"))
                self.assertFalse(output.endswith("\n\n"))
        return result

    def write_record(self, data):
        path = self.root / "record.json"
        path.write_text(json.dumps(data), encoding="utf-8")
        return path

    def assert_assessment(self, path, status, *, purity_available=False):
        record = load_record(path)
        report = assessment_report(assess_record(record), record)
        self.assertEqual(report["status"], status, report["reasons"])
        self.assertEqual(report["method_report"]["purity"]["value"] is not None, purity_available)
        self.assertEqual(self.invoke("assess", path), (0, render_text(report) + "\n", ""))
        code, stdout, stderr = self.invoke("assess", path, "--format", "json")
        self.assertEqual((code, stdout, stderr), (0, render_json(report) + "\n", ""))
        self.assertEqual(json.loads(stdout, parse_constant=self.fail), report)

    def assert_html_path_contract(self, path, token):
        outputs = {}
        for format_name in ("html", "json", "text"):
            stdout, stderr = StringIO(), StringIO()
            with redirect_stdout(stdout), redirect_stderr(stderr):
                code = main(["assess", str(path), "--format", format_name])
            self.assertEqual((code, stderr.getvalue()), (0, ""))
            outputs[format_name] = stdout.getvalue()
        self.assertNotIn(token, outputs["html"])
        self.assertIn(token, outputs["json"])
        self.assertIn(token, outputs["text"])
        return outputs["html"], json.loads(outputs["json"])

    def test_complete_spectral_assessments(self):
        spectral = records.SpectralRecordTests
        spectral.setUpClass()
        for name, raw in spectral.raws.items():
            write_synthetic_bruker(self.root / name, raw)
        for original in (spectral.internal, spectral.external):
            data = deepcopy(original)
            if "pair" in data:
                data["pair"]["source"] = str(records.RECORDS / data["pair"]["source"])
                data["scale"]["storage_scales"] = ["NC=0", "NC=0"]
            with self.subTest(mode=data["mode"]):
                self.assert_assessment(self.write_record(data), "pass", purity_available=True)

    def test_committed_assessments(self):
        for name in (records.JEOL, records.EXTERNAL, records.ENTERED):
            with self.subTest(record=name):
                self.assert_assessment(records.RECORDS / f"{name}.json", "cannot be assessed",
                                       purity_available=name == records.ENTERED)

    def test_html_format_is_only_for_assess(self):
        code, stdout, stderr = self.invoke("assess", records.RECORDS / f"{records.ENTERED}.json", "--format", "html")
        self.assertEqual((code, stderr), (0, ""))
        self.assertTrue(stdout.startswith("<!DOCTYPE html>"))
        for command in ("inspect", "compare"):
            with self.subTest(command=command):
                code, stdout, stderr = self.invoke(command, "--help")
                self.assertEqual((code, stderr), (0, ""))
                self.assertNotIn("html", stdout)
                code, stdout, stderr = self.invoke(command, "unused", "--format", "html")
                self.assertEqual((code, stdout), (2, ""))
                self.assertIn("invalid choice", stderr)

    def test_html_format_writes_utf8_bytes(self):
        data = {**records.record_data(records.ENTERED), "assay_id": "Café 測定"}
        result = self.run_cli("assess", self.write_record(data), "--format", "html",
                              env={"PYTHONIOENCODING": "ascii"}, capture_output=True)
        self.assertEqual((result.returncode, result.stderr), (0, b""))
        self.assertIn("<h1>Café 測定</h1>", result.stdout.decode("utf-8"))

    def test_html_for_committed_assessments_hides_local_folders(self):
        for path in sorted(records.RECORDS.glob("*.json")):
            with self.subTest(record=path.name):
                code, page, stderr = self.invoke("assess", path, "--format", "html")
                self.assertEqual((code, stderr), (0, ""))
                for folder in (Path.cwd(), Path.home(), path.parent):
                    self.assertNotIn(escape(str(folder)), page)

    def test_html_hides_record_folder_in_pair_file_error(self):
        data = records.record_data(records.EXTERNAL)
        for role in ("sample", "calibrant"):
            data[role]["file"] = str((records.RECORDS / data[role]["file"]).resolve())
        filename = "p" * 512
        data["pair"]["source"] = filename
        path = self.write_record(data)
        pair_path = str(path.parent.resolve() / filename)

        code, page, stderr = self.invoke("assess", path, "--format", "html")
        self.assertEqual((code, stderr), (0, ""))
        self.assertIn("Pair file", page)
        self.assertNotIn(filename, page)
        self.assertNotIn(escape(str(path.parent.resolve())), page)

        code, output, stderr = self.invoke("assess", path)
        self.assertEqual((code, stderr), (0, ""))
        self.assertIn(pair_path, output)
        code, output, stderr = self.invoke("assess", path, "--format", "json")
        self.assertEqual((code, stderr), (0, ""))
        self.assertTrue(any(pair_path in reason for reason in json.loads(output)["reasons"]))

    def test_html_reader_permission_error_without_run_source(self):
        token = "zz_private_reader_7f3"
        folder = self.root / token / "data"
        file = folder / "unreadable.jdf"
        data = records.record_data(records.JEOL, ("run", "file"), str(file))
        data["quantities"]["M_a"]["source"] = f"Stored alongside {folder.parent}"
        with patch("spinivo.pipeline.read", side_effect=PermissionError(EACCES, "Permission denied", file)):
            page, report = self.assert_html_path_contract(self.write_record(data), token)
        self.assertIsNone(report["runs"]["run"]["source"])
        self.assertIn("Raw data could not be read (permission denied)", page)
        self.assertIn("Stored alongside .", page)

    def test_html_external_pair_error_outside_record_folder(self):
        token = "zz_private_pair_7f3"
        data = records.record_data(records.EXTERNAL)
        for role in ("sample", "calibrant"):
            data[role]["file"] = str((records.RECORDS / data[role]["file"]).resolve())
        record_folder = self.root / "record"
        record_folder.mkdir()
        external = self.root / token
        external.mkdir()
        target = external / "attestation.txt"
        target.write_text("paired runs", encoding="utf-8")
        alias = self.root / f"{token}_alias" / "pair.txt"
        alias.parent.mkdir()
        alias.symlink_to(target)
        data["pair"]["source"] = f"../{alias.parent.name}/{alias.name}"
        data["quantities"]["c_s"]["source"] = f'Certificate at {target} (entered as {data["pair"]["source"]})'
        path = record_folder / "record.json"
        path.write_text(json.dumps(data), encoding="utf-8")
        with patch("spinivo.external_calibration.open", side_effect=PermissionError(EACCES, "Permission denied", alias)):
            page, _ = self.assert_html_path_contract(path, token)
        self.assertIn("Pair file could not be read (permission denied)", page)
        self.assertIn("Certificate at . (entered as .)", page)

    def test_html_external_run_mismatch_hides_file_path(self):
        token = "zz_private_mismatch_7f3"
        data = records.record_data(records.EXTERNAL)
        declared = self.root / token / "entered.jdf"
        actual = self.root / token / "actual.jdf"
        data["sample"].update(file=str(declared), run_id="batch/10")
        data["pair"].update(source=str(records.RECORDS / data["pair"]["source"]), sample_run_id="batch/11")
        data["calibrant"]["file"] = str(BRUKER)
        path = self.write_record(data)
        record = load_record(path)
        raw = replace(read(JEOL), source=actual)
        calibrant = read(BRUKER)
        with patch("spinivo.pipeline.read", side_effect=[raw, calibrant] * 4):
            page, _ = self.assert_html_path_contract(path, token)
            printable = assessment_report(assess_record(record), printable=True)
        self.assertIn("Record run ID differs from the raw data source", page)
        self.assertIn("Source: actual.jdf. Run ID: batch/10.", page)
        self.assertNotIn(token, render_json(printable))
        self.assertEqual(printable["method_report"]["sample"]["run_id"], "actual.jdf")
        self.assertEqual(printable["method_report"]["pair"]["sample_run_id"], "batch/11")
        with patch("spinivo.pipeline.read", side_effect=[PermissionError(), calibrant]):
            printable = assessment_report(assess_record(record), printable=True)
        self.assertEqual(printable["method_report"]["sample"]["run_id"], "sample")
        self.assertNotIn(token, render_json(printable))

    def test_html_symlinked_record_folder(self):
        token = "zz_private_record_7f3"
        target = self.root / token
        alias = self.root / "record_alias"
        spectral = records.SpectralRecordTests
        spectral.setUpClass()
        write_synthetic_bruker(target, spectral.raws["internal.jdf"])
        alias.symlink_to(target, target_is_directory=True)
        data = deepcopy(spectral.internal)
        data["run"]["file"] = "."
        path = alias / "record.json"
        path.write_text(json.dumps(data), encoding="utf-8")
        page, report = self.assert_html_path_contract(path, token)
        self.assertEqual(report["runs"]["run"]["source"], str(target.resolve()))
        self.assertIn("Source: run.", page)
        self.assertNotIn(alias.name, page)

    def test_html_and_json_keep_distinct_path_contracts(self):
        token = "zz_private_contract_7f3"
        folder = self.root / token
        folder.mkdir()
        file = folder / JEOL.name
        file.symlink_to(JEOL)
        data = records.record_data(records.JEOL, ("run", "file"), str(file))
        data["run"]["run_id"] = "batch/10"
        data["quantities"]["M_a"]["source"] = f"Analyst citation for {folder}"
        path = self.write_record(data)
        page, report = self.assert_html_path_contract(path, token)
        self.assertEqual(self.invoke("assess", path, "--format", "html"), (0, page, ""))
        self.assertEqual(report["runs"]["run"]["source"], str(file))
        self.assertIn(f"Source: {file.name}. Run ID: batch/10.", page)
        self.assertIn("Analyst citation for .", page)
        self.assertIn("g/mol", page)

    def test_html_hides_record_relative_run_citation_as_entered(self):
        token = "zz_private_relative_citation_7f3"
        file = f"./{token}/run.jdf"
        (self.root / file).parent.mkdir()
        (self.root / file).symlink_to(JEOL)
        data = records.record_data(records.JEOL, ("run", "file"), file)
        data["quantities"]["M_a"]["source"] = f"See {file} or .//{token}///run.jdf in ./{token}"
        path = self.write_record(data)
        page, _ = self.assert_html_path_contract(path, token)
        self.assertIn("See . or . in .", page)
        self.assertEqual(self.invoke("assess", path, "--format", "html"), (0, page, ""))

    def test_html_preserves_units_when_they_match_a_run_folder(self):
        token = "zz_private_unit_collision_7f3"
        file = f"g/mol/analyst-unit/{token}/run.jdf"
        (self.root / file).parent.mkdir(parents=True)
        (self.root / file).symlink_to(JEOL)
        data = records.record_data(records.JEOL, ("run", "file"), file)
        data["quantities"]["M_a"]["source"] = f"Molar mass in g/mol from {file}"
        data["quantities"]["M_s"]["unit"] = "g/mol/analyst-unit"
        page, _ = self.assert_html_path_contract(self.write_record(data), token)
        self.assertIn("<td>g/mol</td><td>Molar mass in g/mol from .</td>", page)
        self.assertIn("<td>g/mol/analyst-unit</td>", page)

    def test_assessments_with_missing_evidence(self):
        for name in (records.JEOL, records.EXTERNAL, records.ENTERED):
            with self.subTest(record=name):
                data = records.record_data(name, ("N_a",), None)
                for role in ("run", "sample", "calibrant"):
                    run = data.get(role, {})
                    if "file" in run:
                        run["file"] = str(records.RECORDS / run["file"])
                if "pair" in data:
                    data["pair"]["source"] = str(records.RECORDS / data["pair"]["source"])
                self.assert_assessment(self.write_record(data), "cannot be assessed")

    def test_assess_unsupported_spectrum_exits_one(self):
        with self.assertRaises(UnsupportedInput) as caught:
            read(JEOL_ARRAY)
        error = caught.exception
        for name, role in ((records.JEOL, "run"), (records.EXTERNAL, "sample"), (records.EXTERNAL, "calibrant")):
            with self.subTest(role=role):
                data = records.record_data(name)
                for run in ("run", "sample", "calibrant"):
                    if run in data:
                        data[run]["file"] = str(JEOL_ARRAY if run == role else records.RECORDS / data[run]["file"])
                self.assertEqual(self.invoke("assess", self.write_record(data)),
                                 (1, "", f"spinivo: {error.reason}: {error}\n"))

    def test_assess_reader_error_still_renders_withheld_report(self):
        path = records.RECORDS / f"{records.JEOL}.json"
        stdout, stderr = StringIO(), StringIO()
        with (patch("spinivo.pipeline.read", side_effect=OSError("corrupt data")),
              redirect_stdout(stdout), redirect_stderr(stderr)):
            code = main(["assess", str(path), "--format=json"])
        self.assertEqual((code, stderr.getvalue()), (0, ""))
        report = json.loads(stdout.getvalue())
        self.assertEqual(report["status"], "cannot be assessed")
        self.assertIn("reader: corrupt data", report["reasons"])

    def test_malformed_assay_records(self):
        for name in (records.JEOL, records.EXTERNAL, records.ENTERED):
            with self.subTest(record=name):
                path = self.write_record(records.record_data(name, ("N_a",), "two"))
                with self.assertRaises(RecordError) as caught:
                    load_record(path)
                self.assertEqual(self.invoke("assess", path, "--format=json"),
                                 (3, "", f"spinivo: cannot load record: {caught.exception}\n"))

    def test_missing_run_objects_are_malformed(self):
        for name, role in ((records.JEOL, "run"), (records.EXTERNAL, "sample"), (records.EXTERNAL, "calibrant")):
            with self.subTest(role=role):
                data = records.record_data(name)
                del data[role]
                path = self.write_record(data)
                self.assertEqual(self.invoke("assess", path, "--format=json"),
                                 (3, "", f"spinivo: cannot load record: {role}.file: must name the data file\n"))

    def test_stdout_escapes_unencodable_characters(self):
        record = self.write_record(records.record_data(records.ENTERED, ("assay_id",), "\ud800"))
        fid = self.root / "café.jdf"
        fid.write_bytes(JEOL.read_bytes())
        for command, path, field, value, escaped in (
            ("assess", record, "assay_id", "\ud800", r"\ud800"),
            ("inspect", fid, "source", str(fid), r"caf\xe9.jdf"),
        ):
            for format_name in ("text", "json"):
                with self.subTest(command=command, format=format_name):
                    result = self.run_cli(command, path, "--format", format_name, capture_output=True,
                                          encoding="ascii", env={"PYTHONIOENCODING": "ascii:strict"})
                    self.assertEqual((result.returncode, result.stderr), (0, ""))
                    self.assertTrue(result.stdout.endswith("\n"))
                    if format_name == "json":
                        self.assertEqual(json.loads(result.stdout)[field], value)
                    else:
                        self.assertIn(escaped, result.stdout)

    def test_stderr_escapes_control_characters(self):
        key = "bad\nkey\r\x1b[31m\u0085\u202e"
        escaped = r"bad\nkey\r\x1b[31m\x85\u202e"
        path = self.write_record({**records.record_data(records.ENTERED), key: None})
        self.assertEqual(self.invoke("assess", path),
                         (3, "", f"spinivo: cannot load record: {escaped}: unknown field\n"))
        code, stdout, stderr = self.invoke("inspect", self.root / key, "--format=json")
        self.assertEqual(code, 1)
        self.assertEqual(json.loads(stdout)["source"], str(self.root / key))
        self.assertIn(escaped, stderr)
        self.assertEqual(len(stderr.splitlines()), 1)
        code, stdout, stderr = self.invoke("assess", path, "--" + key)
        self.assertEqual((code, stdout), (2, ""))
        self.assertTrue(stderr.endswith(f"error: unrecognized arguments: --{escaped}\n"))

    def test_closed_stdout_pipe(self):
        for buffered in (True, False):
            with self.subTest(buffered=buffered):
                read_fd, write_fd = os.pipe()
                os.close(read_fd)
                with os.fdopen(write_fd, "wb") as sink:
                    result = self.run_cli("inspect", BRUKER, "--format=json", stdout=sink, stderr=subprocess.PIPE,
                                          env={"PYTHONUNBUFFERED": "0" if buffered else "1"})
                self.assertEqual((result.returncode, result.stderr), (1, b""))

    def test_record_read_errors(self):
        invalid = self.root / "invalid.json"
        for content in (b"{", b"\xff", b"[" * 2000):
            invalid.write_bytes(content)
            with self.subTest(content=content[:8]):
                code, stdout, stderr = self.invoke("assess", invalid)
                self.assertEqual((code, stdout), (3, ""))
                self.assertTrue(stderr.startswith("spinivo: cannot load record: "))
                self.assertEqual(len(stderr.splitlines()), 1)
        for path in (self.root / "missing.json", self.root):
            with self.subTest(path=path):
                with self.assertRaises(OSError) as caught:
                    load_record(path)
                self.assertEqual(self.invoke("assess", path),
                                 (3, "", f"spinivo: cannot load record: {caught.exception}\n"))

    def test_inspect_committed_fids(self):
        for path in (JEOL, BRUKER):
            with self.subTest(path=path):
                raw = read(path)
                expected = {key: value for key, value in vars(raw).items()
                            if value is None or isinstance(value, (int, float, str))}
                expected.pop("digital_filter", None)
                expected["source"] = str(raw.source)
                sources = {key: value for key, value in raw.source_fields.items() if key in expected}
                code, stdout, stderr = self.invoke("inspect", path, "--format", "json")
                self.assertEqual((code, stderr), (0, ""))
                self.assertEqual(json.loads(stdout, parse_constant=self.fail),
                                 {"schema": "spinivo.inspect/1", **expected, "source_fields": sources,
                                  "missing": list(raw.missing)})
                code, stdout, stderr = self.invoke("inspect", path, "--format", "text")
                self.assertEqual((code, stderr), (0, ""))
                expected["missing"] = ", ".join(raw.missing) or "none"
                self.assertCountEqual(stdout.splitlines(), [
                    f"{key}: {'missing' if value is None else value}"
                    + (f" ({sources[key]})" if key in sources else "") for key, value in expected.items()
                ])

    def test_inspect_text_escapes_multiline_pulse_program(self):
        path = self.root / "bruker"
        path.mkdir()
        program = "zgig\nextra\x1b[31m"
        acqus = (BRUKER / "acqus").read_bytes()
        (path / "acqus").write_bytes(acqus.replace(b"##$PULPROG= <zgig>", f"##$PULPROG= <{program}>".encode()))
        (path / "fid").write_bytes((BRUKER / "fid").read_bytes())
        code, stdout, stderr = self.invoke("inspect", path, "--format", "json")
        self.assertEqual((code, stderr), (0, ""))
        self.assertEqual(json.loads(stdout)["pulse_program"], program)
        code, stdout, stderr = self.invoke("inspect", path)
        self.assertEqual((code, stderr), (0, ""))
        self.assertEqual([line for line in stdout.splitlines() if line.startswith(("pulse_program:", "extra"))],
                         [r"pulse_program: zgig\nextra\x1b[31m (PULPROG)"])
        self.assertNotIn("\x1b", stdout)

    def test_inspect_unsupported_inputs(self):
        truncated = self.root / "truncated.jdf"
        truncated.write_bytes(JEOL.read_bytes()[:128])
        missing_acqus = self.root / "missing acqus"
        missing_acqus.mkdir()
        (missing_acqus / "fid").touch()
        bad_header = self.root / "Bruker: incomplete"
        bad_header.mkdir()
        (bad_header / "fid").touch()
        (bad_header / "acqus").touch()
        for path, reason, source in ((truncated, "truncated", truncated), (JEOL_ARRAY, "arrayed_or_2d", JEOL_ARRAY),
                                     (missing_acqus, "missing_acqus", missing_acqus),
                                     (bad_header, "truncated", bad_header / "acqus")):
            with self.subTest(path=path):
                with self.assertRaises(UnsupportedInput) as caught:
                    read(path)
                self.assertEqual(caught.exception.reason, reason)
                message = str(caught.exception)
                self.assertTrue(message.startswith(f"{source}: "))
                detail = message.removeprefix(f"{source}: ")
                self.assertEqual((caught.exception.source, caught.exception.detail), (source, detail))
                stderr = f"spinivo: {reason}: {message}\n"
                code, stdout, actual_stderr = self.invoke("inspect", path, "--format", "json")
                self.assertEqual((code, actual_stderr), (1, stderr))
                self.assertEqual(json.loads(stdout, parse_constant=self.fail), {
                    "schema": "spinivo.inspect/1", "reason": reason, "detail": detail, "source": str(source),
                })
                self.assertEqual(self.invoke("inspect", path),
                                 (1, f"reason: {reason}\ndetail: {detail}\nsource: {source}\n", stderr))

    def test_usage_and_help(self):
        for args in ((), ("assess",), ("unknown",), ("inspect", JEOL, "--format", "xml")):
            with self.subTest(args=args):
                code, stdout, stderr = self.invoke(*args)
                self.assertEqual((code, stdout), (2, ""))
                self.assertIn("usage: spinivo", stderr)
                self.assertIn("error:", stderr)
        code, stdout, stderr = self.invoke("--help")
        self.assertEqual((code, stderr), (0, ""))
        self.assertIn("usage: spinivo", stdout)
