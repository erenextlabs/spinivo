import copy
import csv
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from tools.check_case_manifest import validate

PROJECT = Path(__file__).resolve().parents[1]
MANIFEST = PROJECT / "data/case_manifest.json"
INVENTORY = PROJECT / "data/manifest.csv"


class CheckCaseManifestTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.manifest = Path(temp.name) / "cases.json"
        self.inventory = Path(temp.name) / "inventory.csv"
        self.data = dict(runs=[], preparations=[], links=[], cases=[], exposures=[], pilot_pairs=[], cohorts={})
        self.processed = ["deposit", "archive", "processed"]
        with self.inventory.open("w", encoding="utf-8", newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(("deposit_id", "archive", "path", "sha256"))
            writer.writerow([*self.processed, "d" * 64])
            for name, deposit in (("a", "deposit"), ("b", "deposit"), ("c", "other")):
                raw = [deposit, "archive", name]
                digest = name * 64
                writer.writerow([*raw, digest])
                self.data["runs"].append(dict(id=name, raw_key=raw, sha256=digest, acquisition_id=None,
                                              alias_of=None, preparation_id=name, processed_key=None,
                                              fixture_aliases=[]))
                self.data["preparations"].append({"id": name})
                self.data["cases"].append(dict(id=name, kind="overlap", split="development", run_ids=[name]))
            writer.writerow(["deposit", "archive", "duplicate", "a" * 64])

    def check(self, data=None, inventory=None):
        self.manifest.write_text(json.dumps(self.data if data is None else data), encoding="utf-8")
        inventory = inventory or self.inventory
        return validate(self.manifest, inventory, reference_inventory=inventory)

    def reject(self, message, data=None, inventory=None):
        with self.assertRaisesRegex(ValueError, message):
            self.check(data, inventory)

    def test_committed_manifest_and_deterministic_components(self):
        components = validate(MANIFEST, INVENTORY)
        data = json.loads(MANIFEST.read_text(encoding="utf-8"))
        self.assertEqual(sum(map(len, components)), 1555 + 86 + 20)
        for section in ("runs", "cases", "preparations", "links"):
            data[section].reverse()
        self.assertEqual(self.check(data, INVENTORY), components)

    def test_each_edge_prevents_split(self):
        edges = {
            "case runs": lambda a, b, data: data["cases"][0]["run_ids"].append("b"),
            "raw sha256": lambda a, b, data: b.update(raw_key=["deposit", "archive", "duplicate"],
                                                       sha256=a["sha256"]),
            "processed to raw": lambda a, b, data: a.update(processed_key=b["raw_key"]),
            "shared processed": lambda a, b, data: (a.update(processed_key=self.processed),
                                                    b.update(processed_key=self.processed)),
            "acquisition": lambda a, b, data: (a.update(acquisition_id={"start": 1, "end": 2}),
                                               b.update(acquisition_id={"end": 2.0, "start": 1})),
            "alias": lambda a, b, data: b.update(alias_of="a"),
            "preparation": lambda a, b, data: b.update(preparation_id="a"),
            "possible link": lambda a, b, data: data["links"].append(
                dict(preparation_ids=["a", "b"], status="possible")),
            "confirmed link": lambda a, b, data: data["links"].append(
                dict(preparation_ids=["a", "b"], status="confirmed")),
            "fixture alias": lambda a, b, data: (a["fixture_aliases"].append("tests/fixtures/example"),
                                                 b["fixture_aliases"].append("tests/fixtures/example")),
        }
        for name, add_edge in edges.items():
            with self.subTest(edge=name):
                data = copy.deepcopy(self.data)
                add_edge(*data["runs"][:2], data)
                self.check(data)
                data["cases"][1]["split"] = "final_holdout"
                self.reject("Split conflict", data)

    def test_excluded_case_keeps_transitive_edges(self):
        self.data["cases"].append(dict(id="bridge", kind="overlap", split="excluded", run_ids=["a", "c"]))
        self.data["runs"][2]["alias_of"] = "b"
        self.data["cases"][1]["split"] = "final_holdout"
        self.reject("Split conflict")

    def test_acquisition_is_scoped_to_deposit(self):
        self.data["runs"][0]["acquisition_id"] = self.data["runs"][2]["acquisition_id"] = {"date": 1}
        self.data["cases"][2]["split"] = "final_holdout"
        self.assertIn((("case", "c"), ("preparation", "c"), ("run", "c")), self.check())

    def test_invalid_file_keys_and_references(self):
        for field, value, message in (
            ("raw_key", ["deposit", "archive", "missing"], "raw_key missing"),
            ("sha256", "e" * 64, "raw_key sha256 mismatch"),
            ("processed_key", ["deposit", "archive", "missing"], "processed_key missing"),
            ("processed_sha256", "e" * 64, "processed_key sha256 mismatch"),
            ("alias_of", "missing", "Dangling run reference"),
            ("preparation_id", "missing", "Dangling preparation reference"),
        ):
            with self.subTest(field=field):
                data = copy.deepcopy(self.data)
                data["runs"][0]["processed_key"] = self.processed
                data["runs"][0][field] = value
                self.reject(message, data)
        self.data["links"] = [{"preparation_ids": ["a", "missing"]}]
        self.reject("Dangling preparation reference")
        self.data["links"].clear()
        self.data["cases"][0]["run_ids"] = ["missing"]
        self.reject("Dangling run reference")

    def test_duplicate_ids(self):
        for section in ("runs", "cases", "preparations"):
            with self.subTest(section=section):
                data = copy.deepcopy(self.data)
                data[section].append(data[section][0])
                self.reject("Duplicate .* id", data)

    def test_changed_processed_inventory_digest(self):
        data = json.loads(MANIFEST.read_text(encoding="utf-8"))
        key = next(run["processed_key"] for run in data["runs"] if run["processed_key"] is not None)
        with INVENTORY.open(encoding="utf-8", newline="") as stream:
            reader = csv.DictReader(stream)
            fields, rows = reader.fieldnames, list(reader)
        row = next(row for row in rows if [row["deposit_id"], row["archive"], row["path"]] == key)
        row["sha256"] = "0" * 64
        with self.inventory.open("w", encoding="utf-8", newline="") as stream:
            writer = csv.DictWriter(stream, fields)
            writer.writeheader()
            writer.writerows(rows)
        with self.assertRaisesRegex(ValueError, "processed_key sha256 mismatch"):
            validate(MANIFEST, self.inventory)

    def test_processed_key_must_be_its_raw_runs_sibling(self):
        pairs = (("Run-1-1.JdF", "Run-1-2.jDF"), ("Bruker/10/fid", "Bruker/10/pdata/1/1r"),
                 ("run-1-2.jDF", None))
        with self.inventory.open("a", encoding="utf-8", newline="") as stream:
            writer = csv.writer(stream)
            for run, (raw, processed) in zip(self.data["runs"], pairs):
                run["raw_key"] = ["deposit", "archive", raw]
                writer.writerow([*run["raw_key"], run["sha256"]])
                if processed is not None:
                    run["processed_key"] = ["deposit", "archive", processed]
                    writer.writerow([*run["processed_key"], "d" * 64])
        self.check()
        first, second, orphan = self.data["runs"]
        for run, wrong in ((first, second["processed_key"]), (second, first["processed_key"]),
                           (first, None), (second, None), (first, orphan["raw_key"])):
            with self.subTest(raw=run["raw_key"], processed=wrong):
                correct, run["processed_key"] = run["processed_key"], wrong
                self.reject("processed_key must match the expected sibling")
                run["processed_key"] = correct
        first.update(raw_key=first["processed_key"], sha256="d" * 64, processed_key=None)
        self.reject("raw_key is not eligible")

    def test_fixture_windows_reject_forged_owners_and_digests(self):
        snapshot = json.loads(MANIFEST.read_text(encoding="utf-8"))
        windows = {row["path"]: row for row in snapshot["cases"] if row.get("path", "").startswith("tests/fixtures/")}
        for path, window in windows.items():
            with self.subTest(path=path):
                data = dict(copy.deepcopy(snapshot), cases=[window], pilot_pairs=[])
                owner, = window["run_ids"]
                run = next(run for run in data["runs"] if run["id"] == owner)
                unrelated = next(other for other in data["runs"] if other["deposit"] == run["deposit"]
                                 and other["sha256"] != run["sha256"]
                                 and (path.endswith(".jdf") or other["raw_key"][2].endswith("/fid")))
                unrelated["fixture_aliases"].append(path)
                for run_ids in ([owner], [unrelated["id"]]):
                    window["run_ids"] = run_ids
                    self.reject("Fixture alias .* must match its claimant", data, INVENTORY)
                unrelated["fixture_aliases"].remove(path)
                window["run_ids"] = [owner, unrelated["id"]]
                self.reject("Fixture window .* must reference its owner", data, INVENTORY)
                window["run_ids"] = [owner]
                digests = window["digests"]
                for bad in ({}, *({**digests, name: "0" * 64} for name in digests)):
                    window["digests"] = bad
                    self.reject("Fixture window .* sha256 mismatch", data, INVENTORY)
                window["digests"] = digests
                if "acqus" in digests:
                    contents = INVENTORY.read_text(encoding="utf-8").replace(digests["acqus"], "0" * 64)
                    self.inventory.write_text(contents, encoding="utf-8")
                    self.reject("Fixture alias .* must match its claimant", data)
                for component in ("absent-folder/..", "."):
                    spoofed = path.replace("tests/fixtures/", f"tests/fixtures/{component}/", 1)
                    window["path"], run["fixture_aliases"] = spoofed, [spoofed]
                    self.reject("Invalid fixture alias path", data, INVENTORY)
                window["path"], run["fixture_aliases"] = path, [path]
                for field in ("raw_key", "sha256", "processed_key", "fixture_aliases"):
                    run[field], unrelated[field] = unrelated[field], run[field]
                window["run_ids"] = [unrelated["id"]]
                self.reject("Fixture claimant run ID must match its raw_key", data, INVENTORY)

    def test_fixture_claim_requires_reference_inventory_key(self):
        data = json.loads(MANIFEST.read_text(encoding="utf-8"))
        window = next(case for case in data["cases"] if case.get("path", "").startswith("tests/fixtures/jeol/"))
        raw = ["deposit", "archive", "fabricated.jdf"]
        self.data["runs"][0].update(raw_key=raw, sha256=next(iter(window["digests"].values())),
                                    fixture_aliases=[window["path"]])
        with self.inventory.open("a", encoding="utf-8", newline="") as stream:
            csv.writer(stream).writerow([*raw, self.data["runs"][0]["sha256"]])
        self.data["cases"][0].update(window, run_ids=["a"])
        self.check()
        with self.assertRaisesRegex(ValueError, "Fixture alias .* must match its claimant"):
            validate(self.manifest, self.inventory)

    def test_versioned_manifest_rejects_graph_only_fixture(self):
        self.data["cases"][0].update(kind="window", path="tests/fixtures/example", run_ids=["a", "b"])
        self.data["runs"][0]["fixture_aliases"].append(self.data["cases"][0]["path"])
        self.check()
        self.data["schema_version"] = 1
        self.reject("Fixture alias .* must match its claimant")

    def test_unknown_schema_version_rejected(self):
        data = json.loads(MANIFEST.read_text(encoding="utf-8"))
        self.assertEqual(data["schema_version"], 1)
        validate(MANIFEST, INVENTORY)  # control: the version the builder emits is accepted
        data["schema_version"] = 99
        self.manifest.write_text(json.dumps(data), encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "Unknown schema_version"):
            validate(self.manifest, INVENTORY)

    def test_fixture_window_requires_owner(self):
        path = "tests/fixtures/example"
        window = self.data["cases"][0]
        window.update(kind="window", path=path)
        self.reject("Fixture window .* has no owner")
        self.data["runs"][1]["fixture_aliases"].append(path)
        self.reject("Fixture window .* has no owner")
        window["run_ids"].append("b")
        self.check()

    def test_window_cannot_bypass_ownership_by_omitting_kind(self):
        window = self.data["cases"][0]
        window.update(kind="window", path="tests/fixtures/example")
        self.reject("Fixture window a has no owner")
        del window["kind"]
        self.reject("Missing or invalid kind for case a")
        for invalid in (None, "", "unknown"):
            with self.subTest(kind=invalid):
                window["kind"] = invalid
                self.reject("Missing or invalid kind for case a")

    def test_case_with_window_path_requires_window_kind(self):
        path = "tests/fixtures/example"
        window = self.data["cases"][0]
        window.update(kind="window", path=path)
        self.data["runs"][0]["fixture_aliases"].append(path)
        self.check()
        window["run_ids"] = ["b"]
        self.reject("Fixture window a has no owner")
        window["kind"] = "overlap"
        self.reject("Case a with a path must declare kind 'window'")
        del window["kind"]
        self.reject("Missing or invalid kind for case a")

    def test_stored_window_requires_its_owner(self):
        data = json.loads(MANIFEST.read_text(encoding="utf-8"))
        window = next(case for case in data["cases"] if case.get("path", "").startswith(".cache/veri/"))
        owner, = window["run_ids"]
        unrelated = next(run["id"] for run in data["runs"] if run["id"].startswith("zenodo_"))
        path = Path(window["path"])
        other_path = (path.parent / "other" / path.name).as_posix()
        for changes in ({"run_ids": [unrelated]}, {"run_ids": [owner, unrelated]},
                        {"path": other_path},
                        {"digests": dict.fromkeys(window["digests"], "0" * 64)}):
            with self.subTest(changes=changes):
                modified = copy.deepcopy(data)
                next(case for case in modified["cases"] if case["id"] == window["id"]).update(changes)
                with self.assertRaisesRegex(ValueError, "Stored window .* must reference its owner run"):
                    self.check(modified, INVENTORY)

    def test_stored_window_rejects_extra_digest_key(self):
        data = json.loads(MANIFEST.read_text(encoding="utf-8"))
        window = next(case for case in data["cases"] if case.get("path", "").startswith(".cache/veri/"))
        window["digests"]["unverified.bin"] = "0" * 64
        self.reject(f"Stored window {window['id']} digest keys must match", data, INVENTORY)

    def test_pilot_case_requires_ordered_sample_and_ec(self):
        sample, ec = self.data["runs"][:2]
        pair = dict(id="pilot", sample=dict(run_id="a", raw_key=sample["raw_key"]),
                    ec=dict(run_id="b", raw_key=ec["raw_key"]))
        self.data["pilot_pairs"].append(pair)
        case = dict(id="pilot", kind="pilot_pair", split="development", run_ids=["a", "b"])
        self.data["cases"].append(case)
        self.check()
        for run_ids in (["a"], ["b", "a"]):
            with self.subTest(run_ids=run_ids):
                case["run_ids"] = run_ids
                self.reject("must match its case's ordered run_ids")
        case["run_ids"] = ["a", "b"]
        del pair["ec"]
        self.reject("Invalid ec run reference")

    def test_pilot_pair_requires_matching_case_kind_and_id(self):
        sample, ec = self.data["runs"][:2]
        self.data["pilot_pairs"].append(dict(id="pilot", sample=dict(run_id="a", raw_key=sample["raw_key"]),
                                            ec=dict(run_id="b", raw_key=ec["raw_key"])))
        case = dict(id="pilot", kind="pilot_pair", split="development", run_ids=["a", "b"])
        self.data["cases"].append(case)
        self.check()
        for kind in ("window", "overlap"):
            with self.subTest(kind=kind):
                case["kind"] = kind
                self.reject("Case pilot for a pilot pair must declare kind 'pilot_pair'")
        self.data["cases"].pop()
        self.reject("Pilot pair pilot has no matching case")

    def test_orphan_pilot_case_is_named_with_pinned_pairs_intact(self):
        data = json.loads(MANIFEST.read_text(encoding="utf-8"))
        case = next(case for case in data["cases"] if case["kind"] == "pilot_pair")
        data["cases"].append(dict(case, id="orphan-pilot"))
        self.reject("Pilot case orphan-pilot has no matching pilot pair", data, INVENTORY)

    def test_unknown_split(self):
        self.data["cases"][0]["split"] = "holdout"
        self.reject("Unknown split")

    def test_holdout_rejects_null_preparation_through_alias(self):
        self.data["cases"][1]["split"] = "excluded"
        self.data["cases"][0]["split"] = "final_holdout"
        self.data["runs"][1].update(alias_of="a", preparation_id=None)
        self.reject("null preparation_id")

    def test_exposure_requires_resolution_and_stays_out_of_holdout(self):
        self.data["cases"][0]["split"] = "final_holdout"
        exposure = {"source": "test", "scope": "worksheet"}
        self.data["exposures"].append(exposure)
        self.reject("unresolved exposure")
        for references, message in (([], "unresolved exposure"), (["missing"], "Dangling exposure"),
                                    (["a"], "exposed run")):
            with self.subTest(references=references):
                exposure["run_ids"] = references
                self.reject(message)
        exposure["run_ids"] = ["b"]
        self.check()

    def test_cli(self):
        command = [sys.executable, str(PROJECT / "tools/check_case_manifest.py")]
        passed = subprocess.run(command, check=True, capture_output=True, text=True)
        self.assertEqual(len(passed.stdout.splitlines()), 1)
        self.assertIn("case manifest: OK", passed.stdout)
        self.manifest.write_text("{", encoding="utf-8")
        failed = subprocess.run([*command, "--manifest", str(self.manifest)], capture_output=True, text=True)
        self.assertNotEqual(failed.returncode, 0)
        self.assertEqual(len(failed.stderr.splitlines()), 1)
        self.assertIn("case manifest: INVALID", failed.stderr)

    def test_non_object_exposure_cli(self):
        self.data["exposures"] = [None]
        self.manifest.write_text(json.dumps(self.data), encoding="utf-8")
        command = [sys.executable, str(PROJECT / "tools/check_case_manifest.py"),
                   "--manifest", str(self.manifest), "--inventory", str(self.inventory)]
        failed = subprocess.run(command, capture_output=True, text=True)
        self.assertEqual(failed.returncode, 1)
        self.assertEqual(failed.stderr.splitlines(), ["case manifest: INVALID (Exposure must be an object)"])
