import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from contextlib import redirect_stderr
from io import StringIO
from pathlib import Path
from unittest.mock import patch

PROJECT = Path(__file__).resolve().parents[1]
if __name__ == "__main__":
    sys.path.insert(0, str(PROJECT))

from tools.export_check import load_allowlist, main

FIXTURES = PROJECT / "tests" / "fixtures"
ALLOWLIST = PROJECT / "data" / "redistribution.json"
TOOL = PROJECT / "tools" / "export_check.py"
BRUKER = "tests/fixtures/bruker/zenodo17083860_833-1/10"
CREDITS = ["README.md", "tests/fixtures/README.md"]


def repository_files():
    """Allowlisted root and data paths plus the source folders, without caches or untracked root files."""
    rules = json.loads(ALLOWLIST.read_text(encoding="utf-8"))["rules"]
    names = {rule["path"] for rule in rules if "path" in rule and (PROJECT / rule["path"]).is_file()}
    for folder in ("src", "tests", "tools", "docs"):
        names.update(path.relative_to(PROJECT).as_posix() for path in (PROJECT / folder).rglob("*")
                     if path.is_file() and "__pycache__" not in path.parts)
    return sorted(names)


class ExportCheckTests(unittest.TestCase):
    def setUp(self):
        self.root = Path(self.enterContext(tempfile.TemporaryDirectory()))

    def run_check(self, names, root=PROJECT, null=True, allowlist=ALLOWLIST):
        separator = "\0" if null else "\n"
        return subprocess.run(
            [sys.executable, TOOL, "--root", root, "--allowlist", allowlist, "-z" if null else "--stdin"],
            input=separator.join(names).encode(), capture_output=True, check=False)

    def rows(self, result):
        lines = result.stdout.decode().splitlines()
        return {fields[3]: fields for fields in (line.split("\t") for line in lines) if len(fields) == 5}

    def copy(self, names, root=None):
        root = root or self.root
        for name in names:
            (root / name).parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(PROJECT / name, root / name)
        return list(names)

    def test_fixtures_listed_with_hashes(self):
        rules = {rule["path"]: rule for rule in json.loads(ALLOWLIST.read_text(encoding="utf-8"))["rules"]
                 if "path" in rule}
        fixtures = [path for path in FIXTURES.rglob("*") if path.is_file()]
        self.assertGreaterEqual(len(fixtures), 13)
        for path in fixtures:
            name = path.relative_to(PROJECT).as_posix()
            with self.subTest(path=name):
                self.assertIn(name, rules)
                self.assertEqual(rules[name]["sha256"], hashlib.sha256(path.read_bytes()).hexdigest())

    def test_repository_dry_run(self):
        result = self.run_check(repository_files())
        self.assertEqual(result.returncode, 0, result.stdout.decode() + result.stderr.decode())
        rows = self.rows(result)
        self.assertNotIn("unknown", {row[0] for row in rows.values()})
        for name in ("acqu", "pulseprogram"):
            if (PROJECT / BRUKER / name).exists():
                self.assertEqual(rows[f"{BRUKER}/{name}"][:2], ["excluded", "CC-BY-4.0"])
        self.assertEqual(rows[f"{BRUKER}/fid"][:2], ["cleared", "CC-BY-4.0"])
        self.assertEqual(rows["src/spinivo/cli.py"][:2], ["cleared", "GPL-3.0-or-later"])
        self.assertEqual(rows["LICENSE"][:2], ["cleared", "LicenseRef-FSF-GPL-3.0-text (verbatim copying only)"])
        self.assertIn("CC-BY-4.0", rows["tests/fixtures/processing_references.json"][1])

    def test_bare_dry_run_checks_files_in_a_new_top_level_directory(self):
        self.copy(["README.md"])
        extra = "new_area/build/unlisted.txt"
        (self.root / extra).parent.mkdir(parents=True)
        (self.root / extra).write_text("unlisted", encoding="utf-8")
        (self.root / ".cache").mkdir()
        (self.root / ".cache/local.txt").write_text("local cache", encoding="utf-8")
        result = subprocess.run([sys.executable, TOOL, "--root", self.root, "--allowlist", ALLOWLIST],
                                capture_output=True, check=False)
        self.assertEqual(result.returncode, 1)
        rows = self.rows(result)
        self.assertEqual(rows[extra][0], "unknown")
        self.assertEqual(rows["README.md"][0], "cleared")
        self.assertNotIn(".cache/local.txt", rows)

    def test_bare_dry_run_reports_symlinks_with_ignored_directory_names(self):
        self.copy(["README.md"])
        (self.root / "target").mkdir()
        names = ["build", "package.egg-info", "__pycache__"]
        for name in names:
            (self.root / name).symlink_to(self.root / "target", target_is_directory=True)
        result = subprocess.run([sys.executable, TOOL, "--root", self.root, "--allowlist", ALLOWLIST],
                                capture_output=True, check=False)
        self.assertEqual(result.returncode, 1)
        rows = self.rows(result)
        for name in names:
            self.assertEqual(rows[name][0::4], ["unknown", "symlink"])

    def test_bare_dry_run_reports_git_symlinks_and_skips_git_metadata(self):
        self.copy(["README.md"])
        (self.root / ".git").write_text("gitdir: elsewhere\n", encoding="utf-8")
        (self.root / "repo/.git").mkdir(parents=True)
        (self.root / "repo/.git/config").write_text("git metadata", encoding="utf-8")
        for folder, target in (("dangling", "missing"), ("file_link", "README.md")):
            (self.root / folder).mkdir()
            (self.root / folder / ".git").symlink_to(self.root / target)
        result = subprocess.run([sys.executable, TOOL, "--root", self.root, "--allowlist", ALLOWLIST],
                                capture_output=True, check=False)
        self.assertEqual(result.returncode, 1)
        rows = self.rows(result)
        self.assertEqual(set(rows), {"README.md", "dangling/.git", "file_link/.git"})
        for name in ("dangling/.git", "file_link/.git"):
            self.assertEqual(rows[name][0::4], ["unknown", "symlink"])

    def test_bare_dry_run_reports_nested_stray_bytecode(self):
        names = ["stray.pyc", "tools/stray.pyc", "tools/__pycache__/cached.pyc"]
        for name in names:
            path = self.root / name
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(b"bytecode")
        result = subprocess.run([sys.executable, TOOL, "--root", self.root, "--allowlist", ALLOWLIST],
                                capture_output=True, check=False)
        self.assertEqual(result.returncode, 1)
        rows = self.rows(result)
        self.assertEqual({name: row[0] for name, row in rows.items()},
                         {name: "unknown" for name in names[:2]})

    def test_unscannable_directory_and_missing_root_fail(self):
        blocked = self.root / "blocked"
        blocked.mkdir()
        real_scandir = os.scandir

        def scandir(path):
            if Path(path) == blocked:
                raise PermissionError("unreadable directory")
            return real_scandir(path)

        with patch("tools.export_check.os.scandir", side_effect=scandir), redirect_stderr(StringIO()) as stderr:
            result = main(["--root", str(self.root), "--allowlist", str(ALLOWLIST)])
        self.assertEqual(result, 1)
        self.assertIn("unreadable directory", stderr.getvalue())

        missing = self.root / "absent"
        cmd = [sys.executable, TOOL, "--root", missing, "--allowlist", ALLOWLIST]
        for options in ([], ["-z"]):
            with self.subTest(options=options):
                result = subprocess.run([*cmd, *options], input=b"", capture_output=True, check=False)
                self.assertEqual(result.returncode, 1)
                self.assertIn(b"absent", result.stderr)
                self.assertEqual(result.stdout, b"")

    def test_file_root_fails_with_empty_input(self):
        cmd = [sys.executable, TOOL, "--root", PROJECT / "README.md", "--allowlist", ALLOWLIST]
        for options in ([], ["-z"], ["--stdin"]):
            with self.subTest(options=options):
                result = subprocess.run([*cmd, *options], input=b"", capture_output=True, check=False)
                self.assertEqual(result.returncode, 1)
                self.assertIn(b"README.md", result.stderr)
                self.assertIn(b"directory", result.stderr)
                self.assertEqual(result.stdout, b"")

    def test_changed_byte_and_unlisted_file(self):
        names = self.copy([path.relative_to(PROJECT).as_posix() for path in FIXTURES.rglob("*")
                           if path.is_file()] + ["README.md"])
        self.assertEqual(self.run_check(names, root=self.root).returncode, 0)

        fid = self.root / BRUKER / "fid"
        data = bytearray(fid.read_bytes())
        data[100] ^= 1
        fid.write_bytes(data)
        result = self.run_check(names, root=self.root)
        self.assertEqual(result.returncode, 1)
        self.assertEqual(self.rows(result)[f"{BRUKER}/fid"][0], "mismatch")
        shutil.copyfile(PROJECT / BRUKER / "fid", fid)

        for extra in ("tests/fixtures/extra.bin", "tests/fixtures/extra.py"):
            with self.subTest(extra=extra):
                (self.root / extra).write_bytes(b"extra")
                result = self.run_check([*names, extra], root=self.root)
                self.assertEqual(result.returncode, 1)
                self.assertEqual(self.rows(result)[extra][:2], ["unknown", "-"])

        result = self.run_check(["tests/fixtures/absent.json", "../outside"], root=self.root)
        self.assertEqual(result.returncode, 1)
        self.assertEqual({row[0] for row in self.rows(result).values()}, {"missing"})

    def test_symlinks_are_unknown(self):
        names = self.copy(["README.md", "src/spinivo/cli.py"])
        os.symlink(self.root / "README.md", self.root / "docs.md")
        (self.root / "docs").symlink_to(self.root / "src", target_is_directory=True)
        result = self.run_check([*names, "docs.md", "docs/spinivo/cli.py"], root=self.root)
        self.assertEqual(result.returncode, 1)
        rows = self.rows(result)
        self.assertEqual(rows["src/spinivo/cli.py"][0], "cleared")
        for name in ("docs.md", "docs/spinivo/cli.py"):
            self.assertEqual(rows[name][0::4], ["unknown", "symlink"])

    def test_equivalent_path_spellings_use_exact_fixture_rules(self):
        extra = "tests/fixtures/unreviewed.py"
        (self.root / extra).parent.mkdir(parents=True)
        (self.root / extra).write_bytes(b"extra")
        for name in (extra, "./" + extra, "tests//fixtures/./unreviewed.py"):
            with self.subTest(name=name):
                result = self.run_check([name], root=self.root)
                self.assertEqual(result.returncode, 1)
                self.assertEqual(self.rows(result)[extra][0::4], ["unknown", "no allowlist rule"])

    def test_noncanonical_exact_path_rejected_on_load(self):
        allowlist = self.root / "redistribution.json"
        rule = dict(path="fixture", licence="CC0-1.0", source="synthetic",
                    modifications="none", reason="test fixture", distributable=False)
        allowlist.write_text(json.dumps({"rules": [rule]}), encoding="utf-8")
        self.assertEqual(load_allowlist(allowlist)[0], [rule])
        for bad_path in ("./fixture", "fixture/", "a//b", "../fixture", "/fixture"):
            with self.subTest(path=bad_path):
                allowlist.write_text(json.dumps({"rules": [dict(rule, path=bad_path)]}), encoding="utf-8")
                with self.assertRaisesRegex(ValueError, "canonical relative path"):
                    load_allowlist(allowlist)

    def test_deny_pattern_wins_over_earlier_allow_pattern(self):
        allowlist = self.root / "redistribution.json"
        rules = [dict(pattern="secret/*.py", licence="CC0-1.0", source="synthetic", modifications="none",
                      reason="allow", distributable=True),
                 dict(pattern="secret/private.py", licence="CC0-1.0", source="synthetic", modifications="none",
                      reason="deny", distributable=False)]
        allowlist.write_text(json.dumps({"rules": rules}), encoding="utf-8")
        (self.root / "secret").mkdir()
        (self.root / "secret/private.py").write_bytes(b"secret")
        (self.root / "secret/other.py").write_bytes(b"other")
        result = self.run_check(["secret/private.py", "secret/other.py"], root=self.root, allowlist=allowlist)
        self.assertEqual(result.returncode, 0)
        rows = self.rows(result)
        self.assertEqual(rows["secret/private.py"][0::4], ["excluded", "deny"])
        self.assertEqual(rows["secret/other.py"][0::4], ["cleared", "allow"])

    def test_cc_attribution_normalizes_dashes_and_recognizes_title(self):
        allowlist = self.root / "redistribution.json"
        rule = dict(path="fixture", source="synthetic", modifications="none",
                    reason="test fixture", distributable=True)
        for licence in ("CC\u2011BY\u20114.0", "Attribution 4.0 International"):
            with self.subTest(licence=licence):
                allowlist.write_text(json.dumps({"rules": [dict(rule, licence=licence)]}), encoding="utf-8")
                with self.assertRaisesRegex(ValueError, "needs credit_files"):
                    load_allowlist(allowlist)
        credited = dict(rule, licence="CC-BY-4.0", credit_files=["CREDIT"])
        allowlist.write_text(json.dumps({"rules": [credited]}), encoding="utf-8")
        self.assertEqual(load_allowlist(allowlist)[0], [credited])

    def test_path_list_input(self):
        self.copy(["tools/export_check.py"])
        (self.root / "src").mkdir()
        (self.root / "src/cli.py ").write_bytes(b"spaced")
        for null, names in ((False, ["src/cli.py ", "tools/export_check.py\r", ""]),
                            (True, ["src/cli.py ", "tools/export_check.py", " tools/export_check.py"])):
            with self.subTest(null=null):
                rows = self.rows(self.run_check(names, root=self.root, null=null))
                self.assertEqual(rows["src/cli.py "][2], hashlib.sha256(b"spaced").hexdigest())
                self.assertEqual(rows["tools/export_check.py"][0], "cleared")
                self.assertEqual(len(rows), 3 if null else 2)
        self.assertEqual(rows[" tools/export_check.py"][0], "missing")

    def test_empty_explicit_path_list_fails(self):
        self.copy(["README.md"])
        for mode, data in (("-z", b""), ("-z", b"\0\0"), ("--stdin", b""), ("--stdin", b"\r\n\n")):
            with self.subTest(mode=mode, data=data):
                result = subprocess.run([sys.executable, TOOL, "--root", self.root, "--allowlist", ALLOWLIST, mode],
                                        input=data, capture_output=True, check=False)
                self.assertEqual(result.returncode, 1)
                self.assertEqual(result.stdout, b"")
                self.assertIn(b"explicit export file list is empty", result.stderr)

    def test_attribution_files_required(self):
        names = self.copy([f"{BRUKER}/acqus", f"{BRUKER}/fid", *CREDITS])
        self.assertEqual(self.run_check(names, root=self.root).returncode, 0)
        result = self.run_check(names[:3], root=self.root)
        self.assertEqual(result.returncode, 1)
        row = self.rows(result)["tests/fixtures/README.md"]
        self.assertEqual(row[0], "attribution")
        self.assertIn(f"attribution missing for {BRUKER}/acqus", row[4])
        jeol = self.copy(["tests/fixtures/jeol/nishizaki_fid02_ma_dmso2_d20s_ns32.jdf"])
        self.assertEqual(self.run_check(jeol, root=self.root).returncode, 0)

    def test_changed_root_readme_fails_attribution(self):
        fixture = f"{BRUKER}/fid"
        names = self.copy([fixture, *CREDITS])
        (self.root / "README.md").write_text("# Spinivo\n", encoding="utf-8")

        result = self.run_check(names, root=self.root)
        self.assertEqual(result.returncode, 1)
        self.assertIn(b"\tREADME.md\tallowlist sha256 ", result.stdout)
        row = self.rows(result)["README.md"]
        self.assertEqual(row[0], "attribution")
        self.assertIn(f"attribution missing for {fixture}", row[4])

    def test_unpinned_credit_file_fails_attribution(self):
        names = self.copy([f"{BRUKER}/fid", *CREDITS])
        allowlist = self.root / "redistribution.json"
        policy = json.loads(ALLOWLIST.read_text(encoding="utf-8"))
        index = next(i for i, rule in enumerate(policy["rules"]) if rule.get("path") == "README.md")
        readme = policy["rules"][index]
        readme.pop("sha256")
        name = readme.pop("path")
        for selector in ("path", "pattern"):
            with self.subTest(selector=selector):
                policy["rules"][index] = {**readme, selector: name}
                allowlist.write_text(json.dumps(policy), encoding="utf-8")
                result = self.run_check(names, root=self.root, allowlist=allowlist)
                self.assertEqual(result.returncode, 1)
                self.assertEqual(result.stderr, b"")
                row = self.rows(result)["README.md"]
                self.assertEqual(row[0], "attribution")
                self.assertIn("exact path rule with sha256", row[4])

    def test_attribution_licences_require_credit_files(self):
        allowlist = self.root / "redistribution.json"
        rule = dict(path="fixture", source="synthetic", modifications="none",
                    reason="test fixture", distributable=True)
        for licence in ("CC-BY-4.0", "CC-BY-SA-3.0", "CC BY-NC 4.0", "CC-BY-ND-2.0",
                        "GPL-3.0-or-later AND CC-BY-NC-SA-4.0", "CC-BY-NC-ND-4.0"):
            with self.subTest(licence=licence):
                rule["licence"] = licence
                allowlist.write_text(json.dumps({"rules": [rule]}), encoding="utf-8")
                with self.assertRaisesRegex(ValueError, "needs credit_files"):
                    load_allowlist(allowlist)

    def test_attribution_licence_urls_require_credit_files(self):
        allowlist = self.root / "redistribution.json"
        rule = dict(path="fixture", source="synthetic", modifications="none",
                    reason="test fixture", distributable=True)
        for label in ("by", "by-sa", "by-nc", "by-nd", "by-nc-sa", "by-nc-nd"):
            with self.subTest(label=label):
                rule["licence"] = f"https://creativecommons.org/licenses/{label}/4.0/"
                allowlist.write_text(json.dumps({"rules": [rule]}), encoding="utf-8")
                with self.assertRaisesRegex(ValueError, "needs credit_files"):
                    load_allowlist(allowlist)

    def test_sampling_plus_licences_require_credit_files(self):
        allowlist = self.root / "redistribution.json"
        rule = dict(path="fixture", source="synthetic", modifications="none",
                    reason="test fixture", distributable=True)
        for licence in ("CC-Sampling+-1.0", "https://creativecommons.org/licenses/sampling+/1.0/",
                        "https://creativecommons.org/licenses/sampling%2B/1.0/"):
            with self.subTest(licence=licence):
                rule["licence"] = licence
                allowlist.write_text(json.dumps({"rules": [rule]}), encoding="utf-8")
                with self.assertRaisesRegex(ValueError, "needs credit_files"):
                    load_allowlist(allowlist)

        for licence in ("CC-Sampling-1.0", "https://creativecommons.org/licenses/sampling/1.0/"):
            with self.subTest(licence=licence):
                rule["licence"] = licence
                allowlist.write_text(json.dumps({"rules": [rule]}), encoding="utf-8")
                self.assertEqual(load_allowlist(allowlist)[0], [rule])

    def test_sampling_plus_spelling_variants_require_credit_files(self):
        allowlist = self.root / "redistribution.json"
        rule = dict(path="fixture", source="synthetic", modifications="none",
                    reason="test fixture", distributable=True)
        for licence in ("CC-NC-Sampling+-1.0", "https://creativecommons.org/licenses/nc-sampling+/1.0/",
                        "https://creativecommons.org/licenses/nc-sampling%2B/1.0/",
                        "Creative Commons NonCommercial Sampling Plus 1.0",
                        "Creative Commons Non-Commercial Sampling Plus 1.0",
                        "Creative Commons Sampling Plus 1.0"):
            with self.subTest(licence=licence):
                licensed = dict(rule, licence=licence)
                allowlist.write_text(json.dumps({"rules": [licensed]}), encoding="utf-8")
                with self.assertRaisesRegex(ValueError, "needs credit_files"):
                    load_allowlist(allowlist)
                licensed["credit_files"] = ["CREDIT"]
                allowlist.write_text(json.dumps({"rules": [licensed]}), encoding="utf-8")
                self.assertEqual(load_allowlist(allowlist)[0], [licensed])

    def test_null_sha256_rejected_on_load(self):
        allowlist = self.root / "redistribution.json"
        rule = dict(path="fixture", licence="CC0-1.0", source="synthetic",
                    modifications="none", reason="test fixture", distributable=True)
        allowlist.write_text(json.dumps({"rules": [rule]}), encoding="utf-8")
        self.assertEqual(load_allowlist(allowlist)[0], [rule])
        rule["sha256"] = None
        allowlist.write_text(json.dumps({"rules": [rule]}), encoding="utf-8")
        with self.assertRaisesRegex(ValueError, r"rule 1 sha256 must be 64 lowercase hex digits"):
            load_allowlist(allowlist)

    def test_malformed_allowlist_reports_clear_error(self):
        allowlist = self.root / "redistribution.json"
        for policy, message in (({}, b"allowlist must be an object with a rules list"),
                                ([], b"allowlist must be an object with a rules list"),
                                ({"rules": {}}, b"allowlist must be an object with a rules list"),
                                ({"rules": [1]}, b"rule 1 must be an object"),
                                ({"rules": [], "exact_only": [1]},
                                 b"allowlist exact_only must be a list of path prefixes")):
            with self.subTest(policy=policy):
                allowlist.write_text(json.dumps(policy), encoding="utf-8")
                result = subprocess.run([sys.executable, TOOL, "--root", self.root, "--allowlist", allowlist],
                                        capture_output=True, check=False)
                self.assertEqual(result.returncode, 1)
                self.assertEqual(result.stdout, b"")
                self.assertEqual(result.stderr.splitlines(), [message])

    def test_malformed_credit_files_rejected_on_load(self):
        allowlist = self.root / "redistribution.json"
        rule = dict(path="fixture", source="synthetic", modifications="none",
                    reason="test fixture", distributable=True)
        message = "rule 1 credit_files must be a list of relative file paths"
        for licence, wrong_type in (("CC-BY-4.0", "README.md"), ("CC0-1.0", 1)):
            for credits in (wrong_type, None, [1], [""], [" "], ["/outside"],
                            ["../outside"], ["docs/"], ["./README.md"], ["file\0name"]):
                with self.subTest(licence=licence, credits=credits):
                    rule.update(licence=licence, credit_files=credits)
                    allowlist.write_text(json.dumps({"rules": [rule]}), encoding="utf-8")
                    with self.assertRaisesRegex(ValueError, message):
                        load_allowlist(allowlist)
            rule["credit_files"] = wrong_type
            allowlist.write_text(json.dumps({"rules": [rule]}), encoding="utf-8")
            result = subprocess.run([sys.executable, TOOL, "--allowlist", allowlist, "-z"],
                                    input="", capture_output=True, text=True, check=False)
            self.assertEqual(result.returncode, 1)
            self.assertEqual(result.stderr.splitlines(), [message])

    def test_clean_export_runs_reader_tests(self):
        rows = self.rows(self.run_check(repository_files()))
        cleared = [name for name, row in rows.items() if row[0] == "cleared"]
        self.copy(cleared)
        self.assertFalse((self.root / BRUKER / "pulseprogram").exists())
        self.assertEqual(self.run_check(cleared, root=self.root).returncode, 0)
        result = subprocess.run([sys.executable, "-m", "unittest", "tests.test_readers"], cwd=self.root,
                                env={**os.environ, "PYTHONPATH": str(self.root / "src")},
                                capture_output=True, text=True, check=False)
        self.assertEqual(result.returncode, 0, result.stderr[-2000:])


if __name__ == "__main__":
    unittest.main()
