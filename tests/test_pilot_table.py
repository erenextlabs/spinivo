import errno
import io
import os
import subprocess
import sys
import unittest
from contextlib import redirect_stdout
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from unittest.mock import patch

from numpy.linalg import LinAlgError

from tools import compare_references, pilot_table

PROJECT = compare_references.PROJECT
DATA_ROOT = os.environ.get("SPINIVO_NISHIZAKI_ROOT")
AREAS = {
    "G149": 0.47421706 * 1.6039999, "I149": 1.6039999, "G146": 0.74610672, "H146": 1.0,
    "G7": 0.80550614, "G6": 1.0, "G5": 1.0323578, "H5": 1.4779722, "I5": 1.4927728, "F4": 1.0,
}


class PilotTableTests(unittest.TestCase):
    def setUp(self):
        self.areas = AREAS.copy()
        self.references = compare_references.load_references()

    def measure(self, path, regions, references):
        return {cell: SimpleNamespace(area=self.areas[cell], area_reason=None) for cell in regions}

    def rows(self, output):
        return [line[2:-2].split(" | ") for line in output.splitlines() if line.startswith("| FID")]

    def render_rows(self):
        with patch.object(compare_references, "measure_regions", side_effect=self.measure):
            return {row[1]: row for row in self.rows(pilot_table.render_table(PROJECT, self.references))}

    def test_table_rows(self):
        stdout = io.StringIO()
        with (patch.object(compare_references, "measure_regions", side_effect=self.measure) as measure,
              redirect_stdout(stdout)):
            pilot_table.main([str(PROJECT)])
        self.assertEqual(measure.call_count, 6)
        output = stdout.getvalue()
        self.assertIn("Non-independent development evidence. No accuracy claim.", output)
        self.assertIn("greater than 0.01 (1.00%)", output)
        rows = self.rows(output)
        self.assertEqual([row[:7] for row in rows], [
            ["FID02", "G149/I149", "MA/CAF_H7", "0.47417753", "0.47421706", "+0.01%", "no"],
            ["FID02", "G146/H146", "MA/DMSO2", "0.74689663", "0.74610672", "-0.11%", "no"],
            ["FID02", "I149/H146", "CAF_H7/DMSO2", "1.586786", "1.6039999", "+1.08%", "yes"],
            ["FID05", "G7/G6", "DMSO2 (CD3OD)/DMSO2 (DMSO-d6)", "0.80521878", "0.80550614", "+0.04%", "no"],
            ["FID06", "G5/F4", "BTMSB/DMSO2", "1.032216", "1.0323578", "+0.01%", "no"],
            ["FID06", "H5/F4", "INH (7.72 ppm)/DMSO2", "1.5041289", "1.4779722", "-1.74%", "yes"],
            ["FID06", "I5/F4", "INH (8.65 ppm)/DMSO2", "1.5096759", "1.4927728", "-1.12%", "yes"],
        ])
        by_cells = {row[1]: row for row in rows}
        # 99.9 × 1.0004243803 × (0.26387499 / 0.55648986) / 0.47421706 ≈ 99.9341.
        self.assertEqual(by_cells["G149/I149"][7:10], ["99.94 %", "99.93 %", "+0.03 pp"])
        # 99.9 × 0.9943875139 × 1.6039999 / (0.55648986 / 0.35070252) ≈ 100.4170.
        self.assertEqual(by_cells["I149/H146"][7:10], ["99.34 %", "100.42 %", "+0.52 pp"])
        for cells, reason in (
            ("G146/H146", "MA/DMSO2 control in the calibrant tube; no caffeine assay"),
            ("G7/G6", "solvent-transfer challenge; pair unusable for matched EC purity"),
            ("G5/F4", "workbook gives no BTMSB result"),
            ("H5/F4", "no INH certificate"),
            ("I5/F4", "no INH certificate"),
        ):
            with self.subTest(cells=cells):
                self.assertEqual(by_cells[cells][7:10], ["unavailable"] * 3)
                self.assertIn(reason, by_cells[cells][10])

    def test_miss_uses_fixture_tolerance_before_rounding(self):
        self.references["relative_tolerance"] = 0.0108
        self.assertEqual(self.render_rows()["I149/H146"][5:7], ["+1.08%", "yes"])
        self.references["relative_tolerance"] = 0.0109
        self.assertEqual(self.render_rows()["I149/H146"][5:7], ["+1.08%", "no"])

    def test_failed_run_leaves_other_ratios_available(self):
        for error in (ValueError, LinAlgError):
            def measure(path, regions, references):
                if "G149" in regions:
                    raise error("read failed | bad header\ntruncated")
                return self.measure(path, regions, references)

            with (self.subTest(error=error.__name__),
                  patch.object(compare_references, "measure_regions", side_effect=measure)):
                rows = {row[1]: row for row in self.rows(pilot_table.render_table(PROJECT, self.references))}
                self.assertEqual(len(rows), 7)
                for cells, cell, workbook in (("G149/I149", "G149", "99.94 %"), ("I149/H146", "I149", "99.34 %")):
                    self.assertEqual(rows[cells][4:10], ["unavailable"] * 3 + [workbook] + ["unavailable"] * 2)
                    self.assertIn(fr"{cell}: read failed \| bad header truncated", rows[cells][10])
                self.assertEqual(rows["G146/H146"][4], "0.74610672")

    def test_empty_data_root_gives_reasons_without_local_paths(self):
        table, comparison = io.StringIO(), io.StringIO()
        with TemporaryDirectory() as root:
            with redirect_stdout(table):
                pilot_table.main([root])
            with (patch.object(sys, "argv", ["compare_references.py", root]), redirect_stdout(comparison)):
                compare_references.main()

        self.assertNotIn(root, table.getvalue())
        self.assertNotIn(root, comparison.getvalue())
        rows = self.rows(table.getvalue())
        comparison_rows = comparison.getvalue().splitlines()
        self.assertEqual(len(rows), 7)
        self.assertEqual(len(comparison_rows), 7)
        for row, comparison_row in zip(rows, comparison_rows):
            with self.subTest(cells=row[1]):
                self.assertEqual(row[4:7], ["unavailable"] * 3)
                for cell in row[1].split("/"):
                    reason = f"{cell}: no JDF file or Bruker acquisition directory"
                    self.assertIn(reason, row[10])
                    self.assertIn(reason, comparison_row)

    def test_io_error_keeps_reason_without_filename(self):
        private_file = "/private/pilot.jdf"
        failure = PermissionError(errno.EACCES, "Permission denied", private_file)
        with patch.object(compare_references, "measure_regions", side_effect=failure):
            output = pilot_table.render_table(PROJECT, self.references)
        self.assertNotIn(private_file, output)
        self.assertIn("G149: Permission denied", output)

    def test_unavailable_ratio_has_a_reason(self):
        for area, reason in ((0.0, "H146: zero denominator area"), (float("nan"), "H146: nonfinite area"),
                             (1e-309, "non-finite Spinivo ratio")):
            with self.subTest(area=area):
                self.areas["H146"] = area
                ec = self.render_rows()["I149/H146"]
                self.assertEqual(ec[4:10], ["unavailable"] * 3 + ["99.34 %"] + ["unavailable"] * 2)
                self.assertIn(reason, ec[10])

    def test_compare_references_output(self):
        bounds = "workbook integration bounds and intensity scaling undocumented"
        transfer = f"{bounds}; cross-run response and receiver scaling unverified"
        order = f"{transfer}; H5/I5 assigned in increasing ppm order; workbook order unverified"
        expected = (
            "FID02 MA/CAF_H7 (G149/I149) reference=0.47417753 ours=0.47421706 "
            f"relative_residual=+0.0083% evidence_gaps={bounds}\n"
            "FID02 MA/DMSO2 (G146/H146) reference=0.74689663 ours=0.74610672 "
            f"relative_residual=-0.1058% evidence_gaps={bounds}\n"
            "FID02 CAF_H7/DMSO2 (I149/H146) reference=1.586786 ours=1.6039999 "
            f"relative_residual=+1.0848% evidence_gaps={transfer}\n"
            "FID05 DMSO2 (CD3OD)/DMSO2 (DMSO-d6) (G7/G6) reference=0.80521878 ours=0.80550614 "
            f"relative_residual=+0.0357% evidence_gaps={transfer}; solvent transfer and pulse-width correction unvalidated\n"
            "FID06 BTMSB/DMSO2 (G5/F4) reference=1.032216 ours=1.0323578 "
            f"relative_residual=+0.0137% evidence_gaps={transfer}\n"
            "FID06 INH (7.72 ppm)/DMSO2 (H5/F4) reference=1.5041289 ours=1.4779722 "
            f"relative_residual=-1.7390% evidence_gaps={order}\n"
            "FID06 INH (8.65 ppm)/DMSO2 (I5/F4) reference=1.5096759 ours=1.4927728 "
            f"relative_residual=-1.1197% evidence_gaps={order}\n"
        )
        stdout = io.StringIO()
        with (patch.object(sys, "argv", ["compare_references.py", str(PROJECT)]),
              patch.object(compare_references, "measure_regions", side_effect=self.measure), redirect_stdout(stdout)):
            compare_references.main()
        self.assertEqual(stdout.getvalue().encode(), expected.encode())

    @unittest.skipUnless(DATA_ROOT, "set SPINIVO_NISHIZAKI_ROOT to the extracted Nishizaki deposit")
    def test_real_table_matches_docs(self):
        docs = (PROJECT / "docs/pilot-pairs.md").read_text(encoding="utf-8")
        block = docs.split("<!-- pilot-table:start -->\n\n", 1)[1].split("\n<!-- pilot-table:end -->", 1)[0]
        command = [sys.executable, str(PROJECT / "tools/pilot_table.py"), DATA_ROOT]
        result = subprocess.run(command, cwd=PROJECT, check=True, capture_output=True)
        self.assertEqual(result.stdout, block.encode())
