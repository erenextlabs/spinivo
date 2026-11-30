"""Print the pinned Nishizaki pilot comparisons as a Markdown table."""

import argparse
import sys
from math import isfinite
from pathlib import Path

if __name__ == "__main__":
    project = Path(__file__).resolve().parents[1]
    sys.path[:0] = [str(project), str(project / "src")]

from tools.compare_references import load_references, pilot_rows, preflight_pilots, resolve_data_root


# FID02 Pattern 4 workbook cells on the inferred caffeine certificate basis.
L149 = 1.0004243803
O149 = 0.9943875139
CAFFEINE_CERTIFICATE_PERCENT = 99.9
CAFFEINE_CELLS = {("FID02", "G149/I149"): L149, ("FID02", "I149/H146"): O149}
UNAVAILABLE = "unavailable"
MASS_FRACTION_GAPS = {
    "G146/H146": "MA/DMSO2 control in the calibrant tube; no caffeine assay",
    "G7/G6": "solvent-transfer challenge; pair unusable for matched EC purity",
    "G5/F4": "workbook gives no BTMSB result",
    "H5/F4": "no INH certificate; workbook gives a combined INH result for H5 and I5",
    "I5/F4": "no INH certificate; workbook gives a combined INH result for H5 and I5",
}


def _mass_fractions(row, ratio, gaps):
    workbook_cell = CAFFEINE_CELLS.get((row.pilot, row.cells))
    if workbook_cell is None:
        gaps.append(MASS_FRACTION_GAPS.get(row.cells, "no pinned workbook mass fraction for this ratio"))
        return UNAVAILABLE, UNAVAILABLE, UNAVAILABLE

    # L149 uses K149, whose area term is I149/G149. O149 uses I149/H146.
    inverse = row.cells == "G149/I149"
    workbook = CAFFEINE_CERTIFICATE_PERCENT * workbook_cell
    workbook_text = f"{workbook:.2f} %"
    if ratio is None:
        return workbook_text, UNAVAILABLE, UNAVAILABLE
    if ratio <= 0 or "nonpositive signal area" in row.gaps:
        gaps.append("caffeine mass fraction requires positive signal areas")
        return workbook_text, UNAVAILABLE, UNAVAILABLE

    scale = row.reference / ratio if inverse else ratio / row.reference
    spinivo = workbook * scale
    if not isfinite(spinivo):
        gaps.append("non-finite caffeine mass fraction")
        return workbook_text, UNAVAILABLE, UNAVAILABLE
    return workbook_text, f"{spinivo:.2f} %", f"{spinivo - CAFFEINE_CERTIFICATE_PERCENT:+.2f} pp"


def _table_row(row, tolerance):
    ratio, residual = row.ratio, row.residual
    gaps = list(row.gaps)
    if ratio is not None and not isfinite(ratio):
        ratio = residual = None
        gaps.append("non-finite Spinivo ratio")
    if residual is not None and not isfinite(100 * residual):
        residual = None
        gaps.append("non-finite relative residual in percent")

    workbook, spinivo, difference = _mass_fractions(row, ratio, gaps)
    measured = UNAVAILABLE if ratio is None else f"{ratio:.8g}"
    relative = UNAVAILABLE if residual is None else f"{residual:+.2%}"
    miss = UNAVAILABLE if residual is None else "yes" if abs(residual) > tolerance else "no"
    reasons = " ".join("; ".join(gaps).splitlines()).replace("\\", "\\\\").replace("|", r"\|")
    return (f"| {row.pilot} | {row.cells} | {row.signals} | {row.reference:.8g} | {measured} | {relative} | {miss} | "
            f"{workbook} | {spinivo} | {difference} | {reasons} |")


def render_table(root, references):
    tolerance = references["relative_tolerance"]
    lines = [
        "**Non-independent development evidence. No accuracy claim.**",
        f"A miss is an absolute relative residual greater than {tolerance:g} ({tolerance:.2%}).",
        "The caffeine estimates hold the workbook's other factors fixed and use its 0.999 basis.",
        "The certificate difference is the Spinivo mass fraction minus the 99.9 % certificate in percentage points.",
        "",
        "| Pilot | Cells | Signals | Workbook ratio | Spinivo ratio | Relative residual (%) | Miss | "
        "Workbook mass fraction | Spinivo mass fraction | Certificate difference | Reason or evidence gaps |",
        "|---|---|---|---:|---:|---:|---|---:|---:|---:|---|",
    ]
    lines.extend(_table_row(row, tolerance) for pilot in references["pilots"]
                 for row in pilot_rows(root, pilot, references))
    return "\n".join(lines)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data_root", type=Path, help="local data cache or extracted Nishizaki deposit directory")
    root = resolve_data_root(parser, parser.parse_args(argv).data_root)
    references = load_references()
    preflight_pilots(parser, references)
    print(render_table(root, references))


if __name__ == "__main__":
    main()
