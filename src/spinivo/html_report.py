"""Render a spinivo.assessment/1 report as a self-contained HTML page."""

import ntpath
import os
import re
from decimal import Decimal
from functools import partial
from html import escape
from pathlib import Path

from .assessment_report import _PrintableReport, _check_text, _display_basename, _pairs, _text, baseline_shape_text
from .external_calibration_report import _resolved_file
from .integral_report import render_text as region_text
from .internal_standard_report import _decimal_places, _number_text, _percent_text

__all__ = ["render_html"]

_STYLE = """
body {
  margin: 0 auto;
  max-width: 72rem;
  padding: 1rem clamp(1rem, 4vw, 3rem) 2rem;
  font: 1rem/1.5 system-ui, sans-serif;
  color: #182630;
  background: #fff;
  overflow-wrap: anywhere;
}
h1, h2, h3, h4 { line-height: 1.2; }
h1 { margin: .25em 0; }
h2 { margin-top: 1.6em; }
header, footer { border-top: 2px solid #36686a; padding: .75rem 0; }
footer { margin-top: 2rem; font-size: .9rem; }
.purity { background: #edf5f4; padding: .75rem 1rem; font-weight: bold; }
.region-details { white-space: pre-wrap; }
.table-wrap { overflow-x: auto; margin: .75rem 0; }
table { width: 100%; min-width: 34rem; border-collapse: collapse; }
th, td { padding: .4rem .65rem; border: 1px solid #c5d0d4; text-align: left; vertical-align: top; }
thead { background: #edf2f4; }
@media print {
  body { max-width: none; padding: 0; font-size: 10pt; color: #000; }
  h1, h2, h3, h4 { break-after: avoid; }
  tr { page-break-inside: avoid; break-inside: avoid; }
  .table-wrap { overflow: visible; }
  table { min-width: 0; }
}
"""


def _paragraph(encode, value):
    return f"<p>{encode(value)}</p>"


def _list(encode, title, items):
    return [f"<h2>{encode(title)}</h2>", "<ul>", *(f"<li>{encode(item)}</li>" for item in items), "</ul>"]


def _table(encode, label, headings, rows):
    header = "".join(f'<th scope="col">{encode(heading)}</th>' for heading in headings)
    encoders = [escape if heading == "Unit" else encode for heading in headings]
    return [f'<div class="table-wrap" tabindex="0" role="region" aria-label="{encode(label)}">',
            f"<table><thead><tr>{header}</tr></thead><tbody>",
            *("<tr>" + "".join(f"<td>{encode_cell(_text(cell))}</td>" for encode_cell, cell in zip(encoders, row))
              + "</tr>" for row in rows),
            "</tbody></table></div>"]


def _check_row(check, show):
    return (check["check"], check["status"], check["value"], check["unit"], check["limit"], show(check["reason"]))


_CHECK_COLUMNS = ("Check", "Status", "Value", "Unit", "Limit", "Reason")
_FORMULA_SOURCES = {
    "complex_points / spectral_width_hz", "90 * pulse_width_us / calibrated_90_us",
    "90 * effective_pulse_width_us / calibrated_90_us", "relaxation_delay_s + acquisition_time_s + extra_recovery_s",
    "spectral_width_hz / complex_points", "spectral_width_hz / transformed_points",
    "window_hz / (spectral_width_hz / complex_points)",
}


def _acquisition_inputs(inputs, show):
    for item in inputs:
        source = item["source"]
        yield (item["name"], show(item["value"]), item["unit"], source if source in _FORMULA_SOURCES else show(source))


def _region_lines(region, run_name, show):
    flags, gaps = ([dict(item, reason=show(item["reason"])) for item in region[key]] for key in ("flags", "gaps"))
    observations = region["observations"]
    if any(flag["check"] == "bounds" for flag in flags):
        observations = [dict(obs, details=[dict(trial, reason=show(trial.get("reason"))) for trial in obs["details"]])
                        if obs["check"] == "bounds" else obs for obs in observations]
    return region_text(dict(region, signal=show(region["signal"]), run=run_name, flags=flags, gaps=gaps,
                            observations=observations)).splitlines()


def _run(label, run, show, encode, paragraph, table, run_id):
    source = _run_name(run["source"], label, show)
    settings = run["processing"]
    if settings and "reference_source" in settings:
        settings = dict(settings, reference_source=show(settings["reference_source"]))
    lines = [f"<h3>Run {encode(label)}</h3>",
             paragraph(f'Source: {_text(source)}. Run ID: {_text(run_id)}. '
                       f'Preparation ID: {_text(show(run.get("preparation_id")))}.'),
             paragraph(f'Processing: {_pairs(settings) if settings else "missing"}'),
             "<h4>Acquisition checks</h4>"]
    if run["acquisition"] is None:
        lines.append(paragraph("Acquisition: not measured"))
    for check in run["acquisition"] or ():
        name = f'{show(check["signal"])} {check["check"]}'
        lines.append(paragraph(_check_text(name, dict(check, reason=show(check["reason"])))))
        if check["inputs"]:
            lines.extend(table(f"{name} inputs", ("Input", "Value", "Unit", "Source"),
                               _acquisition_inputs(check["inputs"], show)))
    lines.append("<h4>Regions</h4>")
    if run["regions"] is None:
        lines.append(paragraph("Regions: not measured"))
    for entry in run["regions"] or ():
        region = entry["report"]
        if region is None:
            lines.append(paragraph(f'{show(entry["signal"])} {entry["role"]}: no region result'))
            continue
        run_name = source if region["run"] == run["source"] else show(region["run"])
        summary, *details = _region_lines(region, run_name, show)
        lines.append(f"<p><strong>{encode(summary)}</strong></p>")
        if details:
            details_text = "\n".join(details)
            lines.append(f'<p class="region-details">{encode(details_text)}</p>')
        lines.extend(table(f'{show(entry["signal"])} observations', _CHECK_COLUMNS,
                           (_check_row(obs, show) for obs in region["observations"])))
    return lines


def _method_measurements(method, external, show, paragraph):
    lines = []
    if external:
        for role in ("sample", "calibrant"):
            run = method[role]
            area, scans, per_scan = (_number_text(run[name]) for name in ("area", "scans", "per_scan_area"))
            lines.append(paragraph(f"{role} area = {area}, scans = {scans}, area per scan = {per_scan}"))
    areas = ("J_a", "J_s", "R") if external else ("I_a", "I_s", "R")
    lines.append(paragraph(", ".join(f"{name} = {_number_text(method[name])}" for name in areas)))
    if external:
        for name in ("c_s", "c_a"):
            if method[name] is not None:
                route = f' ({show(method["c_s_route"])})' if name == "c_s" and method["c_s_route"] else ""
                lines.append(_paragraph(escape, f'{name} = {_number_text(method[name])} '
                                        f'{method["concentration_unit"]}{route}'))
    return lines


def _purity_and_standard_text(method):
    standard = Decimal(str(method["u_c"])).scaleb(2)
    purity = Decimal(str(method["purity"]["value"])).scaleb(2)
    places = _decimal_places(standard)
    return _percent_text(purity, places), _percent_text(standard, places)


def _expanded_text(value):
    if value is None:
        return "U unavailable"
    expanded = Decimal(str(value)).scaleb(2)
    return f"U = {_percent_text(expanded, _decimal_places(expanded))}"


def _uncertainty(method, passed, show, paragraph):
    lines = ["<h3>Uncertainty</h3>"]
    if method["purity"]["value"] is not None:
        purity, standard = _purity_and_standard_text(method)
        label = "" if passed else " (calculation only, not checked)"
        lines.append(paragraph(f"Purity = {purity}{label}"))
        lines.append(paragraph(f"u_c = {standard}"))
    else:
        lines.append(paragraph("u_c unavailable"))
    expanded = _expanded_text(method["U"])
    if method["U"] is None:
        expanded += f' ({show(method["U_reason"])})'
    lines.append(paragraph(expanded))
    k = method["k"]
    lines.append(paragraph(f'k = {k["value"]:g}' if k and k["value"] is not None else "k unavailable"))
    return lines


def _input_value(value):
    return _text(value) if isinstance(value, list) else _number_text(value)


def _method_report(method, external, passed, show, captions, paragraph, table):
    def citation(source):
        return [show(captions.get(item, item)) for item in source] if isinstance(source, list) else show(source)

    lines = ["<h2>Method report</h2>", paragraph(method["method"]),
             *_method_measurements(method, external, show, paragraph), "<h3>Inputs</h3>"]
    lines.extend(table("Method inputs", ("Input", "Value", "u", "Unit", "Source"),
                       ((name, _input_value(item["value"]), _input_value(item["u"]), item["unit"],
                         citation(item["source"]))
                        for name, item in method["inputs"].items())))
    if method["budget"]:
        lines.append("<h3>Uncertainty budget</h3>")
        lines.extend(table("Uncertainty budget", ("Input", "Sensitivity", "Contribution", "Share"),
                           ((row["name"], *(_number_text(row[key]) for key in ("sensitivity", "contribution", "share")))
                            for row in method["budget"])))
    if method["covariances"]:
        lines.append("<h3>Covariances</h3>")
        lines.extend(table("Covariances", ("Inputs", "r", "Variance term", "Share", "Source"),
                           ((", ".join(map(_text, row["inputs"])) if row["inputs"] else None,
                             *(_number_text(row[key]) for key in ("r", "term", "share")), show(row["source"]))
                            for row in method["covariances"])))
    lines.extend(_uncertainty(method, passed, show, paragraph))
    return lines


def _path_spellings(path):
    quoted = repr(path)
    yield path
    yield quoted[1:-1]
    if quoted.startswith('"'):
        # A longer path containing both quotes would use single quotes in repr.
        yield quoted[1:-1].replace("'", r"\'")


def _is_path(value):
    return isinstance(value, str) and (
        "/" in value or "\\" in value or ntpath.splitdrive(value)[0] or value in (".", ".."))


def _source_basename(path):
    try:
        return _display_basename(path)
    except (UnicodeEncodeError, KeyError):
        return _display_basename(f"./{path}")


def _absolute_paths(path):
    slash = path.replace("\\", "/")
    if slash.startswith("///"):
        slash = "/" + slash.lstrip("/")
    if ntpath.splitdrive(slash)[0] and os.path is not ntpath:
        # A saved Windows path can be rendered on POSIX.
        return {ntpath.normpath(slash)}
    try:
        expanded = os.path.expanduser(slash)
    except (UnicodeEncodeError, KeyError):
        # Keep the tilde literal when resolving the path below.
        expanded = f"./{slash}"
    if "\0" in expanded:
        return set()
    return {os.path.abspath(expanded), _resolved_file(expanded)} - {None}


def _spellings(paths):
    for path in paths:
        for variant in {path, path.replace("\\", "/"), path.replace("/", "\\")}:
            if variant.strip("/\\."):
                yield from _path_spellings(variant)


def _source_names(report, *, include_ids):
    method = report["method_report"]
    pair = method.get("pair") or {}
    runs = report["runs"] or {}
    names = {}
    for role in dict.fromkeys((*runs, "sample", "calibrant")):
        run = runs.get(role) or {}
        measured = method.get(role) or {}
        paths = (run.get("source"),)
        # Printable run IDs are analyst labels unless the assessment identifies them as files.
        if include_ids:
            paths += (run.get("run_id"), measured.get("run_id"), (measured.get("entered") or {}).get("run_id"),
                      pair.get(f"{role}_run_id"))
        for path in paths:
            if isinstance(path, str) and path.strip("/\\. ") and (
                    _is_path(path) or include_ids and path == run.get("source")):
                name = _source_basename(path) or role
                for spelling in _spellings(_absolute_paths(path) | ({path} if _is_path(path) else set())):
                    names.setdefault(spelling, name)
    path = pair.get("source")
    if isinstance(path, str) and path.strip("/\\. "):
        for spelling in _spellings(_absolute_paths(path) | ({path} if _is_path(path) else set())):
            names.setdefault(spelling, _source_basename(path) or "pair file")
    return names


def _folder_names(hide_folders):
    home = Path.home()
    if hide_folders is None:
        hide_folders = (Path.cwd(), home)
    home_paths = _absolute_paths(str(home))
    names = {}
    for folder in hide_folders:
        paths = _absolute_paths(os.fspath(folder))
        for path in paths:
            _, tail = ntpath.splitdrive(path)
            if tail.strip("/\\"):
                marker = "~" if path in home_paths else "."
                names.update(dict.fromkeys(_spellings((path,)), marker))
    return names


_SLASH_UNITS = {"g/mol", "mg/mL", "mmol/L", "g/g", "mg/mg", "kg/kg"}


def _path_guard(report, hide_folders, known_paths=None):
    """Match known paths in text selected by the renderer."""
    known = dict.fromkeys(_spellings(path for path in map(os.fspath, known_paths or ())
                                    if _is_path(path) and ntpath.splitdrive(path)[1].strip("/\\.")), ".")
    folders = known | _folder_names(hide_folders)
    names = _source_names(report, include_ids=not isinstance(report, _PrintableReport)) | folders

    # Match the longest path at each position so a shorter prefix cannot expose a nested folder.
    paths = sorted(names, key=lambda path: (-len(path), path))
    path_end = r"(?![\w-]|\.[\w-])"
    source_start = r"(?<![\w./\\-])"
    folder_start = r"(?<![\w.-])"  # keeps units such as g/mol when a folder is /mol

    def branch(path):
        if path in known and not (path.startswith(("/", "\\")) or ntpath.isabs(path)):
            # Record loading collapses leading ./ and repeated separators.
            relative = "".join(r"[/\\]+" if part.startswith(("/", "\\")) else re.escape(part)
                               for part in re.split(r"([/\\]+)", path))
            return source_start + r"(?:\.[/\\]+)*" + relative + path_end
        if path not in folders:
            return source_start + re.escape(path) + path_end
        # Only a one-part folder such as /mol needs a start boundary; longer folders are hidden anywhere.
        start = folder_start if not re.search(r"[/\\]", path.strip("/\\")) else ""
        return start + re.escape(path) + path_end

    pattern = re.compile("|".join(map(branch, paths))) if paths else None

    def replace_path(match):
        path = match[0]
        if path in _SLASH_UNITS and not match.string.startswith(("/", "\\"), match.end()):
            return path
        return names.get(path, ".")

    def show(value):
        if pattern is not None and isinstance(value, str):
            return pattern.sub(replace_path, value)
        return value

    return show


def _run_name(value, role, show):
    display = show(value)
    return (_source_basename(value) or role) if display == value and _is_path(value) else display


_READ_FAILURE = "Raw data could not be read"
_READ_MESSAGES = {_READ_FAILURE, *(f"{_READ_FAILURE} ({kind})"
                                  for kind in ("permission denied", "not found", "not a directory", "unreadable"))}


def _prerequisites(checks, show):
    rows, replacements, captions = [], {}, {}
    mismatch = None
    for check in checks:
        name, status, reason = (check[key] for key in ("name", "status", "reason"))
        display = reason
        if status == "cannot be assessed":
            if name in ("reader", "sample reader", "calibrant reader"):
                display = reason if reason in _READ_MESSAGES else _READ_FAILURE
            elif name in ("processing", "sample processing", "calibrant processing"):
                display = "Raw data could not be processed"
            elif name.endswith((" analyte processing", " standard processing",
                                " sample processing", " calibrant processing")):
                display = "Region could not be measured"
            elif reason.startswith("Run mismatch: expected "):
                kind = "Region" if name.rsplit(" ", 2)[-2:-1] == ["region"] else "Acquisition check"
                display = f"{kind} belongs to a different run"
            elif name in ("sample run_id", "calibrant run_id") and reason.startswith("record "):
                display = "Record run ID differs from the raw data source"
        display_name = name
        # A foreign-region check follows its mismatch and repeats its name in the area citation.
        if mismatch and name.endswith(f" {mismatch}"):
            display_name = captions[name] = f"{mismatch} from a different run"
        mismatch = name if display != reason and display == "Region belongs to a different run" else None
        rows.append((show(display_name), status, show(display)))
        if (display_name, display) != (name, reason):
            # The producer repeats a prerequisite verbatim in the blocking list.
            replacements[f"{name}: {reason}"] = f"{display_name}: {display}"
    return rows, replacements, captions


def _pair_reason(reason):
    for prefix, display in (
        ("pair source file could not be read: ", "Pair file could not be read"),
        ("pair source or run folder could not be inspected: ", "Pair file or run folder could not be inspected"),
    ):
        if reason.startswith(prefix):
            return display
    for role in ("sample", "calibrant"):
        for name, label in (("run_id", "run ID"), ("preparation_id", "preparation ID")):
            if reason.startswith(f"pair {role}_{name} ") and f" differs from the {role} record " in reason:
                return f"Pair {role} {label} differs from the {role} record"
    return reason


def render_html(report: dict, *, hide_folders=None, known_paths=None) -> str:
    """Render an assessment as HTML. Supply known paths for additional checks of displayed text."""
    show = _path_guard(report, hide_folders, known_paths)

    def encode(value):
        return escape(show(value) if known_paths is not None else value)

    paragraph, table = partial(_paragraph, encode), partial(_table, encode)
    assay_id, status, method = _text(show(report["assay_id"])), report["status"], report["method_report"]
    checks, replacements, captions = _prerequisites(method["prerequisites"], show)
    passed = status == "pass"
    checked = status
    if passed:
        purity = report["purity"]
        percent, _ = _purity_and_standard_text(method)
        expanded = _expanded_text(method["U"])
        if method["U"] is not None:
            expanded += f' with k = {method["k"]["value"]:g}'
        checked = f'{_text(purity["value"])} {purity["unit"]} ({percent}, {expanded})'
    lines = ["<!DOCTYPE html>", '<html lang="en">', "<head>", '<meta charset="utf-8">',
             '<meta name="viewport" content="width=device-width, initial-scale=1">',
             f"<title>{encode(assay_id)} | Spinivo assessment</title>", f"<style>{_STYLE}</style>",
             "</head>", "<body>", "<header>", f"<h1>{encode(assay_id)}</h1>",
             paragraph(f'Method: {report["method"]} · Mode: {report["mode"]} · Status: {status}'), "</header>",
             "<main>", f'<p class="purity">Checked purity: {encode(checked)}</p>']
    if report["reasons"]:
        lines.extend(_list(encode, "Blocking reasons", (show(replacements.get(reason, _pair_reason(reason)))
                                                        for reason in report["reasons"])))
    if report["not_assessed"]:
        lines.extend(_list(encode, f'Not assessed in {report["mode"]} mode', report["not_assessed"]))
    if checks:
        lines.append("<h2>Checks</h2>")
        lines.extend(table("Prerequisites", ("Check", "Status", "Reason"), checks))
    shape = report.get("baseline_shape")
    if shape is not None:
        if shape["relative_standard_uncertainty_percent"] is None:
            shape = dict(shape, reason=show(shape["reason"]))
        lines.extend(("<h2>Baseline shape</h2>", paragraph(baseline_shape_text(shape))))
    if report["runs"]:
        lines.append("<h2>Runs</h2>")
        for label, run in report["runs"].items():
            run_id = run.get("run_id")
            if not isinstance(report, _PrintableReport):
                run_id = _run_name(run_id, label, show)
            lines.extend(_run(label, run, show, encode, paragraph, table, run_id))
    pairs = report.get("capture_pairs")
    if pairs:
        lines.append("<h2>Capture pairs</h2>")
        lines.extend(table("Capture pairs", ("Signals", *_CHECK_COLUMNS, "Threshold version"),
                           (("/".join(map(show, pair["signals"])), *_check_row(pair, show), pair["threshold_version"])
                            for pair in pairs)))
    lines.extend(_method_report(method, report["method"] == "external_calibration", passed, show, captions,
                                paragraph, table))
    if report["profiles"]:
        lines.append("<h2>Profiles</h2>")
        for name, profile in report["profiles"].items():
            lines.append(paragraph(f"{name} profile: {_pairs(profile)}"))
    lines.extend(("</main>", "<footer>", paragraph(f'{report["schema"]}, spinivo {report["spinivo_version"]}'),
                  paragraph("Spinivo reports what the evidence supports. It makes no general accuracy claim."),
                  "</footer>", "</body>", "</html>"))
    # Escape lone surrogates after all display text and markup have been assembled.
    return "\n".join(lines).encode("utf-8", errors="backslashreplace").decode("utf-8")
