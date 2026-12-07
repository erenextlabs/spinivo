"""Render what assess_record returns as one versioned JSON report (spinivo.assessment/1) and plain text."""

import os
import posixpath
from collections import Counter
from functools import partial
from ntpath import splitdrive
from os import PathLike
from pathlib import Path
from unicodedata import category

from . import __version__, external_calibration_report, internal_standard_report
from .acquisition import _PULSE_PROGRAMS
from .assay_record import AssayRecord
from .external_calibration import PairRecord
from .external_calibration_report import (
    _caption_sources, _resolved_file, _run_caption, _run_files, _run_reason_names,
)
from .integral_checks import IntegralThresholds
from .integral_report import (
    _check_reason, _input_source, _json_value, _observation_report, _redact_reasons,
    region_report, render_json, render_text as region_text,
)
from .internal_standard import InternalStandardResult
from .internal_standard_report import _text_or_none
from .pipeline import ExternalCalibrationAssessment, InternalStandardAssessment

__all__ = ["assessment_paths", "assessment_report", "render_json", "render_text"]

SCHEMA = "spinivo.assessment/1"
NOT_ASSESSED = ("raw data, processing and referencing", "acquisition checks: recovery, snr, resolution",
                "integral region checks", "capture pair checks")
_METHODS = {"internal_standard": internal_standard_report, "external_calibration": external_calibration_report}
_UNITS = (("_mhz", "MHz"), ("_hz", "Hz"), ("_ppm", "ppm"), ("_us", "us"), ("_deg", "deg"), ("_s", "s"),
          ("_points", "count"), ("scans", "count"), ("height", "intensity"), ("noise_sd", "intensity"))


class _PrintableReport(dict):
    """An HTML projection whose run IDs may be analyst labels with separators."""


def _display_basename(source, record_folder=None):
    path = posixpath.expanduser(str(source or "").replace("\\", "/"))
    if path.startswith("///"):
        path = "/" + path.lstrip("/")
    drive, tail = splitdrive(path)
    if not drive:
        absolute = posixpath.abspath(tail)
        if absolute in (posixpath.abspath("."), posixpath.expanduser("~")):
            return None
        # A symlink before '..' can make the lexical basename an unrelated folder name.
        if ".." in tail.split("/") and _resolved_file(path) != absolute:
            return None
    if record_folder is not None:
        resolved = _resolved_file(str(source or ""))
        folder = str(record_folder)
        if (posixpath.abspath(path) == posixpath.abspath(folder.replace("\\", "/"))
                or resolved is not None and resolved == _resolved_file(folder)):
            return None
    name = posixpath.basename(posixpath.normpath(tail))
    if name.strip() and name not in (".", ".."):
        return "".join("\ufffd" if category(char) == "Cs" else char for char in name)
    return None


def _display_run_names(runs, record_folder):
    names = {run.run: _display_basename(run.source, record_folder) or run.run for run in runs}
    counts = Counter(names.values())
    return {role: f"{name} ({role})" if counts[name] > 1 else name for role, name in names.items()}


def _location_paths(location):
    path = os.fspath(location)
    if "\0" in path:
        return set()
    # Keep literal spellings for redaction even if the filesystem cannot encode the path.
    return {path, os.path.abspath(os.path.expanduser(path)), _resolved_file(path)} - {None}


def _declared_files(record):
    return None if record is None else {role: run.get("file") for role, run in record.runs.items()}


def assessment_paths(obj, record_folder=None, *, record: AssayRecord | None = None) -> set[str]:
    """Collect locations for the HTML guard, including declared files when no reader source exists."""
    folder = Path(record_folder).absolute() if record_folder is not None else None
    locations = [folder]
    if isinstance(obj, (InternalStandardAssessment, ExternalCalibrationAssessment)):
        runs = {run.run: run for run in obj.runs}
        locations.extend(run.source for run in runs.values())
        if isinstance(obj, ExternalCalibrationAssessment):
            assay = obj.assay
            locations.extend(path for files in _run_files(assay, runs, _declared_files(record)).values()
                             for path in files)
            if isinstance(assay.pair, PairRecord):
                locations.append(assay.pair.source)
    if record is not None:
        locations.extend(run.get("file") for run in record.runs.values())
    paths = {path for location in locations if location for path in _location_paths(location)}
    if record_folder is not None and "\0" not in os.fspath(record_folder):
        paths.add(os.fspath(record_folder))
    shared = {parent for folder in (Path.cwd(), Path.home()) for path in _location_paths(folder)
              for parent in Path(path).parents}
    parents = {parent for path in paths for parent in Path(path).parents}
    paths |= {str(parent) for parent in parents - shared if parent != parent.parent}
    if record is not None and folder is not None:
        # The loader anchors relative entries to the resolved record folder.
        base = os.path.join(_resolved_file(str(folder)) or os.path.abspath(folder), "")
        relative = {path[len(base):] for path in paths if path.startswith(base) and path != base}
        paths |= relative | {f"./{path}" for path in relative if "/" not in path}
    return {path for path in paths if path != Path(path).anchor}


def _check_report(check, *, display_run=None, role=None):
    inputs = [{"name": item.name,
               "value": None if role is not None and item.name == "pulse_program"
               and item.value not in _PULSE_PROGRAMS else item.value,
               "source": _input_source(item, check.check, role, check.signal),
               "unit": next((unit for suffix, unit in _UNITS if item.name.endswith(suffix)), None)}
              for item in check.inputs]
    return {"run": check.run if display_run is None else display_run,
            "signal": check.signal, "check": check.check, "status": check.status,
            "value": check.value, "unit": check.unit, "limit": check.limit,
            "reason": _check_reason(check, role), "inputs": inputs}


def _region_entry(source, role, signal, region, profiles, *, display_run=None, run_role=None, caption_source=None):
    if region is not None and region.baseline.details.recovery.limit != profiles.baseline_limit:
        raise ValueError("Baseline limit does not match the region observations")
    report = None
    if region is not None:
        report = region_report(region, run=source, signal=signal, thresholds=profiles.integral,
                               run_role=run_role, display_run=display_run, caption_source=caption_source)
    return {"role": role, "signal": signal, "report": report}


def _run_report(run, profiles, display_runs, run_files, record_folder, caption_source):
    acquisition, regions = run.acquisition, run.regions
    run_id = _text_or_none(run.run_id)
    display_run = display_runs.get(run.run)
    role = run.run if display_run is not None else None
    if role is not None:
        run_id = _run_caption(run_id, display_runs, run_files, record_folder, role=role)
    return {"source": run.source if display_run is None else display_run, "run_id": run_id,
            "preparation_id": _text_or_none(run.preparation_id), "processing": run.settings,
            "acquisition": None if acquisition is None else [
                _check_report(check, role=role,
                              display_run="different run" if role and check.run != str(run.source) else display_run)
                for check in acquisition],
            "regions": None if regions is None else [
                _region_entry(run.source, *entry, profiles, display_run=display_run, run_role=role,
                              caption_source=caption_source) for entry in regions]}


def assessment_report(obj, record: AssayRecord | None = None, *, thresholds: IntegralThresholds | None = None,
                      printable: bool = False, record_folder: str | PathLike | None = None) -> dict:
    """Report with the profiles stored at evaluation; a calculation-only result needs its record.

    A threshold override that differs from the applied profile raises. Purity is a result only on pass.
    The printable option uses display identities and diagnostics, with a role for the record folder.
    """
    if printable and record_folder is not None:
        record_folder = Path(record_folder).absolute()
    display_runs, run_files = {}, {}
    caption_source = None
    if isinstance(obj, (InternalStandardAssessment, ExternalCalibrationAssessment)):
        profiles, runs = obj.profiles, obj.runs
        if printable:
            display_runs = _display_run_names(runs, record_folder)
            declared = _declared_files(record)
            run_files = (_run_files(obj.assay, {run.run: run for run in runs}, declared)
                         if isinstance(obj, ExternalCalibrationAssessment) else {
                             run.run: {str(path) for path in (run.source, (declared or {}).get(run.run))
                                       if path is not None} for run in runs})
            caption_source = partial(_run_caption, display_runs=display_runs, run_files=run_files,
                                     record_folder=record_folder)
        if isinstance(obj, InternalStandardAssessment):
            method = mode = "internal_standard"
            method_report = internal_standard_report.purity_report(obj, printable=printable)
            if caption_source is not None:
                _caption_sources(method_report, caption_source)
        else:
            method = mode = "external_calibration"
            method_report = external_calibration_report.purity_report(
                obj, display_runs=display_runs if printable else None, run_files=run_files, record_folder=record_folder)
        pairs = [{"signals": (first, second), **_observation_report(pair)} for first, second, pair in obj.capture_pairs]
    elif isinstance(obj, InternalStandardResult):
        if record is None:
            raise TypeError("A calculation-only result requires its record")
        if record.mode != "calculation_only":
            raise ValueError(f"Record mode {record.mode!r} does not match the calculation_only assessment")
        method, mode, profiles, runs = "internal_standard", "calculation_only", None, ()
        method_report, pairs = internal_standard_report.purity_report(obj, record.assay, printable=printable), None
    else:
        raise TypeError(f"Unsupported assessment: {type(obj).__name__}")
    if record is not None and record.mode != mode:
        raise ValueError(f"Record mode {record.mode!r} does not match the {mode} assessment")
    if thresholds is not None and (profiles is None or thresholds not in (profiles.integral, profiles.requested_integral)):
        raise ValueError("Threshold override does not match the profile applied at evaluation")
    status = method_report["status"]
    report = _json_value({
        "schema": SCHEMA, "spinivo_version": __version__, "method": method, "mode": mode,
        "assay_id": method_report["assay_id"], "status": status,
        "purity": {"value": method_report["purity"]["value"] if status == "pass" else None, "unit": "fraction"},
        "reasons": method_report["reasons"],
        "not_assessed": NOT_ASSESSED if profiles is None else (),
        "profiles": None if profiles is None else {
            "integral": profiles.integral, "acquisition": profiles.acquisition,
            "baseline": {"algorithm_version": profiles.baseline_algorithm, "limit": profiles.baseline_limit},
        },
        "runs": None if profiles is None else {
            run.run: _run_report(run, profiles, display_runs, run_files, record_folder, caption_source) for run in runs},
        "capture_pairs": pairs,
        "method_report": method_report,
        **({"baseline_shape": obj.baseline_shape} if profiles is not None else {}),
    })
    if printable:
        if caption_source is not None:
            _caption_sources(report["runs"], caption_source)
        return _PrintableReport(_redact_reasons(report, _run_reason_names(display_runs, run_files, record_folder)))
    return report


def _escape_text(value):
    return "".join(ascii(char)[1:-1] if category(char) in {"Cc", "Cf", "Cs", "Zl", "Zp"} else char
                   for char in value)


def _escape_text_values(value):
    # Escape the fields before the nested renderers insert their own line breaks.
    if isinstance(value, str):
        return _escape_text(value)
    if isinstance(value, dict):
        return {key: _escape_text_values(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [_escape_text_values(item) for item in value]
    return value


def _text(value):
    if isinstance(value, list):
        return f'[{", ".join(map(_text, value))}]'
    return "missing" if value is None else f"{value:.8g}" if isinstance(value, float) else str(value)


def _pairs(values):
    return ", ".join(f"{key} = {_text(value)}" for key, value in values.items())


def _check_text(name, check):
    return (f'{name}: {check["status"]}, value = {_text(check["value"])} {check["unit"]}, '
            f'limit = {_text(check["limit"])}: {check["reason"]}')


def baseline_shape_text(shape):
    value = shape["relative_standard_uncertainty_percent"]
    detail = f"{_text(value)} % relative standard uncertainty" if value is not None else shape["reason"]
    return f'Baseline shape ({shape["method_version"]}, diagnostic): {shape["status"]}, {detail}'


def _run_text(label, run):
    lines = [f'  Run {label}: {_text(run["source"])}, run_id = {_text(run.get("run_id"))}, '
             f'preparation_id = {_text(run.get("preparation_id"))}',
             f'    processing: {_pairs(run["processing"]) if run["processing"] else "missing"}',
             *(f"    {part}: not measured" for part in ("acquisition", "regions") if run[part] is None)]
    for check in run["acquisition"] or ():
        lines.append("    " + _check_text(f'{check["signal"]} {check["check"]}', check))
        lines.extend(f'      {item["name"]} = {_text(item["value"])}'
                     f'{" " + item["unit"] if item["unit"] and item["value"] is not None else ""} '
                     f'({_text(item["source"])})' for item in check["inputs"])
    for region in run["regions"] or ():
        if region["report"] is None:
            lines.append(f'    {region["signal"]} {region["role"]}: no region result')
            continue
        lines.extend(f"    {line}" for line in region_text(_escape_text_values(region["report"])).splitlines())
        lines.extend("      " + _check_text(obs["check"], obs) for obs in region["report"]["observations"])
    return lines


def render_text(report: dict) -> str:
    """Keep every pass, flag and gap record, the blocking reasons and what the mode did not assess."""
    purity, method = report["purity"], report["method_report"]
    checked = f'{_text(purity["value"])} {purity["unit"]}' if purity["value"] is not None else report["status"]
    lines = [f'{_text(report["assay_id"])} ({report["method"]}, {report["mode"]} mode): {report["status"]}',
             f'  {report["schema"]}, spinivo {report["spinivo_version"]}', f"  Checked purity: {checked}"]
    if report.get("baseline_shape") is not None:
        lines.append("  " + baseline_shape_text(report["baseline_shape"]))
    for title, items in (("Blocking reasons", report["reasons"]),
                         (f'Not assessed in {report["mode"]} mode', report["not_assessed"]),
                         ("Checks", [f'{c["name"]}: {c["status"]}: {c["reason"]}' for c in method["prerequisites"]])):
        if items:
            lines.extend((f"  {title}", *(f"    {item}" for item in items)))
    lines.extend(f"  {name} profile: {_pairs(profile)}" for name, profile in (report["profiles"] or {}).items())
    for label, run in (report["runs"] or {}).items():
        lines.extend(_run_text(label, run))
    for pair in report.get("capture_pairs") or ():
        name = "/".join(pair["signals"]) + " capture_pair"
        lines.append(f'  {_check_text(name, pair)} (threshold version = {pair["threshold_version"]})')
    method_text = _METHODS[report["method"]].render_text(_escape_text_values(method))
    lines.extend(f"  {line}" for line in method_text.splitlines())
    return "\n".join(_escape_text(line) for line in lines)
