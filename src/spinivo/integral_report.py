"""Render integral region checks as versioned JSON and plain text."""

from __future__ import annotations

import json
import re
from dataclasses import asdict, is_dataclass, replace
from math import isfinite
from numbers import Integral, Real

from .acquisition import CheckResult
from .integral_checks import BaselineDetails, IntegralThresholds
from .integral_components import ComponentObservation, RegionResult
from .internal_standard import _check_display_reason
from .processing import _AMBIGUOUS_PHASE


def _json_value(value):
    if value is None or isinstance(value, (str, bool)):
        return value
    if isinstance(value, Integral):
        return int(value)
    if isinstance(value, Real):
        number = float(value)
        return number if isfinite(number) else None
    if is_dataclass(value):
        value = asdict(value)
    if isinstance(value, dict):
        return {key: _json_value(item) for key, item in value.items()}
    if isinstance(value, (tuple, list)):
        return [_json_value(item) for item in value]
    raise TypeError(f"Unsupported report value: {type(value).__name__}")


def _redact_reasons(report, run_names):
    paths = {}
    for path, name in run_names.items():
        if path.strip("./\\") and ("/" in path or "\\" in path):
            paths.setdefault(path.rstrip("/\\"), name)
    if not paths:
        return report
    alternatives = []
    for path in sorted(paths, key=lambda path: (-len(path), path)):
        token = re.escape(path)
        if "/" in path or "\\" in path:
            alternatives.append(token)
        else:
            # A bare directory name can also be an ordinary word in the diagnosis.
            alternatives.extend((rf"{token}(?=[/\\])", rf"(?<='){token}(?=')",
                                 rf'(?<="){token}(?=")', rf"\A{token}\Z"))
    pattern = re.compile(r"(?<![\w./\\-])(?:" + "|".join(alternatives) + r")(?![\w-]|\.[\w-])")

    def scrub(reason):
        return pattern.sub(lambda match: paths[match[0]], reason) if isinstance(reason, str) else reason

    def visit(value):
        if isinstance(value, dict):
            for key, item in value.items():
                if key == "reason":
                    value[key] = scrub(item)
                elif key == "reasons":
                    value[key] = [scrub(reason) for reason in item]
                else:
                    visit(item)
        elif isinstance(value, list):
            for item in value:
                visit(item)

    visit(report)
    return report


_MEASURED_INPUTS = {"snr": ("height", "noise_sd", "noise_bounds_ppm"),
                    "resolution": ("fwhm_hz", "transformed_points")}


def _source_caption(source, run_names):
    if isinstance(source, str) and ("/" in source or "\\" in source):
        return run_names.get(source, source)
    return source


def _input_source(item, check, run_label, signal):
    if run_label is not None and item.source is not None and item.name in _MEASURED_INPUTS.get(check, ()):
        label = f"{run_label} {signal}" if run_label else signal
        return f"{label}: processed spectrum ({item.name})"
    return item.source


def _check_reason(check, role):
    return (_check_display_reason(check) if role is not None else None) or check.reason


def _snr_details(check, run, role, signal):
    # Serialize the public CheckResult fields explicitly so display metadata stays out of JSON.
    label = run if role is None else role
    return {"run": check.run if run is None and role is None else run, "signal": check.signal, "check": check.check,
            "status": check.status, "value": check.value, "limit": check.limit, "unit": check.unit,
            "reason": _check_reason(check, role),
            "inputs": [{"name": item.name, "value": item.value,
                        "source": _input_source(item, check.check, label, signal)} for item in check.inputs]}


_BASELINE_RECOVERY_GAP = "Baseline recovery could not be evaluated"
_RECOVERY_REASONS = frozenset((
    _AMBIGUOUS_PHASE,
    "ppm bounds must contain exactly two values", "ppm bounds must be finite numbers",
    "ppm bounds must span a nonzero interval",
    "Spectrum has no baseline correction", "No recovery recorded for these bounds during processing",
    "Nominal area must be finite and positive", "Position sensitivity is nonfinite",
    "Missing baseline anchor bracket for straight-line placement", "Placement sensitivity is nonfinite",
))
_RECOVERY_TRIAL_REASONS = frozenset((
    "Cannot scale the addition to a positive in-window area", "Recovered area ratio is nonfinite",
    "Integral area is nonfinite",
    "Added signal leaves fewer than two quiet anchor blocks",
    "Baseline windows must contain at least two distinct spectrum points",
    "ppm bounds must span a nonzero interval",
    "ppm bounds must span a nonzero interval within the spectral width",
    "Integration region reaches the band edge of the computed grid",
))


def _printable_recovery_reason(reason):
    reasons = []
    for detail in reason.split(". "):
        trial, _, cause = detail.partition(": ")
        if detail in _RECOVERY_REASONS or (trial in ("Midpoint recovery", "25% recovery", "75% recovery")
                                           and cause in _RECOVERY_TRIAL_REASONS):
            reasons.append(detail)
        elif _BASELINE_RECOVERY_GAP not in reasons:
            reasons.append(_BASELINE_RECOVERY_GAP)
    return ". ".join(reasons)


def _baseline_reason(reason, recovery_reason):
    return reason.replace(recovery_reason, _printable_recovery_reason(recovery_reason)) if recovery_reason else reason


def _observation_report(observation, *, run=None, display_run=None, run_role=None, signal=None):
    reason = observation.reason
    if isinstance(observation, ComponentObservation):
        details = {"bands": observation.bands} if observation.check == "satellites" else None
    else:
        details = observation.details
        if observation.check == "snr" and isinstance(details, CheckResult):
            if run_role is not None:
                reason = _check_display_reason(details) or reason
                if details.run != str(run):
                    display_run = run_role = "different run"
                    signal = details.signal
            details = _snr_details(details, display_run, run_role, signal)
        elif run_role is not None and isinstance(details, BaselineDetails):
            recovery = details.recovery
            if recovery.reason:
                printable = _printable_recovery_reason(recovery.reason)
                reason = reason.replace(recovery.reason, printable)
                details = replace(details, recovery=replace(recovery, reason=printable))
    return {
        "check": observation.check, "status": observation.status,
        "value": observation.value, "unit": observation.unit, "limit": observation.limit,
        "reason": reason, "threshold_version": observation.threshold_version, "details": details,
    }


def _threshold_report(result, thresholds):
    """Verify the supplied profile and recorded observations against the profile used at evaluation."""
    if thresholds not in (result.thresholds, result.requested_thresholds):
        raise ValueError("Threshold profile does not match the region observations")
    profile = asdict(result.thresholds)
    limits = {"area": None, "snr": profile["min_snr"]}
    if any(observation.threshold_version != profile["version"]
           or observation.limit != limits.get(observation.check, profile["max_relative_change"])
           for observation in result.observations):
        raise ValueError("Threshold profile does not match the region observations")
    return profile


def region_report(result: RegionResult, *, run: str, signal: str, thresholds: IntegralThresholds,
                  run_role: str | None = None, display_run: str | None = None, caption_source=None) -> dict:
    """Build a region report with the applied profile and optional assessment source captions."""
    evidence = result.evidence
    region_run = run if display_run is None else display_run
    recovery_reason = None
    if run_role is not None:
        display_run = region_run
        if result.run is not None and result.run != str(run):
            region_run = "different run"
        recovery_reason = result.baseline.details.recovery.reason
    report = _json_value({
        "schema": "spinivo.integral_region/1",
        "run": region_run,
        "signal": signal,
        "bounds_ppm": result.bounds_ppm,
        "nominal_area": {"value": result.nominal_area, "unit": result.area.unit},
        "status": result.status,
        "purity_eligible": result.status == "pass",
        "flags": [{"check": check, "reason": reason} for check, reason in result.flags],
        "gaps": [{"check": check, "reason": _baseline_reason(reason, recovery_reason if check == "baseline" else None)}
                 for check, reason in result.gaps],
        "thresholds": _threshold_report(result, thresholds),
        "evidence": {"target_source": evidence.target_source, "foreign_source": evidence.foreign_source,
                     "satellite_source": evidence.satellite_source, "satellite_convention": evidence.satellite_convention},
        "observations": [_observation_report(observation, run=run, display_run=display_run,
                                             run_role=run_role, signal=signal)
                         for observation in result.observations],
    })
    if display_run is not None:
        names = {str(run): str(display_run)}
        snr = result.snr.details
        for source in (result.run, snr.run if isinstance(snr, CheckResult) else None):
            if source is not None and source != str(run):
                names[str(source)] = "different run" if run_role is not None else str(display_run)
        for key in ("target_source", "foreign_source", "satellite_source"):
            source = report["evidence"][key]
            caption = source if caption_source is None else caption_source(source)
            report["evidence"][key] = _source_caption(source, names) if caption == source else caption
        _redact_reasons(report, names)
    return report


def render_json(report: dict) -> str:
    """Render a region report with deterministic keys and strict JSON numbers."""
    return json.dumps(report, sort_keys=True, allow_nan=False)


def _bounds_text(bounds):
    return "-".join(f"{value:.12g}" if value is not None else "unavailable" for value in bounds)


def render_text(report: dict) -> str:
    """Render the region outcome and its observations."""
    bounds = _bounds_text(report["bounds_ppm"])
    lines = [f'{report["signal"]} {report["run"]} {bounds} ppm: {report["status"].upper()}']
    if report["status"] == "pass":
        area = report["nominal_area"]
        value = f'{area["value"]:.8g}' if area["value"] is not None else "unavailable"
        lines.append(f'  Area: {value} {area["unit"]}')

    for flag in report["flags"]:
        lines.append(f'  {flag["check"]}: {flag["reason"]}')
        if flag["check"] != "bounds":
            continue
        bounds_observation = next(obs for obs in report["observations"] if obs["check"] == "bounds")
        for trial in bounds_observation["details"]:
            change = trial["relative_change"]
            change_text = f"{change:+.4%}" if change is not None else f'unavailable ({trial["reason"]})'
            lines.append(f'    {trial["move"]} {_bounds_text(trial["bounds_ppm"])} ppm: {change_text}')

    if report["gaps"]:
        lines.append("  Evidence gaps")
        for gap in report["gaps"]:
            lines.append(f'    {gap["check"]}: {gap["reason"]}')

    baseline = next(obs for obs in report["observations"] if obs["check"] == "baseline")
    flips = baseline["details"]["recovery"].get("anchor_flips", ())
    if flips:
        lines.append("  Spike anchor changes without the lock (observations only)")
        for trial in flips:
            for key, label in (("added_ppm", "would add"), ("removed_ppm", "would remove")):
                if trial[key]:
                    centers = ", ".join(f"{ppm:.6g}" for ppm in trial[key])
                    lines.append(f'    {trial["position_percent"]}%: {label} {centers} ppm')
    return "\n".join(lines)
