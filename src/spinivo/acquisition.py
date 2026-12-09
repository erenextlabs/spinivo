"""Assess qNMR acquisition settings and measured signal quality."""

from collections.abc import Iterable
from dataclasses import InitVar, dataclass, replace
from math import cos, exp, expm1, isclose, isfinite, radians, sin
from numbers import Integral, Real
from re import sub

import numpy as np

from .readers.model import RawFID


_MISSING_TEXT = frozenset(("", "unknown", "not known", "not found", "not available", "not recorded", "not documented",
                           "not supplied", "not measured", "not specified", "not applicable", "missing", "unspecified",
                           "unavailable", "na", "n a", "none", "null", "nan", "tbd", "undetermined", "nf", "n f",
                           "not given", "not provided", "not reported", "not stated", "no data", "no record", "tba",
                           "not determined", "nd", "n d"))
_MISSING_EVIDENCE_TEXT = _MISSING_TEXT | frozenset(("nil", "pending", "tbc"))
_SPREADSHEET_ERRORS = frozenset(("#ref!", "#n/a", "#name?", "#value!", "#div/0!", "#num!", "#null!", "#spill!",
                                "#calc!", "#field!", "#blocked!", "#connect!", "#busy!", "#unknown!", "#getting_data"))


def _missing(value):
    """Treat null, blank and common placeholder text as missing."""
    return value is None or (isinstance(value, str)
                             and sub(r"[\W_]+", " ", value.casefold()).strip() in _MISSING_TEXT)


def _missing_evidence(value):
    """Treat evidence placeholders and spreadsheet errors as missing."""
    if not isinstance(value, str):
        return value is None
    text = value.casefold().strip()
    words = sub(r"[\W_]+", " ", text).strip()
    prefix, _, word = words.rpartition(" ")
    return (text in _SPREADSHEET_ERRORS or words in _MISSING_EVIDENCE_TEXT
            or words.replace(" ", "") in _MISSING_EVIDENCE_TEXT
            or (prefix in ("not yet", "yet to be", "to be") and word.isalpha()))


def _has_evidence(value):
    return isinstance(value, str) and not _missing_evidence(value)


def _finite_number(value):
    try:
        return isinstance(value, Real) and not isinstance(value, bool) and isfinite(value)
    except OverflowError:
        return False


def _is_scan_number(value):
    return (isinstance(value, (int, float, np.integer, np.floating))
            and not isinstance(value, (bool, np.timedelta64)))


@dataclass(frozen=True)
class ThresholdProfile:
    """Pilot proposals for the acquisition checks."""

    max_recovery_loss: float = 0.01
    min_snr: float = 150.0
    min_points_per_fwhm: float = 5.0
    min_noise_points: int = 32

    def __post_init__(self):
        if not _finite_number(self.max_recovery_loss) or not 0 <= self.max_recovery_loss <= 1:
            raise ValueError("max_recovery_loss must be a finite fraction between 0 and 1")
        for field in ("min_snr", "min_points_per_fwhm"):
            value = getattr(self, field)
            if not _finite_number(value) or value <= 0:
                raise ValueError(f"{field} must be finite and positive")
        if type(self.min_noise_points) is not int or self.min_noise_points <= 0:
            raise ValueError("min_noise_points must be a positive integer")


PILOT_THRESHOLDS = ThresholdProfile()


@dataclass(frozen=True)
class RecoveryEvidence:
    """Applicable pulse calibration with its traceable source and optional extra recovery for one run."""

    calibrated_flip_angle_deg: float | None = None
    calibrated_90_us: float | None = None
    calibration_source: str | None = None
    extra_recovery_s: float | None = 0.0
    extra_recovery_source: str | None = None


@dataclass(frozen=True)
class SignalMeasurement:
    """Qualified height, sample noise SD, noise window and linewidth."""

    height: float | None = None
    noise_sd: float | None = None
    fwhm_hz: float | None = None
    source: str = "signal measurement"
    noise_bounds_ppm: tuple[float, float] | None = None
    transformed_points: int | None = None
    fwhm_reason: str | None = None
    reference_shift_ppm: float = 0.0
    noise_sd_reason: str | None = None
    height_reason: str | None = None
    retained_points: int | None = None  # After digital filter correction, when samples were discarded.


@dataclass(frozen=True)
class SignalEvidence:
    name: str | None
    t1_s: float | None = None
    t1_source: str | None = None
    measurement: SignalMeasurement = SignalMeasurement()


@dataclass(frozen=True)
class CheckInput:
    name: str
    value: float | int | str | tuple[float, float] | None
    source: str


@dataclass(frozen=True)
class CheckResult:
    run: str
    signal: str | None
    check: str
    status: str
    value: float | None
    limit: float
    unit: str
    reason: str
    inputs: tuple[CheckInput, ...]
    display_reason: InitVar[str | None] = None

    def __post_init__(self, display_reason):
        # Keep the printable override out of equality and local dataclass serialization.
        if display_reason is not None:
            object.__setattr__(self, "display_reason", display_reason)


@dataclass(frozen=True)
class PairAcquisitionResults:
    sample: tuple[CheckResult, ...]
    calibrant: tuple[CheckResult, ...]


_PULSE_PROGRAMS = frozenset(("zg", "zg30", "zgig", "zgig30", "single_pulse", "single_pulse_dec"))


def _raw_input(raw, name):
    return CheckInput(name, getattr(raw, name), raw.source_fields.get(name, f"RawFID.{name}"))


def _reader_rejected(item):
    # Readers retain a diagnostic when they omit a recorded invalid count.
    return isinstance(item.source, str) and item.source.startswith("invalid ")


def _positive_inputs(*inputs):
    for item in inputs:
        if item.value is None:
            return f"{item.name} is missing"
        if not _finite_number(item.value) or item.value <= 0:
            return f"{item.name} must be finite and positive"
    return None


def _spacing_hz(spectral_width_hz, points):
    try:
        spacing = float(spectral_width_hz) / float(points)
    except ArithmeticError:
        return None
    return spacing if isfinite(spacing) and spacing > 0 else None


def _result(raw, signal, check, limit, unit, inputs, *, value=None, reason=None, display_reason=None,
            limit_context=""):
    if value is None:
        status = "cannot be assessed"
    else:
        passed = value <= limit if check == "recovery" else value >= limit
        status = "pass" if passed else "flag"
        reason = "Meets the pilot limit" if passed else "Outside the pilot limit"
        reason += limit_context
    return CheckResult(str(raw.source), signal.name, check, status, value, limit, unit, reason, inputs, display_reason)


def check_recovery(raw: RawFID, signal: SignalEvidence, evidence: RecoveryEvidence = RecoveryEvidence(),
                   thresholds: ThresholdProfile = PILOT_THRESHOLDS) -> CheckResult:
    """Bound recovery loss for acquired scans in a pulse train starting at equilibrium."""
    program = _raw_input(raw, "pulse_program")
    d1 = _raw_input(raw, "relaxation_delay_s")
    aq = _raw_input(raw, "acquisition_time_s")
    width = _raw_input(raw, "pulse_width_us")
    t1 = CheckInput("t1_s", signal.t1_s, signal.t1_source)
    extra = evidence.extra_recovery_s
    extra_source = "default" if _finite_number(extra) and extra == 0 else "missing"
    if extra is not None and _has_evidence(evidence.extra_recovery_source):
        extra_source = evidence.extra_recovery_source
    acquired = _raw_input(raw, "scans")
    count = acquired.value
    if count is None:
        invalid_count = _reader_rejected(acquired)
    elif not _is_scan_number(count):
        invalid_count = True
        acquired = replace(acquired, value=None)
    else:
        invalid_count = not _finite_number(count) or count <= 0 or count % 1 != 0
    dummy_scans = _raw_input(raw, "dummy_scans")
    dummy = dummy_scans.value
    invalid_dummy = (_reader_rejected(dummy_scans) if dummy is None else
                     not _is_scan_number(dummy) or not _finite_number(dummy) or dummy < 0 or dummy % 1 != 0)
    inputs = (program, d1, aq, width, t1, CheckInput("extra_recovery_s", extra, extra_source), acquired, dummy_scans)
    angle = evidence.calibrated_flip_angle_deg
    cal90 = CheckInput("calibrated_90_us", evidence.calibrated_90_us, evidence.calibration_source)
    angle_input = CheckInput("calibrated_flip_angle_deg", angle, evidence.calibration_source)
    inputs += (angle_input,) if angle is not None else (cal90,)
    timing = (d1, aq, width, t1) if angle is None or width.value is not None else (d1, aq, t1)
    reason = _positive_inputs(*timing)
    if reason is None and invalid_count:
        reason = "scans must be a positive whole count"
    if reason is None and invalid_dummy:
        reason = "dummy_scans must be a nonnegative whole count"
    if reason is None and cal90.value is not None and not _finite_number(cal90.value):
        reason = "calibrated_90_us must be finite"
    display_reason = None
    if reason is None and not _has_evidence(signal.t1_source):
        reason = "t1_source is missing"
    if program.value is None or not str(program.value).strip():
        reason = "pulse_program is missing, so the excitation scheme is unknown"
    elif program.value not in _PULSE_PROGRAMS:
        reason = f"pulse_program {program.value!r} is not a supported 1D pulse-acquire program"
        display_reason = "Pulse program is unsupported for 1D pulse-acquire recovery"
    elif not reason:
        if not _finite_number(extra) or extra < 0:
            reason = "extra_recovery_s must be finite and nonnegative"
        elif extra > 0 and not _has_evidence(evidence.extra_recovery_source):
            reason = "extra_recovery_source is missing"
        elif angle is None:
            reason = _positive_inputs(cal90)
            if reason is None:
                if raw.vendor == "bruker" and program.value in ("zg30", "zgig30"):
                    width = CheckInput("effective_pulse_width_us", width.value * 0.33,
                                       "Bruker zg30/zgig30 pulse program: p1*0.33")
                    inputs += (width,)
                angle = 90 * (width.value / cal90.value)
                inputs += (CheckInput("calibrated_flip_angle_deg", angle,
                                      f"90 * {width.name} / calibrated_90_us"),)
            elif cal90.value is None:
                reason = "calibrated_flip_angle_deg or calibrated_90_us is required"
        if reason is None and not _has_evidence(evidence.calibration_source):
            reason = "calibration_source is missing"
        if reason is None and (not _finite_number(angle) or not 0 < angle < 180):
            reason = "calibrated_flip_angle_deg must be in (0, 180) for transverse signal"

    loss = None
    limit_context = " for the steady-state bound"
    if reason is None:
        tr = float(d1.value) + float(aq.value) + float(extra)
        inputs += (CheckInput("tr_s", tr, "relaxation_delay_s + acquisition_time_s + extra_recovery_s"),)
        try:
            scaled_tr = tr / float(t1.value)
            finite_ratio = isfinite(scaled_tr)
        except ArithmeticError:
            finite_ratio = False
        if not finite_ratio:
            reason = "tr_s / t1_s must be finite to evaluate recovery"
        else:
            # Evaluate 1 - R without subtracting two nearly equal responses.
            decay = exp(-scaled_tr)
            angle_rad = radians(angle)
            saturation = decay * (2 * sin(angle_rad / 2) ** 2)
            denominator = saturation - expm1(-scaled_tr)
            if denominator > 0:
                loss = saturation / denominator
                if angle > 90:
                    # Odd numbers of preceding pulses give the largest losses.
                    preceding = int(dummy) if dummy is not None else 0
                    if not (dummy is not None and isinstance(count, Integral) and count == 1):
                        preceding += 1 - preceding % 2
                    loss *= 1 - (decay * cos(angle_rad)) ** preceding
                    limit_context = " for the acquired-scan bound"
            else:
                reason = "calibrated_flip_angle_deg and tr_s / t1_s are too small to evaluate"
    return _result(raw, signal, "recovery", thresholds.max_recovery_loss, "fraction", inputs,
                   value=loss, reason=reason, display_reason=display_reason, limit_context=limit_context)


def check_snr(raw: RawFID, signal: SignalEvidence, thresholds: ThresholdProfile = PILOT_THRESHOLDS) -> CheckResult:
    """Assess peak height relative to noise measured on the acquired grid."""
    m = signal.measurement
    height = CheckInput("height", m.height, m.source)
    noise = CheckInput("noise_sd", m.noise_sd, m.source)
    bounds = m.noise_bounds_ppm
    observe = _raw_input(raw, "observe_frequency_mhz")
    sw, points = _raw_input(raw, "spectral_width_hz"), _raw_input(raw, "complex_points")
    carrier = _raw_input(raw, "carrier_ppm")
    shift = CheckInput("reference_shift_ppm", m.reference_shift_ppm, "signal measurement reference")
    inputs = (height, noise, CheckInput("noise_bounds_ppm", bounds, m.source), observe, sw, points, carrier, shift)
    reason = _positive_inputs(height, noise, observe, sw, points)
    if reason == "height is missing" and m.height_reason:
        reason = m.height_reason
    elif reason == "noise_sd is missing" and m.noise_sd_reason:
        reason = m.noise_sd_reason
    if reason is None and not isinstance(points.value, Integral):
        reason = "complex_points must be a positive integer"
    if reason is None and (not isinstance(bounds, tuple) or len(bounds) != 2
                           or not all(map(_finite_number, bounds)) or bounds[0] == bounds[1]):
        reason = "noise_bounds_ppm requires two distinct finite values"
    for item in (carrier, shift):
        if reason is None and not _finite_number(item.value):
            reason = f"{item.name} must be finite"
    acquired_points = int(points.value) if reason is None else None
    spacing = _spacing_hz(sw.value, acquired_points) if reason is None else None
    if reason is None and spacing is None:
        reason = "Acquired point spacing must be finite and positive"
    if reason is None:
        reference = float(carrier.value) + float(shift.value)
        width, frequency = float(sw.value), float(observe.value)
        # Match process(): the acquired FFT axis descends from bin N // 2.
        first_bin = acquired_points // 2
        last_bin = first_bin - (acquired_points - 1)
        grid_high = reference + (first_bin / acquired_points * width) / frequency
        grid_low = reference + (last_bin / acquired_points * width) / frequency
        window = abs(float(bounds[1]) - float(bounds[0])) * frequency
        count = window / spacing
        inputs += (CheckInput("window_hz", window, "noise_bounds_ppm and observe_frequency_mhz"),
                   CheckInput("noise_points", count, "window_hz / (spectral_width_hz / complex_points)"))
        minimum = thresholds.min_noise_points
        if window > sw.value:
            reason = "noise_bounds_ppm window_hz exceeds spectral_width_hz"
        elif not isfinite(grid_low) or not isfinite(grid_high):
            reason = "Cannot determine finite spectral band from acquisition metadata"
        elif min(bounds) < grid_low or max(bounds) > grid_high:
            reason = "noise_bounds_ppm window reaches outside the spectral band"
        elif count < minimum and not isclose(count, minimum, rel_tol=1e-9):  # ppm endpoint roundoff
            reason = f"noise_points must be at least {minimum} acquired points"
    value = None
    if reason is None:
        try:
            value = float(height.value) / float(noise.value)
        except ArithmeticError:
            value = None
        if value is None or not isfinite(value):
            value, reason = None, "S/N must be finite"
    return _result(raw, signal, "snr", thresholds.min_snr, "ratio", inputs, value=value, reason=reason)


def check_resolution(raw: RawFID, signal: SignalEvidence,
                     thresholds: ThresholdProfile = PILOT_THRESHOLDS) -> CheckResult:
    """Assess points across an isolated line's zero-broadening FWHM."""
    sw = _raw_input(raw, "spectral_width_hz")
    points = _raw_input(raw, "complex_points")
    m = signal.measurement
    fwhm = CheckInput("fwhm_hz", m.fwhm_hz, m.source)
    inputs = (sw, points, fwhm)
    reason = _positive_inputs(*inputs)
    if reason is None and not isinstance(points.value, Integral):
        reason = "complex_points must be a positive integer"
    transformed = CheckInput("transformed_points", m.transformed_points, m.source)
    if reason is None and transformed.value is not None:
        reason = _positive_inputs(transformed)
        if reason is None and not isinstance(transformed.value, Integral):
            reason = "transformed_points must be a positive integer"
    usable = points
    if m.retained_points is not None:
        usable = CheckInput("retained_points", m.retained_points, "complex_points minus digital filter tail trim")
        inputs += (usable,)
        if reason is None:
            reason = _positive_inputs(usable)
            if reason is None and (not isinstance(usable.value, Integral) or usable.value > points.value):
                reason = "retained_points must be a positive integer no greater than complex_points"
    spacing = _spacing_hz(sw.value, int(usable.value)) if reason is None else None
    if reason is None and spacing is None:
        reason = "Acquired point spacing must be finite and positive"
    value = display_reason = None
    if reason is None:
        inputs += (CheckInput("spacing_hz", spacing, f"spectral_width_hz / {usable.name}"),)
        if transformed.value is not None and transformed.value > usable.value:
            inputs += (transformed,
                       CheckInput("transformed_spacing_hz", sw.value / transformed.value,
                                  "spectral_width_hz / transformed_points"))
        value = float(fwhm.value) / spacing
        if not isfinite(value):
            value, reason = None, "Points per FWHM must be finite"
    elif reason == "fwhm_hz is missing" and m.fwhm_reason:
        display_reason = reason
        reason += f": {m.fwhm_reason}"
    return _result(raw, signal, "resolution", thresholds.min_points_per_fwhm, "points / FWHM", inputs,
                   value=value, reason=reason, display_reason=display_reason)


def check_acquisition(raw: RawFID, signals: Iterable[SignalEvidence],
                      evidence: RecoveryEvidence = RecoveryEvidence(),
                      thresholds: ThresholdProfile = PILOT_THRESHOLDS) -> tuple[CheckResult, ...]:
    """Return all three independent checks for each supplied signal."""
    return tuple(result for signal in signals for result in (
        check_recovery(raw, signal, evidence, thresholds),
        check_snr(raw, signal, thresholds),
        check_resolution(raw, signal, thresholds),
    ))


def check_acquisition_pair(sample: RawFID, sample_signals: Iterable[SignalEvidence],
                           calibrant: RawFID, calibrant_signals: Iterable[SignalEvidence], *,
                           sample_evidence: RecoveryEvidence = RecoveryEvidence(),
                           calibrant_evidence: RecoveryEvidence = RecoveryEvidence(),
                           thresholds: ThresholdProfile = PILOT_THRESHOLDS) -> PairAcquisitionResults:
    """Assess sample and calibrant using their own measurements and evidence."""
    return PairAcquisitionResults(
        check_acquisition(sample, sample_signals, sample_evidence, thresholds),
        check_acquisition(calibrant, calibrant_signals, calibrant_evidence, thresholds),
    )
