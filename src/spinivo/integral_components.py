"""Check assigned Lorentzian components and combine integral observations."""

from __future__ import annotations

from collections import deque
from collections.abc import Iterable
from dataclasses import dataclass, replace
from math import atan, inf, isfinite, nan, pi, ulp
from typing import Literal

import numpy as np

from .acquisition import _has_evidence
from .integral_checks import (
    PILOT, BaselineDetails, IntegralObservation, IntegralThresholds, RegionStability,
    _BASELINE_SENSITIVITY_FLAG, _BASELINE_SENSITIVITY_LIMIT, _materialize_noise_bounds, _region_thresholds,
    _relative_flags, _spike_anchor_lock_applied, _validate_noise_bounds, check_region_stability,
)
from .measurement import _half_height_crossing, measure_region
from .processing import Spectrum
from .readers.model import RawFID


_TARGET_AREA_EXCESS = "Measured area exceeds the declared in-window target area"


@dataclass(frozen=True)
class Line:
    """Absolute whole-line area in intensity*Hz and effective FWHM on the processed trace."""

    ppm: float
    area: float
    fwhm_hz: float

    def __post_init__(self):
        if not all(map(isfinite, (self.ppm, self.area, self.fwhm_hz))) or min(self.area, self.fwhm_hz) <= 0:
            raise ValueError("Line requires finite ppm, positive area and positive FWHM")


@dataclass(frozen=True)
class ComponentEvidence:
    target_lines: tuple[Line, ...] = ()
    target_source: str | None = None
    foreign_lines: tuple[Line, ...] = ()
    foreign_source: str | None = None
    satellite_convention: Literal["include", "exclude", "absent"] | None = None
    coupling_hz: float | None = None
    satellite_fraction: float | None = None
    satellite_source: str | None = None

    def __post_init__(self):
        if self.satellite_convention not in (None, "include", "exclude", "absent"):
            raise ValueError("Unknown satellite convention")
        if self.coupling_hz is not None and not 0 < self.coupling_hz < inf:
            raise ValueError("coupling_hz must be finite and positive")
        if self.satellite_fraction is not None and not 0 <= self.satellite_fraction <= 0.5:
            raise ValueError("satellite_fraction must be between zero and one half")


@dataclass(frozen=True)
class SatelliteBand:
    ppm: float
    fwhm_hz: float
    captured: float
    status: str


@dataclass(frozen=True)
class ComponentObservation:
    check: str
    value: float | None
    limit: float
    threshold_version: str
    flags: tuple[str, ...] = ()
    gaps: tuple[str, ...] = ()
    bands: tuple[SatelliteBand, ...] = ()
    unit: str = "fraction"

    @property
    def status(self) -> str:
        return _status(self.flags, self.gaps)

    @property
    def reason(self) -> str:
        return ". ".join((*self.flags, *self.gaps)) or "Meets the pilot check"


@dataclass(frozen=True)
class RegionResult(RegionStability):
    """Region observations with the source of the processed spectrum."""

    evidence: ComponentEvidence
    neighbour: ComponentObservation
    capture: ComponentObservation
    satellites: ComponentObservation
    status: str
    flags: tuple[tuple[str, str], ...]
    gaps: tuple[tuple[str, str], ...]
    requested_thresholds: IntegralThresholds
    lock_spike_anchors: bool = False
    run: str | None = None

    @property
    def observations(self) -> tuple[IntegralObservation | ComponentObservation, ...]:
        return (self.area, self.baseline, self.bounds, self.phase, self.snr,
                self.neighbour, self.capture, self.satellites)


def _status(flags, gaps):
    if flags:
        return "flag"
    return "cannot be assessed" if gaps else "pass"


def _captured(center, width, bounds, scale):
    if not isfinite(center) or not 0 < width < inf:
        return nan
    low, high = bounds
    return (atan(2 * scale * (high - center) / width) - atan(2 * scale * (low - center) / width)) / pi


def _target_weights(lines):
    largest = max(line.area for line in lines)
    return [line.area / largest for line in lines]


def _target_gaps(evidence):
    values = (evidence.target_lines, _has_evidence(evidence.target_source))
    return tuple(f"Missing target {name}" for name, value in zip(("lines", "source"), values) if not value)


def _capture(evidence, scale, bounds, bounds_gap, thresholds):
    gaps = _target_gaps(evidence) + bounds_gap
    limit = thresholds.max_relative_change
    if gaps:
        return ComponentObservation("capture", None, limit, thresholds.version, gaps=gaps)
    lines = evidence.target_lines
    fractions = [_captured(line.ppm, line.fwhm_hz, bounds, scale) for line in lines]
    loss = 1 - float(np.average(fractions, weights=_target_weights(lines)))
    if not isfinite(loss):
        return ComponentObservation("capture", None, limit, thresholds.version, gaps=("Capture loss is nonfinite",))
    flags = ("Target capture loss exceeds the limit",) if loss > limit else ()
    return ComponentObservation("capture", loss, limit, thresholds.version, flags)


def _satellites(evidence, scale, bounds, bounds_gap, thresholds):
    limit = thresholds.max_relative_change
    convention = evidence.satellite_convention
    fraction = evidence.satellite_fraction
    gaps = tuple(reason for missing, reason in (
        (convention is None, "Missing satellite convention"),
        (not _has_evidence(evidence.satellite_source), "Missing satellite source"),
        (convention in ("include", "exclude") and evidence.coupling_hz is None, "Missing satellite coupling"),
        (convention == "absent" and fraction not in (None, 0), "Satellite fraction must be zero when satellites are absent"),
    ) if missing)
    if convention in ("include", "exclude"):
        gaps += _target_gaps(evidence) + bounds_gap
    fraction_gap = ("Missing satellite fraction",) if convention in ("include", "exclude") and fraction is None else ()
    if gaps or convention == "absent":
        return ComponentObservation("satellites", None if gaps else 0.0, limit, thresholds.version,
                                    gaps=gaps + fraction_gap)

    lines = evidence.target_lines
    offset = evidence.coupling_hz / (2 * scale)
    low, high = bounds
    bands, errors = [], []
    asymmetric = False
    for line in lines:
        pair = []
        for ppm in (line.ppm - offset, line.ppm + offset):
            captured = _captured(ppm, line.fwhm_hz, bounds, scale)
            status = "inside" if captured >= 0.95 else "outside" if captured <= 0.05 else "clipped"
            pair.append(SatelliteBand(ppm, line.fwhm_hz, captured, status))
        bands.extend(pair)
        errors.append(sum(1 - band.captured if convention == "include" else band.captured for band in pair))
        left, right = pair
        one_centre_inside = (low <= left.ppm <= high) != (low <= right.ppm <= high)
        # Keep flagging the bisected-edge case, where both centres lie within the bounds.
        if one_centre_inside or left.status != right.status:
            asymmetric = True
    if fraction_gap:
        return ComponentObservation("satellites", None, limit, thresholds.version, gaps=fraction_gap, bands=tuple(bands))
    error = fraction * float(np.average(errors, weights=_target_weights(lines)))
    if not isfinite(error):
        return ComponentObservation("satellites", None, limit, thresholds.version,
                                    gaps=("Satellite area error is nonfinite",))
    flags = ("Satellite area error exceeds the limit",) if error > limit else ()
    if fraction > 0 and asymmetric:
        flags += ("satellite_asymmetric",)
    return ComponentObservation("satellites", error, limit, thresholds.version, flags, bands=tuple(bands))


def _resolved_peak(real, index, cutoff):
    # The rubric screens resolved maxima, so noise ripples on assigned wings must not count.
    # Require prominence on both flanks.
    height = real[index]
    for flank in (real[index - 1::-1], real[index + 1:]):
        for point in flank:
            if point < height - cutoff:
                break
            if point > height:
                return False
        else:
            return False
    return True


def _match_maximum(candidates, matched, start):
    # Follow competing assignments until a free maximum can extend the matching.
    pending = deque([start])
    previous = {start: (None, None)}
    while pending:
        line = pending.popleft()
        for peak in candidates[line]:
            owner = matched.get(peak)
            if owner is None:
                while line is not None:
                    matched[peak] = line
                    line, peak = previous[line]
                return
            if owner not in previous:
                previous[owner] = (line, peak)
                pending.append(owner)


def _group_nearby_lines(lines, scale):
    groups = []
    first_ppm = previous_ppm = upper_ppm = -inf
    for line in sorted(lines, key=lambda line: (line.ppm, line.fwhm_hz)):
        radius = line.fwhm_hz / scale
        # A group claims one maximum. Keep each pair of centres within both matching radii.
        if line.ppm != previous_ppm and line.ppm >= min(upper_ppm, first_ppm + radius):
            groups.append([])
            first_ppm, upper_ppm = line.ppm, inf
        previous_ppm = line.ppm
        upper_ppm = min(upper_ppm, line.ppm + radius)
        groups[-1].append(line)
    return groups


def _maximum_candidates(peak_ppm, groups, scale):
    candidates = []
    for group in groups:
        nearest = np.full(peak_ppm.shape, inf)
        for line in group:
            distances = abs(peak_ppm - line.ppm) * scale
            np.minimum(nearest, np.where(distances <= line.fwhm_hz, distances, inf), out=nearest)
        nearby = np.flatnonzero(np.isfinite(nearest))
        candidates.append(nearby[np.argsort(nearest[nearby], kind="stable")])
    return candidates


def _match_candidates(candidates, *, reserved=0, distances=()):
    matched = {}
    # Match reserved assignments first, starting with the most constrained in each set.
    for line in sorted(range(len(candidates)),
                       key=lambda i: (i >= reserved, len(candidates[i]), distances[i] if distances else 0)):
        _match_maximum(candidates, matched, line)
    return matched


def _matched_maxima(peak_ppm, assigned, scale, *, target_lines=()):
    groups = _group_nearby_lines(target_lines, scale)
    groups.extend((line,) for line in assigned)
    groups.sort(key=lambda group: (group[0].ppm, group[0].fwhm_hz))
    return set(_match_candidates(_maximum_candidates(peak_ppm, groups, scale)))


def _maxima(real, cutoff):
    middle = real[1:-1]
    return np.flatnonzero((middle > cutoff) & (middle > real[:-2]) & (middle >= real[2:])) + 1


def _target_group_height(group, scale):
    heights = [(2 / pi) * line.area / line.fwhm_hz for line in group]
    centres = [(line.ppm - group[0].ppm) * scale for line in group]
    if centres[-1] == 0:
        return sum(heights)
    # The wings decrease outside the group span, which is within two of its narrowest linewidths.
    hz = np.linspace(0, centres[-1], 257)
    profile = np.zeros_like(hz)
    for line, centre, height in zip(group, centres, heights):
        profile += height / (1 + (2 * (hz - centre) / line.fwhm_hz)**2)
    return float(profile.max())


def _target_peak_gaps(spectrum, lines, assigned, cutoff):
    scale = spectrum.observe_frequency_mhz
    groups = _group_nearby_lines(lines, scale)
    real = spectrum.data.real
    peaks = _maxima(real, cutoff)
    ppm = spectrum.ppm[peaks]
    # Reserve maxima for foreign lines and satellite bands. The matcher can move
    # these assignments to alternative maxima to make room for a target.
    candidates = _maximum_candidates(ppm, [(line,) for line in assigned], scale)
    reserved = len(candidates)
    target_candidates = [[i for i in nearby if _resolved_peak(real, peaks[i], cutoff)]
                         for nearby in _maximum_candidates(ppm, groups, scale)]
    # Between equally constrained targets, let the closer group claim a shared maximum first.
    distances = [0] * reserved + [
        min(abs(ppm[nearby[0]] - line.ppm) for line in group) if nearby else inf
        for group, nearby in zip(groups, target_candidates)
    ]
    candidates.extend(target_candidates)
    matched = set(_match_candidates(candidates, reserved=reserved, distances=distances).values())
    return tuple(f"Missing expected target peak at {group[0].ppm:.5f} ppm"
                 for i, group in enumerate(groups, reserved)
                 if i not in matched and _target_group_height(group, scale) > 3 * cutoff)


def _included_satellite_gaps(spectrum, evidence, satellites, cutoff):
    if cutoff is None:
        return ("Satellite presence cannot be checked without noise evidence",)
    if satellites.value is None:
        return ()
    # Apply the presence check only well above the peak threshold, using the declared Lorentzian height.
    bands = satellites.bands
    required = []
    for line, left, right in zip(evidence.target_lines, bands[::2], bands[1::2]):
        height = (2 * evidence.satellite_fraction / pi) * line.area / line.fwhm_hz
        if height > 3 * cutoff:
            required.extend((left, right))
    if not required:
        return ()

    real, scale = spectrum.data.real, spectrum.observe_frequency_mhz
    peaks = _maxima(real, cutoff)
    ppm = spectrum.ppm[peaks]
    claimed = _matched_maxima(ppm, evidence.foreign_lines, scale, target_lines=evidence.target_lines)
    groups = _group_nearby_lines(required, scale)
    candidates = [[i for i in nearby if i not in claimed and _resolved_peak(real, peaks[i], cutoff)]
                  for nearby in _maximum_candidates(ppm, groups, scale)]
    matched = set(_match_candidates(candidates).values())
    return tuple(f"Missing expected satellite peak at {band.ppm:.5f} ppm"
                 for i, group in enumerate(groups) if i not in matched for band in group)


def _outside_tail_gaps(spectrum, bounds, noise_bounds, assigned, thresholds, area_limit, *, broad, target_lines=()):
    stride = spectrum.transformed_points // spectrum.acquired_points
    sigma = 16 * stride
    radius = 3 * sigma if broad else 4 * stride
    if radius == 0 or 2 * radius + 1 >= spectrum.transformed_points:
        return ("Outside tail screen cannot run: smoothing kernel does not fit the spectrum",)
    if broad:
        offsets = np.arange(-radius, radius + 1) / sigma
        kernel = np.exp(-0.5 * offsets**2)
    else:
        kernel = np.ones(2 * radius + 1)
    kernel /= kernel.sum()
    real = np.convolve(spectrum.data.real, kernel, mode="valid")
    ppm, hz = spectrum.ppm[radius:-radius], spectrum.hz[radius:-radius]
    noise_low, noise_high = sorted(noise_bounds)
    quiet = real[(noise_low <= ppm) & (ppm <= noise_high)]
    if quiet.size < 2:
        return ("Outside tail screen cannot run: too few smoothed noise points",)
    cutoff = thresholds.unexpected_peak_sd * np.std(quiet, ddof=1)
    peaks = _maxima(real, cutoff)
    scale = spectrum.observe_frequency_mhz
    matched = _matched_maxima(ppm[peaks], assigned, scale, target_lines=target_lines)
    min_width = (hz[0] - hz[1]) * 2 * radius
    gaps = []
    for i, index in enumerate(peaks):
        if i in matched or bounds[0] <= ppm[index] <= bounds[1] or not _resolved_peak(real, index, cutoff):
            continue
        height = real[index]
        low = _half_height_crossing(hz[index:], real[index:], height / 2)
        high = _half_height_crossing(hz[index::-1], real[index::-1], height / 2)
        truncated = low is None or high is None
        toward_window = high if ppm[index] < bounds[0] else low
        if toward_window is None:
            # With no crossing toward the window, use the peak height as the tail bound.
            estimated_area = height * (bounds[1] - bounds[0]) * scale
        else:
            # Use the observed flank facing the window to estimate the Lorentzian tail.
            width = 2 * abs(toward_window - hz[index]) if truncated else high - low
            if width <= min_width:
                continue
            estimated_area = pi / 2 * height * width * _captured(ppm[index], width, bounds, scale)
        if estimated_area > area_limit:
            reason = f"Potential material tail from unexpected peak at {ppm[index]:.5f} ppm"
            gaps.append(reason + (" (half-height crossing outside the smoothed grid)" if truncated else ""))
    return tuple(gaps)


def _peak_cutoff(spectrum, bounds, noise_bounds, thresholds, declared_signal_bounds):
    noise_bounds, reason = _validate_noise_bounds(noise_bounds)
    if reason:
        return None, reason
    measured = measure_region(spectrum, "integral region", bounds, noise_bounds,
                              declared_signal_bounds=declared_signal_bounds)
    noise = measured.noise_sd
    if noise is None or not isfinite(noise):
        return None, measured.noise_sd_reason or "Noise SD is nonfinite"
    return thresholds.unexpected_peak_sd * noise, None


def _unexpected_peaks(spectrum, bounds, noise_bounds, assigned, thresholds, cutoff, area_limit, *, target_lines):
    real = spectrum.data.real
    peaks = _maxima(real, cutoff)
    peak_ppm = spectrum.ppm[peaks]
    # Match before testing prominence, including centres outside the bounds whose tails enter the window.
    matched = _matched_maxima(peak_ppm, assigned, spectrum.observe_frequency_mhz, target_lines=target_lines)
    inside = np.flatnonzero((bounds[0] <= peak_ppm) & (peak_ppm <= bounds[1]))
    gaps = tuple(f"Unexpected peak at {peak_ppm[i]:.5f} ppm" for i in inside
                 if i not in matched and _resolved_peak(real, peaks[i], cutoff))
    # The additional screens qualify otherwise usable areas with declared foreign evidence.
    if area_limit is None:
        return gaps
    inverted = -real
    for index in _maxima(inverted, cutoff):
        ppm = spectrum.ppm[index]
        # A negative line is inconsistent with the positive component assignments.
        if bounds[0] <= ppm <= bounds[1] and _resolved_peak(inverted, index, cutoff):
            gaps += (f"Unexpected negative peak at {ppm:.5f} ppm",)
    # Keep the short average for narrower peaks. Try wider smoothing for broad peaks split by noise.
    for broad in (False, True):
        tails = _outside_tail_gaps(spectrum, bounds, noise_bounds, assigned, thresholds, area_limit,
                                   broad=broad, target_lines=target_lines)
        if tails:
            return gaps + tails
    return gaps


def _neighbour(spectrum, stability, evidence, bands, noise_bounds, thresholds, cutoff, noise_reason):
    bounds, area = stability.bounds_ppm, stability.nominal_area
    limit = thresholds.max_relative_change
    gaps, flags, q, area_limit = [], (), None, None
    if not _has_evidence(evidence.foreign_source):
        gaps.append("Missing foreign source")
    if stability.area.status != "pass":
        gaps.append(stability.area.reason)
    if not gaps:
        scale = spectrum.observe_frequency_mhz
        area_limit = abs(area) * limit
        q = sum(line.area * _captured(line.ppm, line.fwhm_hz, bounds, scale)
                for line in evidence.foreign_lines) / abs(area)
        if q > limit:
            flags = ("Foreign area fraction exceeds the limit",)
    if noise_reason:
        gaps.append(noise_reason)
    else:
        gaps.extend(_unexpected_peaks(spectrum, bounds, noise_bounds, (*evidence.foreign_lines, *bands), thresholds,
                                      cutoff, area_limit, target_lines=evidence.target_lines))
    return ComponentObservation("neighbour", q, limit, thresholds.version, flags, tuple(gaps))


def _stability_causes(observation):
    if observation.status != "flag":
        return (), (observation.reason,) if observation.status == "cannot be assessed" else ()
    details = observation.details
    sensitivity = _BASELINE_SENSITIVITY_FLAG if isinstance(details, BaselineDetails) and details.recovery.flag else None
    flags = _relative_flags(observation.value, observation.limit, sensitivity)
    if not flags:
        return (observation.reason,), ()  # S/N uses its own check.
    reason = observation.reason.removeprefix(". ".join(flags)).removeprefix(". ")
    return flags, (reason,) if reason else ()


def _target_area_excess(stability, evidence, neighbour, capture, satellites):
    if len(evidence.target_lines) != 1 or evidence.foreign_lines or evidence.satellite_convention != "absent":
        return None
    checks = (stability.area, capture, neighbour, stability.phase, stability.snr, satellites)
    if any(check.status != "pass" for check in checks):
        return None
    expected_area = evidence.target_lines[0].area * (1 - capture.value)
    if not 0 < expected_area < inf:
        return None
    excess = stability.nominal_area / expected_area - 1
    limit = _BASELINE_SENSITIVITY_LIMIT
    if excess > limit:
        return f"{_TARGET_AREA_EXCESS} by {excess:.4%} (limit {limit:.1%})"
    return None


def check_region(spectrum: Spectrum, bounds: tuple[float, float], evidence: ComponentEvidence, *,
                 raw: RawFID | None = None, noise_bounds_ppm: Iterable[float] | None = None,
                 thresholds: IntegralThresholds = PILOT,
                 declared_signal_bounds: tuple[tuple[float, float], ...] | None = None) -> RegionResult:
    """Check all eight observations and retain supported flags and evidence gaps."""
    noise_bounds_ppm = _materialize_noise_bounds(noise_bounds_ppm)
    stability = check_region_stability(spectrum, bounds, raw=raw, noise_bounds_ppm=noise_bounds_ppm,
                                       thresholds=thresholds, declared_signal_bounds=declared_signal_bounds)
    lock_spike_anchors = _spike_anchor_lock_applied(spectrum)
    bounds, scale = stability.bounds_ppm, spectrum.observe_frequency_mhz
    bounds_gap = (stability.area.reason,) if stability.nominal_area is None else ()
    capture = _capture(evidence, scale, bounds, bounds_gap, stability.thresholds)
    satellites = _satellites(evidence, scale, bounds, bounds_gap, stability.thresholds)
    cutoff, noise_reason = _peak_cutoff(spectrum, bounds, noise_bounds_ppm, stability.thresholds,
                                       declared_signal_bounds)
    if evidence.satellite_convention == "include" and evidence.satellite_fraction:
        if gaps := _included_satellite_gaps(spectrum, evidence, satellites, cutoff):
            satellites = replace(satellites, value=None, gaps=satellites.gaps + gaps)
    assigned_bands = () if evidence.satellite_fraction == 0 else satellites.bands
    if cutoff is not None and capture.value is not None:
        if gaps := _target_peak_gaps(spectrum, evidence.target_lines, (*evidence.foreign_lines, *assigned_bands), cutoff):
            capture = replace(capture, value=None, gaps=capture.gaps + gaps)
    neighbour = _neighbour(spectrum, stability, evidence, assigned_bands, noise_bounds_ppm, stability.thresholds,
                           cutoff, noise_reason)
    stability_observations = (stability.area, stability.baseline, stability.bounds, stability.phase, stability.snr)
    causes = [(obs.check, *_stability_causes(obs)) for obs in stability_observations]
    causes.extend((obs.check, obs.flags, obs.gaps) for obs in (neighbour, capture, satellites))
    flags = tuple((check, reason) for check, reasons, _ in causes for reason in reasons)
    gaps = tuple((check, reason) for check, _, reasons in causes for reason in reasons)
    if reason := _target_area_excess(stability, evidence, neighbour, capture, satellites):
        flags += (("baseline", reason),)
        baseline = stability.baseline
        if baseline.status != "pass":
            reason = f"{baseline.reason}. {reason}"
        stability = replace(stability, baseline=replace(baseline, status="flag", reason=reason))
    return RegionResult(**vars(stability), evidence=evidence, neighbour=neighbour, capture=capture,
                        satellites=satellites, status=_status(flags, gaps), flags=flags, gaps=gaps,
                        requested_thresholds=thresholds, lock_spike_anchors=lock_spike_anchors,
                        run=None if spectrum.source is None else str(spectrum.source))


def _pair_capture_loss(region):
    loss = region.capture.value
    convention = region.evidence.satellite_convention
    if convention is None or loss is None or not 0 <= loss <= 1:
        return None
    if convention in ("include", "exclude"):
        fraction, satellite_error = region.evidence.satellite_fraction, region.satellites.value
        if fraction is None or satellite_error is None or not 0 <= satellite_error <= 2 * fraction:
            return None
        parent_fraction = 1 - 2 * fraction
        if convention == "include":
            return parent_fraction * loss + satellite_error
        if parent_fraction == 0:
            return None
        # Excluded satellites add residual area relative to the intended parent-only response.
        return loss - satellite_error / parent_fraction
    return None if region.evidence.satellite_fraction else loss


def check_capture_pair(analyte: RegionResult, standard: RegionResult,
                       thresholds: IntegralThresholds = PILOT) -> ComponentObservation:
    """Check the relative analyte-to-standard response from the recorded target losses."""
    limit = thresholds.max_pair_capture_mismatch
    if analyte.lock_spike_anchors != standard.lock_spike_anchors:
        return ComponentObservation("capture_pair", None, limit, thresholds.version,
                                    gaps=("Analyte and standard use different spike anchor lock modes",))
    thresholds = _region_thresholds(thresholds, analyte.lock_spike_anchors)
    conventions = {analyte.evidence.satellite_convention, standard.evidence.satellite_convention}
    if conventions == {"include", "exclude"}:
        return ComponentObservation("capture_pair", None, limit, thresholds.version,
                                    gaps=("Analyte and standard use different satellite conventions",))
    analyte_loss, standard_loss = _pair_capture_loss(analyte), _pair_capture_loss(standard)
    gaps = []
    for side, region, loss in (("analyte", analyte, analyte_loss), ("standard", standard, standard_loss)):
        if loss is None or not isfinite(loss) or (side == "standard" and loss == 1):
            reason = f"Missing or unusable {side} capture"
            if (region.evidence.satellite_convention in ("include", "exclude")
                    and region.evidence.satellite_fraction is None):
                reason += ": missing satellite fraction"
            gaps.append(reason)
    if gaps:
        return ComponentObservation("capture_pair", None, limit, thresholds.version, gaps=tuple(gaps))
    standard_capture = 1 - standard_loss
    difference = abs(analyte_loss - standard_loss)
    loss_limit = limit * standard_capture
    # Roundoff comes from the losses. Cap its allowance when almost no standard area is captured.
    tolerance = min(2 * ulp(max(abs(analyte_loss), abs(standard_loss))), loss_limit * 1e-7)
    exceeds = difference > loss_limit + tolerance
    flags = ("Pair capture mismatch exceeds the limit",) if exceeds else ()
    return ComponentObservation("capture_pair", difference / standard_capture, limit, thresholds.version, flags)
