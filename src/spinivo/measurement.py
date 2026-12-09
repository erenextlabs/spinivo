"""Measure declared signal and noise regions on a processed spectrum."""

from dataclasses import dataclass
from math import sqrt, ulp

import numpy as np

from .acquisition import SignalMeasurement, _finite_number
from .processing import BaselineRegion, Spectrum, integrate


@dataclass(frozen=True)
class RegionMeasurement:
    """Area, peak and noise on the processed grid, with acquired-grid noise for S/N."""

    name: str
    signal_bounds_ppm: tuple[float, float]
    noise_bounds_ppm: tuple[float, float] | None
    area: float | None
    peak_ppm: float | None
    height: float | None
    noise_sd: float | None
    fwhm_hz: float | None
    source: str
    transformed_points: int
    area_reason: str | None = None
    peak_ppm_reason: str | None = None
    height_reason: str | None = None
    noise_sd_reason: str | None = None
    fwhm_reason: str | None = None
    area_unit: str = "intensity*Hz"
    peak_unit: str = "ppm"
    height_unit: str = "intensity"
    noise_sd_unit: str = "intensity"
    fwhm_unit: str = "Hz"
    baseline_region: BaselineRegion | None = None
    reference_shift_ppm: float = 0.0
    acquired_noise: tuple[float | None, str | None] | None = None
    retained_points: int | None = None

    def to_signal_measurement(self) -> SignalMeasurement:
        """Return the values and provenance used by the acquisition checks."""
        noise_sd, noise_reason = (self.acquired_noise if self.acquired_noise is not None
                                  else (self.noise_sd, self.noise_sd_reason))
        return SignalMeasurement(
            height=self.height, noise_sd=noise_sd, fwhm_hz=self.fwhm_hz, source=self.source,
            noise_bounds_ppm=self.noise_bounds_ppm, transformed_points=self.transformed_points,
            fwhm_reason=self.fwhm_reason, reference_shift_ppm=self.reference_shift_ppm,
            noise_sd_reason=noise_reason if self.noise_bounds_ppm is not None else None,
            height_reason=self.height_reason, retained_points=self.retained_points,
        )


def _noise_sd(ppm, real, signal_bounds, noise_bounds, *, declared_signal_bounds=(), acquired=False):
    if noise_bounds is None:
        return None, "Missing noise window"
    low, high = noise_bounds
    if not all(map(_finite_number, noise_bounds)):
        return None, "Noise bounds must be finite"
    invalid = "Declared signal bounds must be two finite numbers"
    try:
        declarations = tuple(tuple(span) for span in declared_signal_bounds)
    except TypeError:
        return None, invalid
    if any(len(span) != 2 or not all(map(_finite_number, span)) for span in declarations):
        return None, invalid
    if low < ppm[0] or high > ppm[-1]:
        grid = "computed spectral grid restricted to acquired FFT bins" if acquired else "computed spectral grid"
        return None, f"Noise window reaches outside the {grid}"
    signal_low, signal_high = signal_bounds
    if signal_low <= signal_high and signal_low <= high and low <= signal_high:
        return None, "Noise window overlaps the signal bounds"
    if any(other_low <= high and low <= other_high for other_low, other_high in map(sorted, declarations)):
        return None, "Noise window overlaps another declared signal's bounds"
    start = ppm.searchsorted(low)
    stop = ppm.searchsorted(high, side="right")
    if stop - start < 2:
        return None, "Noise window contains fewer than two spectrum points"
    window = real[start:stop]
    minimum, maximum = float(window.min()), float(window.max())
    sd = 0.0 if minimum == maximum else float(np.std(window, ddof=1))
    # A constant offset can leave a nonzero SD through rounding the mean.
    if sd <= 4 * ulp(max(abs(minimum), abs(maximum))):
        return None, "Noise window has no variation above roundoff"
    return sd, None


def _reciprocal_parabola(samples, level):
    # A Lorentzian's reciprocal is quadratic on the uniformly spaced grid.
    left, middle, right = map(float, samples)
    if min(left, middle, right) <= 0:
        return None
    left, middle, right = level / left, level / middle, level / right
    if not np.isfinite((left, middle, right)).all():
        return None
    return middle, (right - left) / 2, left / 2 + right / 2 - middle


def _half_height_crossing(hz, real, half_height):
    for index, value in enumerate(real[1:], start=1):
        if value <= half_height:
            before = real[index - 1]
            fraction = (before - half_height) / (before - value)
            if index >= 2 and value >= half_height / 2:
                fit = _reciprocal_parabola(real[index - 2:index + 1], half_height)
                if fit is not None:
                    reciprocal, slope, curvature = fit
                    if slope >= 0 and slope + 2 * curvature >= 0 and reciprocal < 1:
                        # Solve for the crossing on the increasing, bracketed branch.
                        delta = 1 - reciprocal
                        fraction = 2 * delta / (slope + sqrt(slope**2 + 4 * curvature * delta))
            return hz[index - 1] + fraction * (hz[index] - hz[index - 1])
    return None


def _fwhm(spectrum, start, stop, peak, bounds, peak_reason):
    if peak is None:
        return None, peak_reason
    if spectrum.settings.lb_hz > 0:
        return None, "FWHM requires lb_hz = 0"
    ppm, hz, real = spectrum.ppm[::-1], spectrum.hz[::-1], spectrum.data.real[::-1]
    half_height = real[peak] / 2
    if start < peak < stop - 1:
        fit = _reciprocal_parabola(real[peak - 1:peak + 2], real[peak])
        if fit is not None:
            reciprocal, slope, curvature = fit
            if curvature > 0 and abs(slope) <= curvature:
                vertex = reciprocal - (slope / curvature) * (slope / 4)
                if vertex > 0:
                    half_height /= vertex
    # Include the adjacent samples beyond the bounds to bracket crossings between grid points.
    left = slice(max(0, start - 1), peak + 1)
    right = slice(peak, stop + 1)
    low_crossing = _half_height_crossing(hz[left][::-1], real[left][::-1], half_height)
    high_crossing = _half_height_crossing(hz[right], real[right], half_height)
    low_hz, high_hz = np.interp(bounds, ppm, hz)
    if (low_crossing is None or high_crossing is None
            or low_crossing < low_hz or high_crossing > high_hz):
        return None, "Missing a half-height crossing inside the signal bounds"
    first = hz.searchsorted(low_crossing, side="right")
    last = hz.searchsorted(high_crossing)
    # Allow the shallow reversals seen in Nishizaki caffeine (up to ~18%).
    # A trough below 80% of a later sample marks a substantial rise on the flank.
    for flank in (real[first:peak + 1][::-1], real[peak:last]):
        if np.any(np.minimum.accumulate(flank) < 0.8 * flank):
            return None, "FWHM is ambiguous with a second maximum or shoulder above half height"
    return float(high_crossing - low_crossing), None


def measure_region(spectrum: Spectrum, name: str, signal_bounds_ppm: tuple[float, float],
                   noise_bounds_ppm: tuple[float, float] | None, *,
                   declared_signal_bounds: tuple[tuple[float, float], ...] | None = None) -> RegionMeasurement:
    """Measure a line and quiet noise window, using recorded regions when declarations are omitted."""
    low, high = sorted(signal_bounds_ppm)
    signal_bounds = (low, high)
    noise_bounds = None
    if noise_bounds_ppm is not None:
        noise_low, noise_high = sorted(noise_bounds_ppm)
        noise_bounds = (noise_low, noise_high)
    ppm, real = spectrum.ppm[::-1], spectrum.data.real[::-1]

    finite_bounds = all(map(_finite_number, signal_bounds))
    integral, area_reason = None, None
    if finite_bounds:
        try:
            integral = integrate(spectrum, signal_bounds)
        except ValueError as error:
            area_reason = str(error)
    else:
        area_reason = "Signal bounds must span a finite nonzero interval"
    area = integral.area if integral is not None else None

    start = ppm.searchsorted(low)
    stop = ppm.searchsorted(high, side="right")
    outside_grid = low < ppm[0] or high > ppm[-1]
    peak, peak_ppm, height, peak_reason = None, None, None, None
    if outside_grid:
        peak_reason = "Signal window reaches outside the computed spectral grid"
    elif not finite_bounds or low >= high:
        peak_reason = "Signal bounds must span a finite nonzero interval"
    elif area_reason is not None:
        peak_reason = area_reason
    elif start == stop:
        peak_reason = "Signal window contains no spectrum points"
    else:
        window = real[start:stop]
        candidate = start + np.argmax(window)
        low_hz, high_hz = integral.bounds_hz
        if not real[candidate] > 0:
            peak_reason = "Signal window maximum must be positive"
        elif area < 0:
            peak_reason = "Signal window has negative signed area"
        elif -window.min() > real[candidate]:
            peak_reason = "Signal window has a dominant negative excursion"
        elif -window.min() >= 0.9 * real[candidate]:
            peak_reason = "Signal window has nearly balanced positive and negative lobes"
        # Require a mean signed intensity above 0.1% of the peak, allowing wide windows.
        elif not area / real[candidate] > 0.001 * (high_hz - low_hz):
            peak_reason = "Signal window needs a clearly positive signed area relative to its peak height and width"
        else:
            peak, peak_ppm, height = candidate, float(ppm[candidate]), float(real[candidate])

    baseline = spectrum.smooth_baseline_fit
    if declared_signal_bounds is None:
        regions = baseline.regions if baseline is not None else spectrum.linear_baseline_recoveries
        declared_signal_bounds = tuple(region.bounds_ppm for region in regions)
    noise_sd, noise_reason = _noise_sd(ppm, real, signal_bounds, noise_bounds,
                                       declared_signal_bounds=declared_signal_bounds)
    acquired_noise = None
    stride = spectrum.transformed_points // spectrum.acquired_points
    if stride > 1 and noise_reason is None:
        # Align the FFT centers so the acquired bins are selected for odd FID lengths too.
        offset = spectrum.transformed_points // 2 - spectrum.acquired_points // 2 * stride
        acquired_noise = _noise_sd(spectrum.ppm[offset::stride][::-1], spectrum.data.real[offset::stride][::-1],
                                   signal_bounds, noise_bounds, acquired=True)
    fwhm, fwhm_reason = _fwhm(spectrum, start, stop, peak, signal_bounds, peak_reason)
    diagnostic = None
    if baseline is not None:
        diagnostic = next((region for region in baseline.regions if region.bounds_ppm == signal_bounds), None)
    return RegionMeasurement(
        name=name, signal_bounds_ppm=signal_bounds, noise_bounds_ppm=noise_bounds,
        area=area, peak_ppm=peak_ppm, height=height, noise_sd=noise_sd, fwhm_hz=fwhm,
        source=f"{spectrum.source}: processed spectrum ({name})", transformed_points=spectrum.transformed_points,
        area_reason=area_reason, peak_ppm_reason=peak_reason, height_reason=peak_reason,
        noise_sd_reason=noise_reason, fwhm_reason=fwhm_reason, baseline_region=diagnostic,
        reference_shift_ppm=spectrum.settings.reference_shift_ppm, acquired_noise=acquired_noise,
        retained_points=spectrum.retained_points if spectrum.tail_trim_points else None,
    )
