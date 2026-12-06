"""Report predeclared synthetic baseline stress cases as a Markdown table."""

import sys
from math import atan, pi
from pathlib import Path

if __name__ == "__main__":
    project = Path(__file__).resolve().parents[1]
    sys.path[:0] = [str(project), str(project / "src")]

from spinivo.integral_components import ComponentEvidence, Line, _TARGET_AREA_EXCESS, check_region
from spinivo.processing import QUANTITATIVE_SETTINGS, process
from tests.integral_fixtures import (
    DEFAULT_BOUNDS_HZ, SEEDS, declared_evidence, make_raw, ppm_bounds, processing_regions, target_lines,
)


def stress_cases():
    for name, area, center, decay in (
        ("clean_control", 0, None, None),
        ("hump_1pct_30hz_20hz", 0.01, 30, 20),
        ("hump_3pct_30hz_20hz", 0.03, 30, 20),
        ("hump_10pct_30hz_20hz", 0.10, 30, 20),
        ("hump_3pct_0hz_20hz", 0.03, 0, 20),
        ("hump_3pct_80hz_20hz", 0.03, 80, 20),
        ("hump_3pct_30hz_40hz", 0.03, 30, 40),
    ):
        case = {"id": name, "target": "singlet", "bounds": DEFAULT_BOUNDS_HZ}
        if area:
            case.update(baseline_area=area, baseline_center_hz=center, baseline_decay_hz=decay)
        yield case


def analytic_target_area(case):
    """Integrate the ideal target in the region at quantitative LB = 0 Hz."""
    low, high = case["bounds"]
    return sum(area * (atan(2 * (high - center) / width) - atan(2 * (low - center) / width)) / pi
               for center, area, width in target_lines(case))


def check_case(case):
    raw = make_raw(case, SEEDS[0])
    regions = processing_regions(case)
    spectrum = process(raw, QUANTITATIVE_SETTINGS, regions_ppm=regions)
    lines = tuple(Line(ppm_bounds((center,))[0], area, width + QUANTITATIVE_SETTINGS.lb_hz)
                  for center, area, width in target_lines(case))
    components = ComponentEvidence(
        target_lines=lines, target_source="synthetic target model", foreign_source="synthetic foreign-line model",
        satellite_convention="absent", satellite_source="synthetic target model",
    )
    noise = declared_evidence(case)["noise_window_hz"]
    return check_region(spectrum, regions[0], components, raw=raw, noise_bounds_ppm=ppm_bounds(noise))


def main():
    print("Synthetic development evidence. No accuracy claim.\n")
    print("| Case | Hump area (%) | Centre (Hz) | Decay (Hz) | Signed area error (%) | P (pp) | C (%) |"
          " Status | Flags | Baseline warning | Target area excess flag |")
    print("|---|---:|---:|---:|---:|---:|---:|---|---|---|---|")
    for case in stress_cases():
        result = check_case(case)
        error = 100 * (result.nominal_area / analytic_target_area(case) - 1)
        recovery = result.baseline.details.recovery
        causes = ", ".join(dict.fromkeys(check for check, _ in result.flags)) or "none"
        warning = "yes" if recovery.flag else "no"
        excess_flag = any(check == "baseline" and reason.startswith(_TARGET_AREA_EXCESS)
                          for check, reason in result.flags)
        area = 100 * case.get("baseline_area", 0)
        center = case.get("baseline_center_hz")
        center_hz = "—" if center is None else f"{center:+d}" if center else "0"
        decay = case.get("baseline_decay_hz", "—")
        print(f"| {case['id']} | {area:.0f} | {center_hz} | {decay} | {error:+.3f} |"
              f" {100 * recovery.position_sensitivity:.4f} | {100 * recovery.placement_sensitivity:.4f} |"
              f" {result.status} | {causes} | {warning} | {'yes' if excess_flag else 'no'} |")


if __name__ == "__main__":
    main()
