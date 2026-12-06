# Synthetic baseline stress cases

The seven cases were predeclared on 30 Nov 2026.
Each uses the fixture singlet with ±100 Hz bounds, seed `SEEDS[0]` (1729) and default S/N (3000).
Hump area is a percentage of the target's whole-line area. Signed error is
`100 × (measured area / analytic target area − 1)`, with the analytic area given
by the unbroadened Lorentzian over ±100 Hz. [Plan section 10](plan.md#10-version-13)

Run `python tools/baseline_stress.py` with the project dependencies installed.
The tool uses the quantitative settings, the declared fixture noise window (300–650 Hz)
and the frozen gate's v2 component evidence for a synthetic singlet.
P is the absolute difference in spike recovery between positions at 25% and 75%
of the window. For a smooth baseline, C is the absolute relative area change
when the fit is replaced by a straight line between the nearest anchors.
C is zero by construction when processing selects a constant baseline, as it
does for all seven cases. The `pilot-3` baseline warning fires when
`max(P, C) > 0.017` in fractional units.

Release 1.4 adds a separate target area excess flag for every processing
profile. The flag requires the area, capture, neighbour, phase, S/N and satellite
checks to pass. For one sourced target singlet with no declared foreign lines
and satellites declared absent, the flag fires when the measured area exceeds
the expected in-window area by more than 1.7%. The expected area is the declared
absolute whole-line area on the processed trace multiplied by the captured
fraction. The rule screens positive excess only and is limited to this configuration.

<!-- baseline-stress:start -->
Synthetic development evidence. No accuracy claim.

| Case | Hump area (%) | Centre (Hz) | Decay (Hz) | Signed area error (%) | P (pp) | C (%) | Status | Flags | Baseline warning | Target area excess flag |
|---|---:|---:|---:|---:|---:|---:|---|---|---|---|
| clean_control | 0 | — | — | -0.399 | 0.0023 | 0.0000 | pass | none | no | no |
| hump_1pct_30hz_20hz | 1 | +30 | 20 | +0.602 | 0.0004 | 0.0000 | pass | none | no | no |
| hump_3pct_30hz_20hz | 3 | +30 | 20 | +2.608 | 0.0004 | 0.0000 | flag | baseline | no | yes |
| hump_10pct_30hz_20hz | 10 | +30 | 20 | +9.628 | 0.0004 | 0.0000 | cannot be assessed | none | no | no |
| hump_3pct_0hz_20hz | 3 | 0 | 20 | +2.611 | 0.0023 | 0.0000 | flag | baseline | no | yes |
| hump_3pct_80hz_20hz | 3 | +80 | 20 | +2.128 | 0.0003 | 0.0000 | flag | baseline | no | yes |
| hump_3pct_30hz_40hz | 3 | +30 | 40 | +2.486 | 0.0023 | 0.0000 | flag | baseline | no | yes |
<!-- baseline-stress:end -->

The 3% hump at +30 Hz with 20 Hz decay reproduces the frozen `local_baseline`
trace. Both receive the target area excess flag. The frozen retest expresses the
excess over the clean control as a percentage of the analytic target area,
giving +3.007%.
The 10% hump returns `cannot be assessed` because the neighbour check reports
unexpected peaks.

Independent validation remains open. The stress cases are outside the scored set.
In release 1.4 the frozen gate reaches precision 8/8, recall 8/8 and 11/11 assessed
among reliable and unreliable labels. [Frozen gate test](../tests/test_integral_fixtures.py)
