# Spinivo plan

## 1. Goal and non-goals

Spinivo reads supported 1D proton qNMR files and applies documented acquisition and integral checks. For supported inputs it reproduces specified purity calculations and GUM propagation. When evidence is missing, it says **cannot be assessed** and identifies what is needed. Out of scope are instrument control, compound identification, regulatory certification and batch release.

## 2. Users and main use cases

| User | Main use case |
|---|---|
| QC analyst | Check a run before reporting purity. Identify a setting, signal or calibration pair that needs review. |
| Academic researcher | Assess an archived experiment and see which measurements or preparation records would make it reusable. |
| Reference material maker | Reproduce a mass-fraction result and inspect its uncertainty contributions. |
| Laboratory | Compare checked purity with its own certified reference material (CRM) with the `compare` command. |

All users get the same checks through a Python command line tool or an importable library.

## 3. Scope

**Inputs.** Read JEOL `.jdf` files and Bruker experiment folders containing `fid` and `acqus`. Support conventional 1D ¹H pulse-acquire experiments, including the calibrated 90° acquisition with ¹³C decoupling used in the Nishizaki study. Identify unsupported variants explicitly.

**Calibration.** Support a weighed internal standard in the same tube and an external calibrant in a separate tube under matched acquisition conditions. Record the method explicitly. The user supplies signal assignments, integration regions and preparation facts that the instrument cannot provide.

**Excluded.** Other nuclei, 2D data, automatic peak assignment, deconvolution, general serial-dilution workflows, calibration transfer between instruments and a graphical interface.

## 4. Architecture, measurement models and output

| Module | Responsibility |
|---|---|
| Readers | Extract the complex time-domain signal, acquisition parameters, units and source fields. Preserve missing values and identify vendor intensity scaling. |
| Processing | Apply documented digital-filter, phase and baseline handling. Produce a referenced ppm axis and integrals. Record processing settings and region bounds. Preserve relative intensity across externally paired spectra. |
| Acquisition checks | Check D1 against applicable signal T1 values. Use the pulse sequence, acquisition time and calibrated flip angle to assess recovery. Measure S/N using a stated noise region. Compare acquired Hz per point with signal linewidth before zero filling. Apply the checks to both external runs. |
| Integral checks | Assess each selected region for neighbouring signals, phase or baseline distortion, and sensitivity to modest changes in bounds. Record the observation and affected region. An expected multiplet may form one valid integral. |
| Calibration and uncertainty | Apply the selected measurement model, check its prerequisites, and propagate standard uncertainties and covariance. |
| Reporting | The CLI renders the library result as text or versioned JSON with method, IDs, versions, quantities with units, evidence, statuses and reasons. |

### Internal standard

Let `a` denote analyte and `s` standard. `I` is integral area, `N` contributing proton count, `M` molar mass and `w` mass fraction. `m_a` is the mass of sample material weighed and `m_s` the mass of standard material weighed.

`w_a = (I_a/I_s) × (N_s/N_a) × (M_a/M_s) × (m_s/m_a) × w_s`

The assay record links both signals to one tube. It supplies their assignments, proton counts, molar masses, weighed masses, standard purity, T1 evidence and uncertainties. Both integrals must be usable. The shared acquisition scale cancels in the area ratio.

### External calibration

Link both runs and preparations by a traceable pair record or documented analyst attestation. Require separate receiver gain and scale evidence for each run (decision 2). Let `c_s` be the calibrant molar concentration, `V_a` the final volume of the sample solution and `J` the per-scan area on the run's stored intensity scale after undoing any reader scaling. Let `S` be the sample stored-to-common receiver multiplier divided by the calibrant multiplier, and `D` the multiplicative drift correction. For a directly prepared solution that contains the weighed sample:

`w_a = (J_a/J_s) × S × (N_s/N_a) × c_s × (M_a V_a/m_a) × K × D`

Use a certified `c_s` or calculate it from the calibrant preparation: `c_s = m_s w_s / (M_s V_s)`, where `V_s` is its final solution volume. The assay record gives the concentration source, preparation quantities, units and uncertainties. Distinguish final solution volume from the volume loaded into the NMR tube.

`K` is calibrant response divided by sample response after intensity normalisation. This direction matters: lower sample sensitivity requires an upward correction. The assay record identifies the instrument, probe, pulse sequence, decoupling, temperature, pulse calibration, scan accumulation, receiver gain and scaling, tube geometry, fill height and acquisition times for each run.

- Normalise areas using the documented accumulation and receiver response. Account for any scaling already applied by the reader. A nominal gain setting alone does not establish a gain ratio.
- Check that the runs have compatible excitation, relaxation, probe loading, effective observed volume and instrument stability. Record the evidence for each material response correction. Use unity only where matching and validation justify it, and retain its residual uncertainty.
- A material mismatch without a validated correction blocks external purity. The report names the mismatch and preserves the checks completed on each run.

### Uncertainty and status

For each material input, report its value, standard uncertainty, source, sensitivity coefficient and contribution. Include weighing, standard purity or concentration, integral repeatability and material molar-mass uncertainty. For external calibration also include solution preparation, relative intensity scaling, response transfer and drift. Include covariance from shared balances, stock solutions or calibrant runs where applicable. Count each contribution once. Report combined standard uncertainty and, when justified, expanded uncertainty with its coverage factor.

Checks return **pass**, **flag** or **cannot be assessed**. A checked pass means the documented checks passed. Purity accuracy, budget completeness and coverage on real samples remain unverified. Baseline shape is reported in text and JSON as an area-ratio diagnostic outside the budget (decisions 14 and 20).

Withhold checked purity as **cannot be assessed** if a required integral is unreliable or required evidence is missing. Keep observed flags, measured areas and reasons. Entered areas give a calculation-only value under decisions 1 and 11.

## 5. Test data and ground truth

| Public source | Evidence and intended use |
|---|---|
| Nishizaki et al., Harvard Dataverse, `10.7910/DVN/QFY6L9`, CC0 | **Development evidence for both methods.** Anal. Chem., `10.1021/acs.analchem.0c02967`. Caffeine CRM (99.9%) against external dimethyl sulfone. JEOL 400 MHz, calibrated 90° pulse, ¹³C decoupling, D1 20 or 60 s. The 1.13 GB ZIP contains 1,233 JDF files and five workbooks. The paper reports 16 solutions from 3 weighing sessions. Solutions 1 to 8 also contain same-tube maleic acid. Map pairs to preparations. Compare eligible external pairs against the caffeine certificate by preparation and D1. [docs/data-inventory.md](data-inventory.md) |
| Harvard Dataverse, `10.7910/DVN/MW7WUP` | Bruker, CC0. 26 bare `fid` files without `acqus`, so weak for reader tests. Four analytes; no confirmed independent analyte values. |
| Zenodo, `10.5281/zenodo.17083860` | Bruker, CC BY 4.0. Complete experiment folders with `acqus`; best Bruker reader fixture. Fermentation titers, no independent purity. |
| Harvard Dataverse, `10.7910/DVN/HXRZIY` | CC0, unpublished study; external DMSO2 calibrant, line-shape fitting; access may need a request. Low priority. |
| Project-generated public fixtures | Record the fixture licence, generation settings and expected values. Known component areas and separations test integral behaviour. Hand-worked assays test both measurement models. Score real spectra separately. |

Publish the Nishizaki development comparisons with every miss. Label them as non-independent and express workbook discrepancies as relative area-ratio differences and certificate differences in mass-fraction percentage points. [docs/open-gates.md](open-gates.md)

Keep a manifest of deposit versions, paths, checksums, licences, attributions, preparation IDs, calibration links and expected-value sources. Use only public data with verified reuse terms. Keep copyrighted figures and full texts out of the repository.

**Real integral labels.** Use decision 3's predeclared, sourced impurity band, blank or component evidence with alignment and scale. The blind three-provider LLM jury and anonymised Delphi round give development annotations. Keep unresolved or unsupported labels indeterminate. Human expert review is optional. Report real-region scores and counts by cause separately from release scoring.

## 6. Validation and acceptance

Decision 20 uses reproducible checks on existing fixtures and hand-worked examples. No new third-party data, measurements or external sign-off are required. Freeze fixture versions, expected values and tolerances before evaluation. [docs/decisions.md](decisions.md), [docs/open-gates.md](open-gates.md)

| Release gate | Acceptance check |
|---|---|
| Readers and acquisition | For JEOL and Bruker, match fixture references for nucleus, point count, spectral width, D1, intensity scale, ppm direction, peaks and areas. Test recovery, S/N and resolution boundaries. Require diagnostics for a truncated file, missing `acqus` and an unsupported experiment. |
| Calculation and budget | Match hand-worked internal-standard and external-calibration results and budgets, including covariance, to stated rounding. Verify non-unity `K`, equivalence of summed and averaged scans, and abstention for unsupported gain or probe mismatch. |
| Missing evidence | Remove and restore each required input in passing cases, including T1, pulse calibration, noise region, standard mass, external pairing, calibrant concentration or preparation inputs, and a material uncertainty. Require **cannot be assessed** with a reason, withheld dependent purity and intact independent checks. Restoration must recover the result. |
| CLI and library agreement | Match statuses, values, units and reasons for both methods in text and versioned JSON. |
| Licence | Verify redistribution rights, licence text and required credits for the candidate files. |
| Export | Pass the allowlist check and ship the cleared tree under decisions 15 and 18. |
| Privacy | Pass the privacy scans of the public candidate tree and commit message. Verify original fixture checksums under decision 16. |
| Synthetic integral flags | On `tests/fixtures/integral_cases.json` (13 base regions, `pilot-3`, SHA-256 `a8d70433bd900b9a8e3280ea6edb4c64e961d203534a95b7d940ba611e63d951`), require precision ≥0.90, recall ≥0.80 and ≥0.90 assessed among reliable and unreliable labels. Report indeterminate cases separately. Count abstention on an unreliable label as a recall miss. Changing the scored set needs a new owner decision and both old and new scores. |

The decision 13 holdout study is optional under decision 19. Accuracy, fraction assessed and uncertainty agreement are unmeasured for both methods. Decision 13 retains the ≤0.50 and ≤0.75 mass-fraction percentage-point median absolute error targets for internal and external calibration respectively, as well as the counts, exclusions and scoring rules. Separate shared-lot covariance from independent preparation counts in the scorer before reporting decision 19 results. [docs/open-gates.md](open-gates.md#optional-holdout-study)

## 7. Milestones

| Step | Done when |
|---|---|
| 1. Inventory and pair the data | The manifest identifies vendor fixtures, Nishizaki development pairs, preparation links and reference gaps. |
| 2. Read both formats | JEOL and Bruker readers pass field, intensity-scale and axis checks on real fixtures and identify unsupported inputs. |
| 3. Process and check acquisition | Reference spectra reproduce their peaks and areas. Boundary and missing-field tests give the expected statuses. |
| 4. Check integrals | The labelling rubric and evidence are recorded. Clean, contaminated and indeterminate regions exercise distinct report paths. |
| 5. Calculate internal-standard purity | A complete same-tube assay reproduces its hand-worked result and GUM budget. A blocked assay gives the specific reason. |
| 6. Calculate external-calibration purity | A matched fixture pair runs end to end. Scaling, correction direction, uncertainty and mismatch tests pass. |
| 7. Qualify and release | Pass section 6 and obtain owner publication approval. |
| Laboratory CRM comparison ([docs/crm-comparison.md](crm-comparison.md)) | Compare checked purity with the laboratory's CRM certificate per preparation. Report signed error in mass-fraction percentage points, uncertainty agreement (\|error\| ≤ k·u(error)) and a separate verdict against the predeclared absolute-error limit. Give a reason for each withheld verdict. Method validation and batch release remain the laboratory's responsibility. |

## 8. Risks and mitigations

- **Unreliable integral labels.** Bias in two areas can cancel. Check each region and retain indeterminate labels.
- **False independence.** Track shared preparations and calibrants. Disclose the sparse same-tube reference evidence.
- **External response mismatch.** Test scaling, tube matching and drift. Withhold purity where transfer cannot be justified.
- **False precision.** Show sources for budget terms and the baseline-shape exclusion.

## 9. Decisions

**Owner decisions, 22 Nov 2026**

1. Serve everyone who runs qNMR. Deliver one Python CLI and importable library for JEOL and Bruker 1D ¹H data.
2. Support internal standards in the same tube and external calibrants in separate tubes under matched acquisition. Use Nishizaki as the main external accuracy test.
3. License Spinivo under GPL-3.0-or-later. Use Python 3.11 as the minimum. The BSD-3-Clause nmrglue dependency is allowed for Bruker if its fixture tests pass. Qualify the JEOL reader separately.
4. Run a pilot first. The owner approves numerical targets and minimum evidence before the holdout opens.
5. Keep the repository private through v1.0 validation and licence review. The owner controls publication.

Later decisions supersede parts of the original plan. Decisions 5, 6, 7 and 13 record the earlier accuracy and preview rules, and decisions 19, 20, 21, 23, 27, 28, 29 and 30 define the optional study, current release scope and version labels. The private period ended with the `1.0.0b1` preview (decision 17), decision 21 sets the first regular release, `1.1.0`, under decision 20, decision 23 sets `1.2.0`, decision 27 sets `1.3.0`, decision 28 sets `1.4.0`, decision 29 sets `1.5.0`, and decision 30 sets `1.6.0`. [docs/decisions.md](decisions.md)

## 10. Version 1.3

Apply the software gates in section 6 under decision 20. Claims cover documented checks and reproducible calculations for supported inputs. Report pilot comparisons as development evidence. The owner chose this scope on 29 Nov 2026. Decision 27 (30 Nov 2026) approves publication as 1.3.0 after the release checks pass.

| Step | Done when |
|---|---|
| Structural path redaction in HTML | CLI fixtures cover a passing assay, a withheld assay and a path-bearing error. HTML omits seeded local directories and preserves file names, units, statuses and diagnostic meaning. |
| Integral rubric jury | Existing fixtures reproduce the lost Bruker 7.64–7.69 ppm causes and the regional versus pair capture discrepancy. Record the jury's evidence and any unresolved conclusions as development evidence. |
| Passing external calibration example | Run the documented synthetic pair with `spinivo assess`. Match checked purity and combined standard uncertainty to a hand-worked result. Remove pair evidence and require a specific reason and withheld purity. |
| Synthetic baseline stress cases | Run predeclared hump cases and a clean control. Report signed error against analytic target area, P, C and the warning for each case. Reproduce the known hump miss and pass the frozen synthetic gate in section 6. |
| Reproducible pilot comparison table | Generate one row for each of the seven pinned workbook ratios. Show all three known misses and give a reason for each unavailable result. Use relative percent for workbook residuals and mass-fraction percentage points for applicable certificate differences. Label the table as non-independent development evidence. |

## 11. Version 1.4

Apply the software gates in section 6 under decision 20. Claims cover documented checks and reproducible calculations for supported inputs. Real-sample accuracy remains unverified. The owner chose this scope on 2 Dec 2026: fix only false passes, data leaks and silently wrong purity numbers that realistic inputs can reach.

| Step | Done when |
|---|---|
| Detect the documented baseline hump | With v2 component evidence, the 3% hump at +30 Hz with 20 Hz decay is flagged with a reason. The clean control passes within 0.5% of its analytic area. Real pilot outputs stay unchanged. Report the 1.3 and 1.4 scores on the same frozen cases and labels. |
| Close the realistic triage findings | Thirteen confirmed findings in release checks, spectral checks, integration, acquisition and external calibration each have a regression test that fails on the 1.3.0 code and passes after the fix. Real pilot outputs stay unchanged unless a change is explained. |

Known limits for 1.4: findings reachable only through hand-built inputs (a nonpositive integral in pair capture, recovery underflow at an exact zero limit, a recorded 0 K, a zero 90° calibration width with a direct angle, flat noise in the neighbour check, joined licence version spellings and noncanonical protected prefixes in the export policy), a baseline offset beside an under-resolved line, and an oversized peak at a declared satellite position. Hand-supplied NumPy `timedelta64` durations remain a library limit. Review of the spectral-check fixes left these known limits: several outside peaks that each stay below the screen's cutoff, a negative broad peak outside the window, an `exclude` analyte paired with an `absent` standard at a wide coupling, an absorptive line rotated by about 86° that cancels most of its area without reaching the 90% lobe-height rule, and a clean Gaussian line just above five acquired spacings that measures just below and is flagged. The final 1.4 review left these known limits: direct library calls that pass duplicate preparation or run IDs as keyword arguments or a placeholder foreign-line source to `check_region`, a reader-relative run ID written with a leading `./` beside a different record folder in library HTML, a linewidth measured beyond the supported phase span while integration is already rejected, and pair capture shown as passing when the `absent` satellite convention lacks a source while purity is already withheld.

## 12. Version 1.5

Apply the software gates in section 6 under decision 20. Claims cover documented checks and reproducible calculations for supported inputs. Real-sample accuracy remains unverified. The owner chose this scope on 7 Dec 2026: fix every confirmed false pass, data leak and silently wrong integral area found by the standing review and the release review, across processing, measurement, readers, record evidence, printable reports, release and case tools, integral components and the optional accuracy scorer.

| Step | Done when |
|---|---|
| Close processing and measurement findings | Phase and baseline handling (processing) and height, linewidth and S/N evidence (measurement) findings each have a regression test that fails before the fix and passes after. |
| Close reader findings | JEOL and Bruker parameter reading findings each have a regression test that fails before the fix and passes after. |
| Close record evidence, printable report, release and case tool, and accuracy scorer findings | Each confirmed finding there has a regression test that fails before the fix and passes after. |
| Close integral component findings | Integral component evidence findings each have a regression test that fails before the fix and passes after; a missing included ¹³C satellite peak that is clearly above the noise, or missing noise evidence for included satellites, withholds the satellite check and its pair. |

Known limits for 1.5: Readers keep parsing edges in delay, flag and D/P encodings: Bruker delay stays unresolved only when both `GRPDLY` and the table give nothing, alternate JEOL flag and integral-float encodings, inconsistent JDF ancillary sections, discarded indexed D/P entries, and a repeated or overwritten scan-count record that keeps its last value; preserved nonfinite or zero-timing raw values for downstream checks; a NumPy warning on a signalling-NaN Bruker FID; omitted declaration diagnostics or a redundant mismatch reason on reader failure; an unnamed missing filter field in inspect; and a raised error instead of a structured reason from a direct library call or hand-built metadata. Processing and measurement keep edges in recovery, baseline and phase handling: zero or subnormal D1, angle, width or temperature values; a scan count that can make the recovery limit conservative; spike recovery without full baseline evidence; a residual offset or dispersion inflating peak height or FWHM; biased undersampled linewidths that resolution still rejects; incomplete reasons on hand-built malformed inputs, reflecting the assumptions direct calls place on a finite, correctly shaped FID; phase-fit and rephase-trial conservatism; ACME iteration and extreme-amplitude baseline limits; fractional delay interpolation distorting the retained edge samples; zero filling changing the measured S/N peak height; a regional trial at the nominal band edge receiving a computed-grid failure reason; a NumPy integer noise-point count needing native conversion; subnormal underflow in per-scan area; a shallow-trough FWHM merge for two close lines; and a noise window that differs from exact flatness by one unit of roundoff in a single sample still yielding S/N, while an exactly flat window gives none. Integral components keep edges in foreign and satellite handling: nominal-area-only diagnostics for unresolved shoulders; a missed asymmetry flag for same-category near-edge satellites and a deferred oversized coincident satellite; wide-coupling exclude-versus-absent and sub-limit outside tails, including several outside tails that each individually stay below the cutoff and negative outside tails; tail smoothing that can overestimate narrow foreign tails; pair capture passing while a region withholds for unsourced evidence; roundoff in matching near-equal distances; a shallow-valley pair or nearby ripple counted as resolved; zero SD reaching neighbour screening while S/N withholds; an included satellite checked for presence only when its declared height is above three times the peak threshold; satellite bands whose centres lie within each other's matching radii sharing one maximum; a declared target line checked for its own maximum only when its group's summed height is above three times the peak threshold; and, without usable noise evidence, target presence left unchecked so pair capture can still pass while the region withholds. Record evidence keeps edges in declared values: a nonpositive 90° width with a direct angle still passing; two blocking reasons for a mismatched external pair ID; repeated declarations or reused region evidence counted by direct linkers though checked assessments reject them; a foreign precomputed area affecting displayed subtotals while a run mismatch withholds purity; duplicated precomputed acquisition checks without their own duplicate diagnosis; scan accumulation trusted from the analyst's declaration; no upper plausibility limit for matched external temperatures; a sub-one coverage factor giving expanded uncertainty below standard uncertainty; and deeply nested referenced assay JSON escaping the CRM library as a `RecursionError`. Printable reports keep edges in rendering: method text omitting some units and source citations that JSON retains, and implicit units on some derived JSON totals; generalized foreign-region diagnostics; an omitted nominal area in standalone flagged or unassessed region text; a printed `limit = missing` for a thresholdless area check; a retained trailing slash or omitted role-aware caption for slash aliases; retained paths for unrelated analyst citations beyond the HTML guard's known paths; control characters from the assay ID kept rather than escaped in standalone output; a rounded-to-zero displayed purity at very large uncertainty; and unmatched backslash-delimited or UNC-style run paths that can leave a folder name visible. Release and case tools keep edges in identity and manifest checks: identity scan decoding cp1254 text and JSON escapes only in file contents, not in file names or the release commit message, with UTF-16 and UTF-32 JSON escapes, unjoined surrogate pairs and raw bytes in diagnostics untested; missed ASCII transliterations; noncanonical protected prefixes and unknown licence forms escaping export rules; a bare dry run succeeding with zero rows; a manifest output collision guard that can miss an input behind a symlink; a malformed custom inventory that can drop runs through blank or inconsistent fields; same-timestamp Bruker runs from one deposit sharing one dependency group; a manifest checker trusting builder metadata for nonfixture IDs; a passing noncanonical fixture alias; and a `schema_version` that treats `true` or `1.0` as version 1. The optional accuracy scorer keeps edges in its statistics: unvalidated covariance and separate preparation counts, and a non-range-safe median; a decimal difference equal to an inclusive limit, such as 99.4 − 99 against 0.4, counted as exceeding it; a boolean covariance of `False` still read as zero; a duplicate run given once as `1` and once as `True` merging order-dependently; conflicting duplicate detection for separately constructed failed rows with NaNs; an omitted method-wide signed bias in the gate output; failing summary statistics on NumPy integer repeat measurements; distorted combined uncertainty or a threshold rounded to zero at extreme values; omitted hump centre and decay in synthetic scoring groups; and a boolean rejection that covers Python `bool` but not `numpy.bool_`.

## 13. Version 1.6

Apply the software gates in section 6 under decision 20. Real-sample accuracy remains unverified. On 9 Dec 2026 the owner chose to fix every confirmed false pass and data leak from the standing review in evidence, phase, resolution and tails, printable paths, and release and case checks.

| Step | Done when |
|---|---|
| Reject placeholder evidence | Placeholder sources and reasons count as missing evidence. |
| Check spectra | Withhold phase and checked purity if a rival lineshape ramp or a nearby slope of a two-peak fit changes the baseline-corrected region area beyond the phase limit. Resolution counts FID samples after filter trimming. The inner flank bounds tails with off-grid outer half-height crossings. |
| Caption paths | Known run paths in preparation or tube IDs and FID citations for Bruker folders named like JEOL files get captions, even after a move. |
| Check release identity and case policy | Regression tests cover confirmed findings. |

Known limits for 1.6: Bruker readers ignore D1 and P1 aliases, refuse scalar D and P, and can reject unusual array comment separators. Blank sweep width blocks reading. Blank scans, gain and temperature stay missing. Bruker QF and unsupported JEOL axes share a reason. JEOL inspection retains signed angles, empty stages and some malformed filter data. Tiny positive sweep widths can give implausible acquisition times. Inspect I/O errors exit 1 with stderr and empty stdout. Recovery can give generic missing-time or derived-angle reasons and raise on malformed pulse program types. S/N eligibility uses the noise window span in acquired spacings, which can differ from the occupied bin count and also counts spacings later removed by filter trimming. Direct S/N defaults to zero shift. Shifting a float32 carrier can cause band-edge abstention. Missing height can mask missing metadata. Finite Decimal bounds can be rejected as nonfinite. NaN bounds can skip overlap checks. Baseline windows can overlap the signal, with recovery flagging bias. Offsets can affect ACME. Direct processing accepts boolean broadening. Endpoint averaging can erase subnormal area, blocking purity. Empty phase trials can pass in isolation. Reapplying the original baseline during a rephase trial can suppress a flag. A disabled flag bypasses filter correction. Positive delay trims samples and fractional Nyquist phase uses signed bins. Direct delay removal assumes scalar decisions. Unresolved decisions can lack reasons. Synthetic filter metadata gets a generic vendor reason. A faint line beside a phase anchor can bias a passing two-peak fit's area by about 1.5%. A nearby phase ramp inside the fit allowance can still change a passing two-peak region's area slightly beyond the phase limit. Direct resolution uses the raw count when the retained count is absent. Phase tests allow either assessed status or miss the phase branch. S/N tests partly check forwarding. In one filter test, the onset amplitude assertion alone could miss excessive trimming. The same test checks the exact trim and retained length. Integral components use declared foreign areas without refitting. A line near or beyond the spectral edge, whose prominence the tail check cannot establish, can add about 1.6% area without a flag. Direct calls can mislabel finite Decimals, empty area iterators and unknown citation runs. Calculation-only records can retain placeholder preparation labels when tube evidence is missing. External preparation overrides can differ from evaluation IDs. Conflicting recovery angles block transfer as missing and an absent run can give repeated reasons. Checked pair paths retain whitespace. Direct calculations trim whitespace and skip readability checks. Rounding can reject acquisition times at the tolerance boundary. Printable pair reports omit the source path retained in JSON. Region evidence can retain citation paths inside run folders. Bare folder labels stay visible. Moving a Bruker folder named like a JEOL file can expose an absolute citation for a relative source. A FID citation under a JEOL file can get the JEOL caption. A record-relative FID alias inside a Bruker folder named like a JEOL file can keep its folder name in a printable preparation ID. Symlink testing needs a writable directory. Missing or unknown headers or relative data roots can leave acquisition IDs null. The identity scan does not normalize nonbreaking or other Unicode spaces inside names. The checker accepts hashable scalar IDs and raises on unhashable IDs. Missing exposure scope is allowed when resolved and can raise otherwise. Extra window digests can survive the build and fail validation. Nonstring fixture aliases can raise and repeat run IDs add no overlap edge. The JEOL scaler test mocks an unused parser. Accuracy scoring can raise on string uncertainty, covariance, tolerance or coverage factors. The sign test treats errors near the target as ties. Extreme expanded uncertainty can overflow in scoring or underflow in CRM comparison. CRM can omit secondary uncertainty reasons. Missing inputs, zero denominator or overflow withhold its ratio. Integral scoring assumes frozen case kinds, ordered control bounds, one-hop parents, cause lists and adapted predictions. Raw region results can fail cause sorting.
