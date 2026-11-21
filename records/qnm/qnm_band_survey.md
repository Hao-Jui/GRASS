# Landed m=0 QNM band survey

2026-11-20. Pinned dev base `95a556aadd8c2c7197ad33c4d84c14ea257be597`.
The sampled model, coefficient form and archived records were replayed from
`ca6fbde`, `b70dbed` and the record commits through `72298d2` in `b3ef727`.
Rule F is `fc1d1b1`, the CI row is `3bb124a`, and the production-grid result is `2171d95`.
For current trial selection and certification floors, see [speed step 3](qnm_survey_speed3.md).

## Interface and Rule F

```fortran
call survey_qnm_band(state, prepare_survey_trial, evaluate_survey_trial, survey_node_counts, &
  rotating, settings, band, result, ray_limits)
```

`qnm_mode_mod.f90:764` owns the closure-independent entry point. Its procedure
arguments install a trial set and return its Gram matrix and condition, evaluate its
unscaled pencil and eigenvalue, and count the certified vector's pole and equator nodes.
The displacement bindings live in `quasiradial/displacement_qnm_mod.f90:741`.
Set `n_s,n_mu` in `displacement_qnm_survey_state` after preparing the equilibrium.
The default surface source weight is 0.5. Setup uses the guarded quadratic metric operator.

`band(2)` is the ascending positive real band. Optional ascending positive
`ray_limits(2)` are magnitudes; both signs are surveyed, +i then −i. For example,
[0.02, 0.60] measures the two floors at ±0.31i. No ray calls are made when the argument
is absent. Endpoints in `incomplete_windows(2,:)` are signed complex frequencies.
The root arrays share an index for the complex root, relative Newton estimate,
tolerance and `node_counts(2,:)` (pole, equator). The result also carries the trial
orders, cond₂(G), four real floor measurements, two ray floors and separate true-call
counts. Trial setup calls are outside those counts. A failed leaf reports its
endpoints and retains its certified roots.

| Setting | Default and provenance |
|---|---|
| Trial selection | Spherical (8,0), (5,0); rotating (7,2), (5,3), (5,2). Admit cond₂(G) ≤ 1e15 and choose the lowest mean of the two middle floors. [Rule F](qnm_survey_robustness_3.md#rule-f), lines 3–15, 22. |
| Floor stencil | Four real anchors (0.6, 3.0, 7.1, 10.5); five true calls at relative shifts −2e-9, −1e-9, 0, 1e-9, 2e-9. Use max affine-fit residual of μ divided by `max(abs(ω μ′), tiny)`. [A1](qnm_survey_robustness_2.md#a1-frequency-floor), line 21. |
| Tolerance | `max(1e-10, 4n)`, log-linear in the starting Re ω and clamped to the real anchors. A zero measured residual uses `tiny` when taking its logarithm. One midpoint floor and constant tolerance per imaginary sign. [Rule F](qnm_survey_robustness_3.md#rule-f), lines 11–15, 82–84. |
| Windows and model | 12 equal real windows, one initial window per imaginary ray, nested degrees 6/12, held-out limit 0.02, equal polished counts and bidirectional match within 0.02 half-width. Bernstein ellipse 1.1; shared polish. [Rule R](qnm_survey_robustness.md), line 7. [Q5](qnm_survey_diagnosis.md#q5-noise-aware-survey-and-cost), lines 129–132. |
| Certification | Up to three true calls, locality 1e-3 half-width, stagnation disabled; one midpoint bisection. Cache successful samples within `8 ε max(1,abs(ω))` in each direction and de-duplicate certified roots within 1e-8 relative in that direction. [Q5](qnm_survey_diagnosis.md#q5-noise-aware-survey-and-cost), lines 129–132. [Scratch driver](#reuse), lines 256–275 and 307–308. |

`qnm_survey_settings` holds these defaults. Invalid settings or band limits yield
`NEUTRAL_BAD_INPUT` (1). No usable trial set yields `NEUTRAL_DEGENERATE` (6).
Incomplete leaves yield `NEUTRAL_BRANCH_LOST` (5), and a complete search yields
`NEUTRAL_OK` (0). Empty and non-finite bands are refused before the closure is called.

## Reuse

`$archive` below is the prior `survey_diag/robust401/floorrule3` directory named
in [the Rule F record](qnm_survey_robustness_3.md#rule-f). Searches run across
the production tree, tests and the archived driver were

```sh
rg -n 'floor_real|subroutine (survey|disp_pencil)|subroutine (take_sample|certify)\(' src tests "$archive" -g '*.f90' -g '!build*/**'
rg -n 'pencil_stencil|scalar_scatter|function displacement_root_tolerance|subroutine sort_increasing' src tests "$archive" -g '*.{f90,inc}'
rg -n 'subroutine (prepare_trial|prepare_displacement_qnm|evaluate_displacement_qnm|pencil_of_omega|initialise_profiles|print_roots|count_radial_nodes)|function sign_changes' src tests "$archive" -g '*.f90' -g '!build*/**'
```

| New routine | Search above | Nearest body and reuse |
|---|---:|---|
| `survey_qnm_band` | 1, 2 | Archived `qnm_survey_driver.f90:79,124` had separate floor and band invocations. This entry coordinates those steps with local state and uses `sampled_qnm_roots` at `qnm_mode_mod.f90:257`. `donutization_mod.f90:263` has a private sort. Two intrinsic extrema suffice for the four-floor median. |
| `survey_window` | 1 | Archived `qnm_survey_driver.f90:232` supplies the split and terminal-leaf policy. Fit, model roots, polish and certification use the existing `sampled_qnm_roots` path. Archived threshold interpolation at `qnm_mode_mod.f90:621` in the scratch tree is folded into tracked `certify` at line 688. |
| `sample_survey_pencil` | 1 | Archived `qnm_survey_driver.f90:256` cached the displacement-specific callback. The generic adapter at `qnm_mode_mod.f90:422` wraps the procedure argument for existing `take_sample` and `certify`. |
| `measure_survey_floor` | 2 | Archived `noise_stencil.inc:2,83` contains the stencil and scalar affine scatter. The production body uses its unscaled μ calculation with the closure callback. The diagnostic balanced-pencil and matrix comparisons are scratch instrumentation. |
| `prepare_survey_trial` | 3 | `displacement_qnm_mod.f90:84` supplies all closure setup and Gram arithmetic. Archived `qnm_survey_driver.f90:152,182` supplies the wrapper and trial profiles at the two surfaces. Profile construction calls the existing `make_trial_functions`. |
| `evaluate_survey_trial` | 3 | `displacement_qnm_mod.f90:726` binds an older seeded callback. The survey wrapper calls `evaluate_displacement_qnm` at line 281 with the same pencil output. |
| `survey_node_counts` | 3 | Archived `qnm_survey_driver.f90:300` reconstructs both ray profiles. The tracked count uses `sign_changes` at `displacement_qnm_mod.f90:812`. The existing diagnostic at line 481 counts an equatorial grid profile. |

The imported bodies and their provenance are listed in
[the sampled-model record](qnm_block_assembly_smodel_2.md#what-was-built-worktree-line-numbers-step-b-commit)
and [the coefficient-form record](qnm_block_assembly_smodel_3.md#what-was-built-worktree-line-numbers-step-c-commit).
The procedure-argument path was also checked with an analytic pencil at real
0.91 and ±0.31i. It returned those three roots within 1e-12, selected (5,3) after
refusing (7,2), and recorded 50 floor + 174 survey calls, equal to the callback ledger.
NaN band, infinite ray and cutoff 1 were refused. After Rule F the original
sampled-root row passed all 26 checks again.

## Replay and option-off digits

The replay kept both sets of potential-row checks and dev's removal of the radial pencil.
The four dev root-producing rows used the replay's compiler, flags and fixture EOS.
`awk -f root_digits.awk` on the verbose logs followed by `diff -u dev.root-digits l1.root-digits`
produced zero lines. Root-derived quantities printed in the rotating check also matched.

| CTest row | Checks passed | Wall (s) | Changed printed root digits |
|---|---:|---:|---|
| `test_qnm_pointwise` | 183 | 0.37 | No solved roots printed |
| `test_qnm_tensor_grid` | 86 | 6.43 | No solved roots printed |
| `test_qnm_block_sweep` | 25 | 8.93 | No solved roots printed |
| `test_potential_qnm` | 12 | 27.29 | 0, including Cowling root |
| `test_potential_qnm_rotating` | 25 | 15.92 | 0 |
| `test_displacement_qnm` | 25 | 40.85 | 0, including Cowling root and both σ² values |
| `test_m0_rotating_qnm` | 24 | 27.62 | 0 |
| `test_qnm_sampled_roots` | 26 | 166.60 | No pinned dev row |

## 201×6 CI row

N=1 K=100, e_c = 0.89164e15 g/cm³, band [0.3, 5.0].
Rule F chose (5,0) with cond₂(G) = 3.07666024e7, used 40 + 148 calls and reported
no incomplete window. Shooting frequencies 1442.45, 3953.87 and 5914.63 Hz use
`ω = 2π f (1.2241e-4 s)`. The source is [the 1D shooting record](m0_radial_qnm.md),
lines 108–112.

| Mode | Re ω | Im ω | Pole/equator nodes | Relative Re gap to shooting (bar 2e-3) | Complex relative gap to scratch (bar 1e-9) |
|---|---:|---:|---|---:|---:|
| F | 1.10971212539676 | -2.97170035358947e-5 | 0/0 | 2.59759e-4 | 2.40110e-15 |
| H1 | 3.04144320663554 | -4.60962171133056e-6 | 1/1 | 1.39452e-4 | 1.02209e-15 |
| H2 | 4.54964178461566 | -3.54840399149419e-6 | 2/2 | 1.21712e-4 | 1.95219e-16 |

The original scratch sampler was run once with
`./qnm_reference floor_band neutral_N1_K100 0.89164e15 1` at 201×6.
`reference/adapt.pl` records the dispatch, grid and band changes. The sampler was
namespaced for linking and used the shared displacement closure. The driver
forwarded full-precision stencil floors to the original survey. `l3.reference.log`
gave 40 + 148 calls, 3 roots, 0 incomplete windows and the CI `ROB_ROOT` pins.
Rebuild in `reference/` with `mkdir -p build Cont Res && /bin/zsh build.zsh`.

Empty and NaN bands returned status 1, cutoff 1 returned status 6, and all
three made zero closure evaluations. Tolerance 1e-30 on the F window
returned status 5 and zero roots, with incomplete child [1.08333333333, 1.27916666667]
after 12 floor and 38 survey calls. The refusal uses a three-point stencil and
the selected low-condition trial set for CI cost. Floor contribution to this
test tolerance is zero. Unit surface weight gave F with zero radial nodes and
Re ω = 1.11602963821, a 5.69293e-3 relative shift against the 2e-3 bar.
The 19 checks passed in 105.60 s, 105.65 s including fixtures (bar 120 s).
CMake executed the row; the Makefile binary and EOS generator both compiled.

## 401×8 F1 reproduction

2026-11-20, nonrotating N=1 K=100 polytrope, e_c = 2.0e15 g/cm³, [0.3, 11.6].
The single production call selected (5,0), cond₂(G) = 2.56776222014514e7, and
returned status 0, six roots, 40 floor calls, 152 survey calls and zero incomplete
windows. The four floors were 7.10389498465211e-13, 1.85429583184215e-14,
3.07304775855500e-12 and 3.47625157159207e-10 in anchor order.

| Mode | Re ω | Im ω | Pole/equator nodes | Estimate | Tolerance | Complex relative gap to F1 (bar 1e-9) |
|---|---:|---:|---|---:|---:|---:|
| F | 0.725293044815782 | -1.37033597077974e-6 | 0/0 | 3.9640118e-11 | 1.0000000e-10 | 4.59217e-16 |
| H1 | 3.57351026283373 | -5.15756783219692e-5 | 1/1 | 1.9122635e-13 | 1.0000000e-10 | 7.45635e-16 |
| H2 | 5.44869772455029 | -6.99971832356719e-7 | 2/2 | 6.8091766e-13 | 1.0000000e-10 | 6.52030e-16 |
| H3 | 7.20589814464611 | 7.93301925020036e-6 | 3/3 | 1.2480315e-12 | 1.0000000e-10 | 3.69771e-16 |
| H4 | 8.92087861137711 | 1.07174183931604e-5 | 4/4 | 2.3533764e-11 | 1.5467099e-10 | 5.97371e-16 |
| H5 | 10.6087443859475 | 2.62839586685006e-5 | 5/5 | 1.9552540e-11 | 1.3905006e-9 | 4.52095e-15 |

The comparison used the full-precision `ROB_ROOT band` fields in `floorrule3/f1_band.log:21,32,41,49,57,62`
(MD5 `8fff2a39de924feb4b802796fb401957`). The call counts agree with
[the F1 record, lines 24–48](qnm_survey_robustness_3.md#f1-nonrotating-regression-and-lower-density-branch).
The generated EOS table MD5 was `672a8a1fbbd060f0ac746c7d63fa1c2d`.

Driver and input live in `/private/tmp/grass-qnm-landing.GcxH0l/f1`. Link `check_f1.f90`
with the Release CI library (`-I<build>/ci_mod -O3 -march=native -ffree-line-length-none`,
Accelerate and FFTW). From the driver's directory, with the fixture EOS in `eos/`
and `Cont/` and `Res/` present, the recorded invocation was

```sh
/usr/bin/time -l env VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 GFORTRAN_UNBUFFERED_ALL=1 \
  ./build/check_f1 f1.nml
```

`l4.f1.log` records exit 0, 254.21 s wall, 252.53 s total CPU and 2,644,426,752 B peak RSS.

## Resources and retained evidence

GNU Fortran 15.2, Release `-O3 -march=native`, Accelerate and FFTW.
Builds used two jobs; tests ran serially with one BLAS thread and the suite lock.
RSS estimates used the prior measured 0.6–1.5 GB for 201×6 and a 3.8 GB bound
for the 401×8 class. At 401×8, roughly 32k unknowns × 45 complex trial vectors ×
16 bytes is 23 MB for the vectors, with the block operator and its factors dominating.

| Run | Wall (s) | User + system CPU (s) | Peak RSS (GB, decimal) |
|---|---:|---:|---:|
| Pinned dev, four root rows and fixtures | 113.38 | 112.47 | 0.234 |
| Replay, eight rows and fixtures | 295.51 | 291.89 | 2.183 |
| Rule F analytic probe | 0.35 | <0.01 | 0.008 |
| Rule F legacy sampled regression and fixtures | 165.21 | 164.55 | 0.222 |
| 201×6 archived sampler | 75.05 | 74.29 | 0.566 |
| 201×6 CI and fixtures | 105.66 | 104.75 | 0.892 |
| 401×8 F1 | 254.21 | 252.53 | 2.644 |

Retained `/private/tmp/grass-qnm-landing.GcxH0l` contains the plan, source drivers,
namelists and timed logs. Removed 48,472 KiB of this lane's build trees, binaries,
baseline checkout copy and scratch equilibrium output. `l5.cleanup.log` lists
the sizes. The pre-existing worktree `build-base/` is outside that cleanup.

## Open items

- Stable axis 0.80 H3 remains unassigned in the archive. Largest tested overlap
  near the candidate was 0.64259 against 0.70. The three archived low leaves are
  [0.300000000, 0.770833333], [0.770833333, 1.241666667] and [1.241666667, 1.712500000].
  Their best refused estimate/tolerance ratios were 1.018, 1.504 and 2.941.
  Reopen when a stable rotating census needs H3 or these intervals certified.
  [Archived axis 0.80 evidence](qnm_survey_robustness_3.md#f4-stable-axis-080-archived-log-only)
- The tabulated-EOS Im ω artefact remains unresolved. For SLy_SR, |Im ω| fell
  61.3% over 201→401 and was still 2.91e-3 at 401. The continuum imaginary part
  and the full-band Rule F response for tabulated EOS remain unverified. Reopen
  when tabulated-EOS imaginary frequencies inform a physical conclusion.
  [Tabulated-EOS evidence](qnm_survey_robustness_2.md#b2-one-f-seed-at-each-grid-and-pencil-only-801)
- The 60 s physical budget remains open. This F1 run needs a 4.24× reduction in
  total wall time. At 192 calls the budget allows at most 0.313 s per call before
  setup. Optimisation belongs to a separate step, with the six-root and completeness
  bars kept for comparison. Physical rotating surveys and rays use archived results.
