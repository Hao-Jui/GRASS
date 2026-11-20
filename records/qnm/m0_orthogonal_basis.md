# Shifted Jacobi trials for the m=0 displacement

2026-11-20. Detached base `06c88059aba6a1bd85d8927b8de42e26f0d704d1`.
Evidence and disposable sources: `/private/tmp/grass-m0-orthobasis.DHfgRC`.

## Monomial baseline

401×8, N=1 K=100, central density 2.0e15 g/cm³, 21 background angular points.
`compare_gram` reuses `robust401/model_at.inc:1–18` and calls `prepare_displacement_qnm` in coefficient form.

```sh
cmake --build build -j 2 --target grass_ci_lib
cd /private/tmp/grass-m0-orthobasis.DHfgRC
/usr/bin/time -l env VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 GFORTRAN_UNBUFFERED_ALL=1 ./compare_gram
```

The four baseline conditions in the table below agree to three significant digits with
[F1](qnm_survey_robustness_3.md#f1-nonrotating-regression-and-lower-density-branch) and [A1](qnm_survey_robustness_2.md#a1-frequency-floor).
Zero pencil evaluations, 24.32 s wall, 24.02 s CPU, 3.058 GB peak RSS and zero swaps (`b1.log`).

## Basis and unit validation

For radial power p, use r^p q_j(r²) with
q_j(t) = sqrt[2(2j+β+1)] P_j^(0,β)(2t−1), in the convention P_j^(0,β)(1)=1.
The substitution t=r² turns r^(2p+2) dr into ½t^(p+½) dt. The unscaled squared norm is
1/[2(2j+β+1)], so the radial factors have unit norm. β=2k+3/2 in the radial family and
2k+1/2 in the polar family. The gradient leads retain their analytic values and ordering.

Reuse search: `rg -ni '\b(jacobi|plgndr|legendre_sequence|clenshaw)\b|three.term.{0,25}recurrence|orthogonal polynomial' src tests -g '*.{f90,inc,cpp,hpp}'`,
plus the same search in the scratch survey archive. The nearest body to `shifted_jacobi_sequence`
is `spectral_hub_mod.f90:13`, which returns P_n and P_(n−1) at β=0, with a separate derivative
formula at :36 singular at the endpoints. The new recurrence carries all orders and derivatives
at the family-specific β. Angular evaluation retains `toolkit_mod.f90:367`.
Unit additions `check_displacement_trials` and `check_family` use the existing trial evaluator
and `gauss_legendre` (`spectral_hub_mod.f90:55`). `jacobi_monomial_matrix` uses the finite
hypergeometric series in quadruple precision for an independent coefficient representation.
`rg -ni '(monomial|power).{0,60}(coeff|basis)|basis.{0,36}(convert|transform)|triangular.{0,16}(basis|coeff)' src tests`
found no existing coefficient conversion.

Direct base m=0 calls in `displacement_qnm_mod.f90:140,155,769`, `axisymmetric_neutral_mod.f90:193,214`,
and the no-polar deferred check in `test_neutral_trial_functions.f90:35`.
Neutral enrichment embeds by family and j (`axisymmetric_neutral_mod.f90:65–82`, caller
`neutral_constraint_mod.f90:261`). Its seed uses the first monopole profile (`axisymmetric_neutral_mod.f90:538–552`).
Monopole exclusion drops the first `j_max+1` slots (`displacement_qnm_mod.f90:109–112,144–159`,
tests `test_displacement_qnm.f90:74,131`, `test_m0_rotating_qnm.f90:221`). The latter test lifts both
continuation vectors through the target basis (:85,156–178). The first polar coefficient in
`test_m0_rotating.f90:360–364` selects (j,k)=(0,1). Survey node reconstruction shares the pencil basis
(`displacement_qnm_mod.f90:804`). Archived overlap lifts the monomial reference coefficients
(`robust401/floorrule3/qnm_survey_driver.f90:194–212,324–346`).

Nonaxisymmetric callers `potential_qnm_mod.f90:96`, `stationary_f_mode_mod.f90:148,363`, and the scalar trial unit checks.
IL (8,1) condition 1.2e14, or 8.6e13 with diagonal scaling ([algorithm record](qnm_algorithm_research.md), line 178).

`git grep -n -I -e '# trial coefficients:' -e neutral_reference_file` and the m=0 metadata search found
zero tracked untagged m=0 inputs. The existing dispatch reference is m=2, and the five `branch3-*.nml` files
under `records/neutral/physical_fmode_evidence/runs/` are m=3. Shooting forwards the path
(`physical_f_mode_driver.f90:47–49`). Dispatch accepted the shared m=0 writer/reader tag and refused absent
or unknown tags with the basis-change message.

`cmake --build build -j 2 --target test_neutral_trial_functions test_neutral_dispatch` then
`./build/tests/test_neutral_trial_functions` gave 250 passes in 0.18 s, 0.010 GB peak RSS (`b2-unit.log`).
At (16,3), max relative span errors 6.456579e-15 and 7.926766e-16, flat Gram error 3.919087e-14,
centred radial and angular slope errors 1.961445e-8 and 1.182758e-10. All trials and slopes finite at r=4
with (16,16), the centre and the axes.

## Landed stencil at 401×8

Same backgrounds and coefficient-form closure as the baseline. The scratch module exposes
`qnm_survey_context` and `measure_survey_floor` (`qnm_mode_mod.f90:900–928`). All eight
survey setups succeeded. Each entry was measured once, with five true calls per floor.

```sh
cd /private/tmp/grass-m0-orthobasis.DHfgRC
/bin/zsh ./build_b3.zsh
/usr/bin/time -l env VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 GFORTRAN_UNBUFFERED_ALL=1 ./measure_displacement_basis
```

| Axis ratio | Set | Monomial cond₂(G) | Shifted Jacobi cond₂(G) |
|---:|---:|---:|---:|
| 1.00 | (5,0) | 2.56776222014514e7 | 6.05054316024602e2 |
| 1.00 | (8,0) | 8.64490713897482e11 | 1.78821413568625e3 |
| 1.00 | (12,0) | 4.859e16 | 4.32239455973813e3 |
| 1.00 | (16,0) | — | 7.88113076988607e3 |
| 0.80 | (5,2) | 2.20684951818370e11 | 1.08902271758414e7 |
| 0.80 | (7,2) | 2.78439370132270e14 | 2.32815053791998e8 |
| 0.80 | (8,2) | 9.870e15 | 9.20083328744697e8 |
| 0.80 | (8,3) | 2.282e17 | 1.85518643095199e10 |

The monomial conditions beyond B1 come from [the 401×8 follow-up](qnm_survey_diagnosis.md#4018-follow-up-2026-11-20),
line 177, and [the rotating survey](qnm_survey_robustness.md#axis-080), line 48.

| Axis ratio | Set and basis | n(0.6) | n(3.0) | n(7.1) | n(10.5) |
|---:|:---|---:|---:|---:|---:|
| 1.00 | (8,0) monomial | 7.75914e-13 | 1.15323e-13 | 7.75274e-12 | 2.15158e-8 |
| 1.00 | (8,0) Jacobi | 7.00942123769385e-13 | 1.67955131128446e-14 | 2.13599126246998e-14 | 1.89682894256392e-14 |
| 1.00 | (12,0) monomial | — | — | — | — |
| 1.00 | (12,0) Jacobi | 7.17480958163663e-13 | 2.09051912193495e-14 | 2.14039109107943e-14 | 2.10275760303686e-14 |
| 0.80 | (5,2) monomial | 5.06438e-10 | 1.26688e-14 | 1.33530e-11 | 4.83171e-9 |
| 0.80 | (5,2) Jacobi | 4.39837936152810e-13 | 1.09521933895389e-14 | 4.74333571903639e-12 | 3.62763845206008e-12 |
| 0.80 | (8,3) monomial | — | — | — | — |
| 0.80 | (8,3) Jacobi | 2.79617892117191e-10 | 2.05477869868630e-14 | 2.73726677498007e-10 | 2.60346204200322e-11 |
| 0.80 | Jacobi (8,3) / monomial (5,2) | 0.552127 | 1.62192 | 20.4993 | 0.00538828 |

Monomial floors are from [F1](qnm_survey_robustness_3.md#f1-nonrotating-regression-and-lower-density-branch)
and [A1](qnm_survey_robustness_2.md#a1-frequency-floor). Missing comparators are marked —.
`b3.log` records 80 true calls, 169.82 s wall, 169.29 s CPU, 3.475 GB peak RSS and zero swaps.

Initial STOP B3. The `(8,3)` Gram condition exceeded 1e10 by 1.855× after a 1.23e7-fold improvement.
Its ω=7.1 floor exceeded 4.00590e-11 by 6.833×. The other three anchors passed. The dispatcher
retained the basis and waived both limits for continuation. The physical Gram retains angular,
density, metric and surface weights beyond the flat radial normalization.

## F root identity

The dispatcher retained the basis and waived the B3 limits for continuation.
`/bin/zsh /private/tmp/grass-m0-orthobasis.DHfgRC/run_b4.zsh` uses the landed
displacement survey closure and `muller_qnm_root` (`qnm_mode_mod.f90:176`) at
relative tolerance 1e-12. Seeds were the archival roots and their relative
offsets ±1e-7. The spherical archive estimate 3.96401e-11 required one
monomial polish. The rotating archive estimate 6.82525e-10 passed its 4n
bar, so the [A2 root](qnm_survey_robustness_2.md#a2-one-stable-band-rerun) was reused.

| Axis / set | Monomial Re ω, Im ω | Jacobi Re ω, Im ω | Relative gap | 4n |
|:---|:---|:---|---:|---:|
| 1.00 (5,0) | 0.72529304480519552, −1.37036272022575e-6 | 0.72529304480522216, −1.37036272150766e-6 | 3.678e-14 | 2.34909e-12 |
| 0.80 (5,2) | 0.599849249860748, −3.64105478598857e-6 | 0.59984924976283538, −3.64105839536606e-6 | 1.63339e-10 | 2.02575e-9 |

Both pass. Five true calls per solve, 36.29 s wall total, 2.594 GB peak RSS.
Both Jacobi roots had pole/equator nodes 0/0. The spherical monomial solve
returned status 0 and last step 6.72e-14 before a scratch error in the optional
node probe. Its vector was unallocated on the call to `smallest_qnm_eigenvalue`
(`qnm_mode_mod.f90:110–122`). Allocation fixed the Jacobi probes. The
successful monomial polish was counted once without repeating the solve.

## Test reach and potential sentinel

`/bin/zsh /private/tmp/grass-m0-orthobasis.DHfgRC/run_b5.zsh` builds with `-j 2`
and runs the nine requested rows, the potential sentinel and two fixtures
under serial CTest. All rows passed initially except `test_displacement_qnm`.
Its seven failures followed a refused Cowling start. Two candidate causes
were eigensolve failure and a changed first dip with valid samples. The paired
`run_cowling_probe.zsh` logged 1/31 vs 24/31 monomial vs Jacobi eigensolve
refusals. `run_cowling_qz_probe.zsh` traced the refusals to `ZGGEV` (`INFO`
14–17, `qnm_mode_mod.f90:131`), with exactly real matrices and relative
asymmetry ≤2.02e-16. The existing `DGGEV` body `real_generalized_eigenpairs`
(`f_mode_continuation_mod.f90:148`) succeeded on all failed inputs.

The real spherical Cowling closure retries with that body on complex QZ
failure (`displacement_qnm_mod.f90:425–451`). No additional function.
`ctest --test-dir build -V -j 1 -R '^test_displacement_qnm$'` then passed
25/25 in 42.86 s. The Cowling root was 1.883383810699 and the Cowling
identity defect was 8.764e-16. The spherical survey's largest complex pin
gap was 1.32877e-14 against 1e-9. Zero pins moved. The two printed potential
roots (Cowling and outgoing) were byte-identical to the saved base library
(`cmp b5-base-roots.log b5-jacobi-roots.log`, 192 bytes).

## Rotating decision surveys

Axis 0.80, 401×8, stable background as above and band [0.3,11.6]. `run_b6.zsh a` uses the
landed settings `(7,2),(5,3),(5,2)` and `survey_qnm_band` once. Its scratch displacement module
exposes the setup for the node callback. The overlap body is the archived `mode_overlap`
(`floorrule3/qnm_survey_driver.f90:324–347`), using the original physical fields and weight.
Reference coefficients from `reference_vectors.dat` use the unit test's `jacobi_monomial_matrix`
and the triangular back substitution from `check_family`. Relative transform residual 9.630e-35.

| Survey | Selected | cond₂(G) | Floors at 0.6, 3, 7.1, 10.5 | Found | Largest H3 | Incomplete | Calls | Wall (s) |
|:---|:---|---:|:---|:---|---:|---:|:---|---:|
| [A2 monomial](qnm_survey_robustness_2.md#a2-one-stable-band-rerun) | (5,2) | 2.20685e11 | 5.06438e-10, 1.26688e-14, 1.33530e-11, 4.83171e-9 | 5/6 | 0.64259 | 3 | 60+324 | 715.46 |
| B6a Jacobi defaults | (5,2) | 1.08902271758414e7 | 4.39837936152810e-13, 1.09521933895389e-14, 4.74333571903639e-12, 3.62763845206008e-12 | 5/6 | 0.64258605 | 0 | 60+201 | 429.40 |
| B6b Jacobi forced | (8,2) | 9.20083328744697e8 | 1.57282714949543e-12, 1.02743710309707e-14, 1.01039687367399e-10, 2.43261002516768e-9 | 5/6 | 0.59832834 | 1 | 20+243 | 466.75 |

B6a status 0, 32 certified roots, 428.31 s CPU, 3.683 GB RSS, zero swaps (`b6a.log`). In F–H5 order,
strongest dominant overlaps 0.99872612, 0.85372790, 0.75447632, 0.64258605, 0.85333326, 0.82167910.
Only H3 missed 0.70. Its two highest overlaps were 0.64258605 at Re ω=5.8342586913 and 0.60719179
at Re ω=5.4749162139. The archived incomplete leaves were [0.3,0.770833333],
[0.770833333,1.241666667] and [1.241666667,1.7125].

`run_b6.zsh b` invokes the same landed routine once with just `(8,2)` in the scratch
candidate list. B6b measured its own four floors and applied the same Rule F. Status
`NEUTRAL_BRANCH_LOST`, 39 certified roots, one incomplete leaf [0.770833333,1.241666667],
465.99 s CPU, 2.769 GB RSS, zero swaps (`b6b.log`). Strongest dominant overlaps in F–H5 order
were 0.99879025, 0.85373511, 0.75397685, 0.59832834, 0.81430276, 0.75371298.
Only H3 missed 0.70. Its two highest overlaps were 0.59832834 at Re ω=5.4743097458 and
0.59824259 at 5.7558727478. The ω=7.1 floor was 2.52× the report-only screen 4.00590e-11.

`/bin/zsh /private/tmp/grass-m0-orthobasis.DHfgRC/run_flags.zsh` ran the detached
base's coefficient-form `(5,2)` setup once on the same background. It succeeded
with cond₂(G)=2.20684951818370e11 in 6.28 s (2.183 GB RSS, zero swaps).
`ieee-base.log:14` and `b3.log:38` both report `IEEE_INVALID_FLAG`,
`IEEE_DIVIDE_BY_ZERO`, `IEEE_OVERFLOW_FLAG` and `IEEE_UNDERFLOW_FLAG` at exit.

## Recommended survey parameters

For `qnm_survey_settings`, retain `spherical_trials = reshape([8, 0, 5, 0], [2, 2])`
and `rotating_trials = reshape([7, 2, 5, 3, 5, 2], [2, 3])` with Rule F.
Spherical `(8,0)` had lower floors than `(12,0)` at all four anchors, and `(5,0)`
had the lowest measured spherical Gram condition. The rotating defaults selected
`(5,2)` with zero incomplete windows. Forcing `(8,2)` gave a lower H3 overlap,
an incomplete window and 8.7% longer wall time. H3 remains unresolved on this model.
