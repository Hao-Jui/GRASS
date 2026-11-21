# IL potential QNM form certification

2026-11-21, detached base `8a04130`, GCC 15.2.0, Accelerate and FFTW, Release.

## Identity before production edits

The base's existing pointwise certificate supplied each converged complex frequency and ratio
(`ES25.17E3`). Reused the phase-3a N=1 K=100 model at central energy `2.0e15 g/cm³`, SDIV 401,
MDIV 21, 8 rays, `m=+2`, trials `(8,1)`, `[0.3,11.5]`, and equilibrium tolerance `1e-12`
(`il_phase3a.md:19–24,71–94,116–152,247`). Both use the explicit-band survey callback,
followed by the existing `root_at` reconvergence. The rotating survey covers the direct branch.

A disposable Fortran build relinked the base test driver against a scratch copy of the evaluator.
At the frozen frequencies it used the form eigenvector and the already-solved metric columns.
The quadrature evaluates the same three potential jets, reconstructed metric jets and closure flux
at each admitted fluid quadrature node as base. The ratio is max `|Δp/H|` over max `|V|`. Its
numerator uses the original `V + flux·grad(log uᵗ)/(Hs)` expression. Combining the columns before
the linear reconstruction uses one quadrature column and requires no additional factorization or solve.
See base `potential_qnm_mod.f90:627–716,1175–1193` and `potential_closure_mod.f90:184–196`.

`bash scratch/identity.sh` read the base `CERT_ROOT` rows and evaluated each root once.
`IDENTITY_MAX 11 1.19523743e-13` and `IDENTITY_MAX 15 6.21745083e-13`. All statuses were 0
with one metric LU per evaluation. Every gap passed the `1e-11` bar.

| Axis | Re ω | Im ω | Pointwise ratio | Form ratio | Relative gap |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1.00 | 1.661502057104 | 8.201080770e-04 | 1.459972790196082e-01 | 1.459972790196193e-01 | 7.6234e-14 |
| 1.00 | 2.486026767999 | 9.192383580e-08 | 1.105910949227910e-01 | 1.105910949227974e-01 | 5.7724e-14 |
| 1.00 | 3.573278896819 | 2.150877017e-04 | 7.293636970599773e-01 | 7.293636970600587e-01 | 1.1158e-13 |
| 1.00 | 4.857373590943 | 2.995269568e-07 | 6.018253188824864e-01 | 6.018253188824878e-01 | 2.3982e-15 |
| 1.00 | 5.379514283643 | 3.803979788e-06 | 6.476401830490430e-01 | 6.476401830490394e-01 | 5.6571e-15 |
| 1.00 | 6.788878969690 | 2.929493758e-07 | 5.365631382103537e-01 | 5.365631382103540e-01 | 4.1383e-16 |
| 1.00 | 7.128496201340 | -6.780573985e-06 | 6.562005676932814e-01 | 6.562005676932795e-01 | 2.8762e-15 |
| 1.00 | 8.583759670022 | 7.823882231e-07 | 5.180567389206308e-01 | 5.180567389206319e-01 | 2.1431e-15 |
| 1.00 | 8.839196900538 | 2.834943697e-05 | 6.733374497711050e-01 | 6.733374497711079e-01 | 4.2870e-15 |
| 1.00 | 10.318548250767 | -5.593150562e-06 | 5.037259306368597e-01 | 5.037259306368604e-01 | 1.5428e-15 |
| 1.00 | 10.526690748565 | -9.298241102e-06 | 7.050141269859016e-01 | 7.050141269859859e-01 | 1.1952e-13 |
| 0.88 | 0.694027507469 | 8.739738815e-06 | 1.445982439939279e-01 | 1.445982439939563e-01 | 1.9656e-13 |
| 0.88 | 1.382020795686 | 3.794450636e-07 | 1.288313606068224e-01 | 1.288313606068289e-01 | 5.0413e-14 |
| 0.88 | 2.219809088671 | 3.106939422e-05 | 7.202540327397694e-01 | 7.202540327397754e-01 | 8.3237e-15 |
| 0.88 | 3.236652196024 | 2.016274540e-07 | 4.674740567531757e-01 | 4.674740567531762e-01 | 1.0687e-15 |
| 0.88 | 3.812326965222 | -2.646359685e-06 | 5.333970571324312e-01 | 5.333970571324319e-01 | 1.2489e-15 |
| 0.88 | 4.584442504154 | 2.616402770e-07 | 7.157499379623815e-01 | 7.157499379623827e-01 | 1.7062e-15 |
| 0.88 | 5.301087308815 | 1.308124989e-05 | 4.344909356822559e-01 | 4.344909356822279e-01 | 6.4647e-14 |
| 0.88 | 5.900067037307 | 1.186048123e-06 | 8.108665253277171e-01 | 8.108665253282212e-01 | 6.2175e-13 |
| 0.88 | 6.752636393964 | -3.298549156e-06 | 3.674134622750764e-01 | 3.674134622751073e-01 | 8.4155e-14 |
| 0.88 | 7.218279177595 | 5.072735026e-07 | 7.564429161594831e-01 | 7.564429161594879e-01 | 6.3111e-15 |
| 0.88 | 8.209045633468 | 1.042839111e-05 | 4.494489154450447e-01 | 4.494489154450319e-01 | 2.8531e-14 |
| 0.88 | 8.580045760442 | 1.104565390e-06 | 6.630387282523571e-01 | 6.630387282523763e-01 | 2.8968e-14 |
| 0.88 | 9.651420066192 | -5.939807145e-06 | 5.124846464332751e-01 | 5.124846464332737e-01 | 2.5996e-15 |
| 0.88 | 10.105666659344 | 1.222362346e-05 | 4.595829431200711e-01 | 4.595829431201302e-01 | 1.2852e-13 |
| 0.88 | 11.176473487160 | -2.956166215e-05 | 5.176299227462604e-01 | 5.176299227462560e-01 | 8.5793e-15 |

## Implementation and callers

`evaluate_potential_qnm(..., pointwise=.true.)` selects the independent evaluation.
`solve_potential_qnm(..., pointwise_certification=.true.)` selects it for the final evaluation only.
The default IL certificate requests the condition estimate, band and reduced residuals, admission
margin and ratio from `evaluate_potential_qnm`, then classifies the returned metric as before.

- The reuse search `rg -n -i 'lagrangian.*max|sum\(flux\*.*grad_log_ut\)|grad_log_ut.*enthalpy' src tests records/qnm/il_algorithm_evidence -g '*.f90'`
  found the quadrature and reduction at base `potential_qnm_mod.f90:627–716`. The internal
  `project_pointwise` at `:633` takes trial columns at `:626` and the combined mode at `:739`.
  Both calls use the same closure, quadrature and reduction. The form ratio reuses the band solve
  at `:1218–1221` and the combined metric is also returned for classification.
- `rg -n 'call tally_search|subroutine tally_search'` found the existing counter at base
  `potential_qnm_mod.f90:1357–1366`. Its parameterized body at `:1404` serves the final call at
  `:1388` and all search callbacks at `:1423,1434,1447`. The final evaluator serves sampled and
  iterative roots at `:1357,1376`. The common eigenvalue and diagnostics helper serves both routes
  at `:584,628`. Direct survey evaluator calls are at `:248,252,339,343`.
- `rg -n 'call (evaluate_potential_qnm|solve_potential_qnm)\(' src tests records/qnm/il_algorithm_evidence -g '*.f90'`
  found external evaluator calls in `test_potential_qnm.f90:195,196,211–213,309,427,437,439,444,450,455,512,850,874,1035,1040,1048`,
  `test_qnm_sampled_roots.f90:174`, and archived `il_bench.f90:92` and `il_bench_mod.f90:1129`.
  The solver calls are in `test_potential_qnm.f90:123,245,247,441` and `test_qnm_sampled_roots.f90:78,80,113`.
  The CI pencil comparison selects pointwise at `test_potential_qnm.f90:196`; the ratio assertion
  uses the first frequency at `:205–208` and the rotating refusal row is at `:1038–1047`.

## Mechanical reproduction

The base was exported with `git archive 8a04130 | tar -x -C scratch/base_src`. Each source tree
used `cp tests/CI/para_panel.f90 src/para_panel.f90`, `cmake -B build -DCMAKE_BUILD_TYPE=Release`,
and `cmake --build build --target test_potential_qnm neutral_polytrope_table -j 2` on base or
`cmake --build build --target test_potential_qnm test_qnm_sampled_roots -j 2` on the final tree.
`bash scratch/build_driver.sh {base,experiment,refusal,final}` relinked the `test_potential_qnm` driver.
`survey` adds full-precision `CERT_ROOT` rows. `cert_seeded` calls `root_at` for one supplied seed.
`cert_identity` evaluates the form ratio at the frequencies read from the base `CERT_ROOT` rows.
`cert_condition` requests the condition estimate, band residual, margin and ratio off corotation.

From `scratch/run`, the locked survey commands were `../driver_base ../sphere.nml survey` and
`../driver_base ../axis.nml survey`, repeated as `../driver_final` for the final tree. The comparison
used `awk -v expected=11 -f ../compare.awk ../logs/base_sphere.log ../logs/final_sphere.log`
and the same with `expected=15` and `axis`. The fixture `neutral_N1_K100.dat` was generated under
`scratch/run/eos` with the base `neutral_polytrope_table` and `tests/neutral/N1_polytrope.nml`.

The recorded flat-metric refusal `ω r_e = 0.9 + 1i` (`fullgr_qnm_lane2.md:154–165`) returned status 0
and `rcond=5.53707e-10` on the 201×4 base IL stellar setup. The 201×6 damping probes at the same real
part returned status 0 for `Im(ωr_e)=1,2,3,4,6`. On the axis-0.99 CI model at 201×6, `m=+2`,
`../driver_refusal ../refusal_rotating.nml cert_condition` then found a base-refused frequency
`ω = -m Ω + i 1e-9/r_e = -0.3420768090958489 + 3.882092876541670e-9 i` within six minutes.
The base `CERT_CONDITION` row printed status 4, one LU, `rcond=6.5415685100e-15`,
margin `3.4868937514e-8`, and `NaN` for the ratio. The cutoff is `64ε=1.4210854715e-14`
(`perturbation_grid_mod.f90:394–399`).

## Final gates

G1/G2 all 26 root frequencies matched the base exactly at `ES25.17E3`, with the same status (0),
node counts and printed Lorenz/TT classification. `CERT_MAX` reports maximum relative gaps below.
Every final root used zero pointwise LUs. The maximum band residual was `1.903e-10`, the maximum
reduced residual `1.082e-15`, the minimum rcond `1.799e-7`, and the minimum margin `0.04035`.

| Axis | Roots | ω | Lagrangian ratio | Lorenz | TT | rcond | Margin |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1.00 | 11 | 0 | 1.1952e-13 | 1.4300e-11 | 3.5537e-11 | 3.8936e-12 | 0 |
| 0.88 | 15 | 0 | 6.2175e-13 | 1.4306e-10 | 2.0300e-08 | 1.0863e-12 | 0 |

G3 the final CI `PQNM_CONDITION` row gave status 4, one LU, `rcond=6.5417288296e-15`, and
margin `3.4868937514e-8`. The assertion also verified positive admission margin and nonfinite ratio.

G4 `bash ../seed_pair.sh` compared `PQNM_ROOT`, `PQNM_RESIDUAL`, `PQNM_CLASSIFY`,
`PQNM_COEFFICIENTS` and `PQNM_NODES` on the sphere. Base and final with
`pointwise_certification=.true.` matched byte for byte (`cmp`, 651 bytes each).
Both SHA-256 digests were `ff7bceb631355747b6f24b8099789b845298a893ce09cec370c5c42a67826d87`.

G5 paired 401×8 seeded roots ran base then final under one lock per batch. The seeds were
`1.6631615 + 8.2082e-4 i` and `0.694721534977 + 8.7484785531e-6 i` from the phase 2 and 3a
f-mode frequencies. `PQNM_SOLVER` times the root including classification, excluding setup.

| Axis | Root wall s, base → final | Evaluations | Form LU, base → final | Pointwise LU, base → final | Process CPU s, base → final |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1.00 | 8.0460 → 6.1493 | 4 → 4 | 3 → 4 | 1 → 0 | 11.93 → 10.04 |
| 0.88 | 7.9269 → 6.0797 | 4 → 4 | 3 → 4 | 1 → 0 | 12.62 → 10.75 |

G5 survey counts (samples, certificates, floor calls, survey LU, floor LU) were unchanged at
`33 21 0 54 0` and `43 24 0 67 0`. Whole survey plus reconvergence wall/CPU (s) went from
129.29/128.56 to 108.22/107.84 on the sphere and 165.69/164.91 to 139.46/139.01 at axis 0.88.

G6 `ctest --test-dir ../g6 -V -j 1 -FS '^(NeutralEOS|OutputDirs)$' -R '^test_(potential_qnm(_survey|_rotating)?|qnm_sampled_roots)$'`
passed all four tests (`test_qnm_sampled_roots`, `test_potential_qnm`, `test_potential_qnm_survey`,
`test_potential_qnm_rotating`), with 28, 24, 10 and 38 assertions passed respectively. The scratch
copy of the CTest manifest redirected only the working directory to the prepared fixture.

## Resources and scope

The shared lock serialized builds and runs over 31 minutes, with one BLAS thread and `/usr/bin/time -l`.
Measured peak RSS was 989,544,448 B across the surveys versus the 0.7 GB prior estimate and 10 GiB cap.
Identity wall/CPU was 21.19/20.90 s and 28.04/27.90 s, at most 677,347,328 B RSS. CTest used
80.92/80.46 s and 321,863,680 B. No swap-outs were added during the measured runs.
Harness recovery fixed the watchdog shell syntax, stopped editing the queued wrapper in place, and
added `build/mod` to resolve `test_utils.mod`. Full CTest remains for the dispatcher. Coverage is limited
to the N=1 models and direct `m=+2` bands above, plus the existing linked CI tests.
