# Production maxima that dropped a NaN: proven sites fixed, audit verdict per site

_2026-11-22, detached worktree `GRASS.wt/nan_production`, on dev d4909a1. NOT on dev: landing needs the owner's approval.
Line numbers are those of dev d4909a1. Follows `nan_gates.md`._

gfortran 15.2 `max` drops a NaN in either order, `maxval` unless every value is NaN; `min` and `minval` do the same,
`norm2` propagates it ([M] run-time probe).

## Rule used

A site is changed only if (a) a non-finite value was shown to reach it past every upstream check and (b) the solver then
still reported success or a finite residual. Evidence classes:

- **input**: an unmodified library call with admitted finite inputs produces it.
- **contract**: an upstream refusal returns NaN and the caller ignores its status.
- **overflow**: the producer returns success with a non-finite value for finite inputs near 1e150 to 1e308.

A plant shows (b) alone and is never counted as (a).

## The three sites of nan_gates.md

| Site | Can a NaN get through? | Check that fails before | Now |
|---|---|---|---|
| `qnm_tensor_grid_mod.f90:632-640`, degree guard | yes, input: the assembly is the caller's, its entries are not checked here | `test_qnm_block_sweep`, 4 planted assemblies: 3 accepted with status 0, gap 4.218e-16 | all 4 status 6, gap NaN |
| `displacement_qnm_mod.f90:1047,1108`, `local_rows` | yes, overflow: rows 3-4 after the local solve are not rechecked | `test_m0_rotating_qnm`: finite inputs, status 0, row defect NaN, reported 1.000 / 1.000 | reported NaN |
| `axisymmetric_neutral_mod.f90:696-700`, baryon, Delta j and the `cycle` | yes, contract: refused rows are NaN | `test_m0_rotating_nan_{baryon,delta_j,refused}`: full test passes the planted value, residual 4.0491e-16 | status 4, "non-finite residual or defect" |

**The `cycle` could hide a point.** Background, geometry and c_s^2 at an active point have already passed the same
checks, so the rows can refuse there only for a non-finite mode, jet or metric value: exactly the point that must not be
skipped. Skipping removed it from both maxima and from the Euler and surface sums; if every point refused, all these
defects would read zero. The line is deleted: a refused row is NaN by the contract `test_axisymmetric_fluid_rows` pins.
[M] 30 admitted extreme-radius solves gave 0 refused points without a plant, so no real run is known to have hit it.

The neutral rows have no public input that reaches them, so `tests/neutral/plant_neutral_nan.cmake` builds a test-only
copy of the module with the value planted. It stops the build of that test if an anchor line changes.

## Audit: changed

| Site | Evidence for (a) | (b) before, then after |
|---|---|---|
| `axisymmetric_neutral_mod.f90:264`, metric residual | contract: the final tangent's status is discarded, a refusal is all NaN ([M] status 3) | planted refusal: passes / status 4 |
| `:618-619`, `:225`, gradient guard (`min`) | **input**: Omega denormal, no dragging gives 0/0 at every node | status 0 with minimum 1.798e308 / status 1 |
| `:731`, euler_residual | follows :698 | drops / NaN |
| `stationary_metric_mod.f90:99`, matrix scale | **input**: third potential = 400 overflows the metric, a partly NaN LU | status 0 / refused (`test_stationary_metric`) |
| `qnm_mode_mod.f90:2541,2545`, Lorenz ratio | **input**: omega = 0.9+4i overflows exp(-lambda r_*) on outer nodes | finite 1.5125 without those nodes / NaN (`test_qnm_tensor_grid`) |
| `qnm_mode_mod.f90:2296` (feeds :1556), rational fit | **input**: barycentric 0/0 on small-integer data, 156 of 19545 accepted fits | public survey: gap 0 or 1.1e-16 in 89 of 16807 cases / no fit |
| `qnm_mode_mod.f90:1512,1524,1540`, held-out guard | **input**: 24 of 16045 accepted finite fits are NaN at a held-out node | planted: window accepted / falls back |
| `potential_qnm_mod.f90:362,364`, reflection check | overflow: finite pencils of 1e160 pass the eigen-solve, the gap is Inf/Inf | planted 1e160: status 0, gap 0 / status 6 |
| `potential_qnm_mod.f90:1530,1603`, form gap | overflow: closure returns success with non-finite flux or source, 12706 of 824676 extreme inputs | planted: 24 passed / form refused |
| `potential_qnm_mod.f90:1181`, Lagrangian ratio | same closure output | planted: 0.1460 reported / NaN |

Only the gradient, Euler-matrix, classifier and rational-fit rows arise from inputs without overflow of the data
themselves. None was seen in a registered production or test run.

## Audit: leads left unchanged

| Lead | Verdict | Evidence |
|---|---|---|
| `axisymmetric_neutral_mod.f90:255` | cannot | GMRES returns 0 only for residual <= tolerance; NaN right-hand side gives info 3 at all three tolerances tried |
| `stationary_f_mode_mod.f90:385` | not shown; a checked path | the velocity-gradient solve refuses a non-finite du; 0 of 668250 accepted extreme inputs gave a non-finite residual |
| `potential_qnm_mod.f90:348` | cannot | both Gram matrices are checked finite; their difference has no NaN (1e6 extreme pairs: 0) |
| `qnm_mode_mod.f90:797` | not shown | with finite sample norms the DCT and Clenshaw values are finite; 0 non-finite operands in the completed scans |
| `qnm_mode_mod.f90:1379` | cannot | it reads best residuals, stored only after the finiteness exit at :2290 (499739 confluent fits: 0) |
| `qnm_mode_mod.f90:2289` | cannot | the next line is that finiteness exit |

## Rest of `src/`: same form, read in code and not changed

- Protected by a finiteness check on the operand: `perturbation_grid_mod` band, block and spacing maxima,
  `f_mode_continuation_mod:38-56`, `block_row_scale`, `neutral_constraint_mod:240,321` (status first), the JFNK step test,
  `bh_toroid/solver_mod:245-253,368` (fields and targets validated), the Muller spread.
- Cannot or fail closed: `eos_mod:112` (`.not. dle > 0`), the Laurent test and survey floor (all norms go non-finite
  together), `gh_moments_mod:110` (each fit is checked; a one-sided quad overflow was not found).
- Reported only under `if (.false.)`: the Chebyshev fit maxima in `analysis_mod:413` and `spin_integration_mod:590`.
- Clamps, scales, regularisers and values that are not guards or residuals keep `max` and `min`.

## Found, not fixed (reported as follow-ups)

- `rotation_solver_mod.f90:132` drops a NaN field change from the convergence measure, and :78 leaves the loop on a NaN
  `dif`. Read in code, not run. Propagating at :132 alone would end the loop sooner, so both need one ruling.
- `regrid_mod.f90:62`: [M] a restart with a NaN in its grid is accepted with ierr 0. The fix is a refusal in the reader.
- `qnm_mode_mod.f90:758` does not recheck scaled samples; [M] on overflow `zggev` at :936 does not return (over 3 s,
  stack in ZGGHRD).
- `dirac_qnm_mod.f90:167` tests `== huge` only, so a NaN or infinite omega^2 is not refused; `qnm_mode_mod.f90:737`
  omits a non-finite held-out difference by an explicit test; `stationary_metric_mod.f90:111` passes a NaN rcond.

## Second defect, exposed by the gradient check and fixed

[M] On unchanged dev, with a finite refusal (gradient bar raised), the next solve aborts with "Attempting to allocate
already allocated variable 'e_gsm_cache'". Cause: `axisymmetric_neutral_mod.f90:156` allocated the workspace and the six
refusals at :190-225 return without `release()`. Discriminated from the denormal input by that finite run. The
allocation now follows those refusals; the residual evaluation allocates its own, as for its other callers.

## Helper and functions added

No new body in `src/`: `max_or_nan` moved from `tests/unit/test_utils.f90` to `toolkit_mod`, and the tests use that one.
Searched `src/` by operation (`finite`, `nan`, `maxval`): `state_arrays_finite`, `finite_block`, `geometry_finite`,
`valid_pencil` and `block_row_scale` are predicates, none returns a maximum. The rational fit reuses `ieee_is_finite`.
Test-only: `overflowing_rows`, `classifier_overflow`, `planted`.

`test_dirac_qnm:99-100` now requires finite roots before it reports an empty band.

## Validation on this tree (dev d4909a1 + the fix), Release, 1 thread

- [M] 63 rows in the arithmetic reach (qnm, neutral, perturbation, the gates, the five equilibrium regressions,
  `test_d02pcf`, the four planted rows) and 2 fixtures pass; 0 unexpected FAIL lines; 680.5 s; peak RSS 1.74 GB.
- [M] Debug (`-fcheck=all`), the touched rows: `test_assertions`, `test_stationary_metric`, `test_qnm_tensor_grid`,
  `test_qnm_block_sweep`, `test_m0_rotating_qnm` and the four planted rows pass.
- [M] Printed output against unchanged dev (eb8afbc, same code as d4909a1 outside the d02pcf integrator), 58 common
  rows: 32 identical; 20 differ in timers or in the new checks' own lines; 3 in values, all at rounding level:

  | Row | Largest change | Cause, shown |
  |---|---|---|
  | `test_potential_qnm_rotating` | Im omega 3.4174182456785e-4 to ...858e-4 (2.1e-12) | `potential_qnm_mod` alone moves it, and of its edits only :1530. Both compiled with `-ffp-contract=off`: identical (...797e-4). Codegen of fused multiply-adds |
  | `test_nonradial_block_rotating` | Im of 22 modes, at most 4.4e-6 relative (6e-9 Hz) | same module; without contraction the properties files are byte-identical (md5 0c2e57dd). Dev's own `-O3` against no-contraction spread is 7.8e-5 |
  | `test_qnm_band_survey` | a reported split-fit gap 5.270602e-14 to 5.265735e-14 | `qnm_mode_mod` alone, of its edits only the fit refusal at :2296, which never fires in that run (instrumented: 0 times). At `-O0` both give 5.183140e-14. Optimisation codegen |

  The three rows pass and every pinned value holds.
- [M] Speed, `test_potential_qnm` survey, three alternating pairs: setup 1.755-1.770 s dev, 1.755-1.760 s fix; survey
  8.09-8.30 s dev, 8.10-8.11 s fix.
- [M] `tests/Makefile` against the CMake library: `test_assertions` 54 of 54. Not run on the Make route: the library,
  since dev's root Makefile lists `constraint_mod` before `spin_derivatives_mod` (a fresh `make bin/libgrass_ci.a` fails on
  dev as well); `test_stationary_metric` there fails on dev too (it runs in `tests/` and cannot open its Wolfram file).
- `test_dirac_qnm:99-100` is reached by no registered row (no tracked namelist sets `empty_band`). [M] With a band and a
  NaN root planted in a test copy: dev 0 failures of that check, now 1; without the NaN, 15 of 15 pass.

## Not verified

Linux, sanitizers, other compilers, the full ctest set, the rows outside the reach, the Make route of the library.
Rows ran during a sibling lane's suite run (load average 6 to 11), so walls are not timing evidence.

## Evidence

`GRASS.wt/nan_production/scratch/nan_production_logs.tar.zst`, untracked (scripts, probes, row logs, plants), 347 KB,
md5 696cbbf86052c6b660463a00584ab905, round trip identical. Build trees remain in that scratch folder (714 MB in all).

Rollback: `git revert` of the commit that adds this file and of the fix commit before it.
