# NaN-blind test gates: fixed in the tests, three rows still blind through production

_2026-11-22, detached worktree `GRASS.wt/nan_gates`, base 84f8b51 (parent dev 2ba29dd). Tests and docs only:
no production source, pin or tolerance changed. Landed on dev 2026-11-22 as 4499544 and c95e40e (lanes e4d6f36, ff6af8e), after 42e75da (84f8b51)._

## What changed

| Gate | Before | Now | Failing-first check |
|---|---|---|---|
| `tests/check_regression.sh` | NaN in a later field passes; `1.0+150` reads as 1.0 | non-finite text in any field of a referenced line fails; exponent read in full | `test_regression_gate.sh`: 11 of 16 fail on the old parser |
| `tests/neutral/test_physical_f_mode.sh` | completed runs and refusals with NaN results pass | both fail | `test_physical_f_mode_gate.sh`: 7 of 11 fail on the old script |
| `physical_f_mode_driver.f90:81,91-98` | `x > bar` continues on NaN | negated `<=` | five planted cases: exit 0 before, exit 1 now |
| maxima that tests judge | `max`, `maxval` drop a NaN | `max_or_nan([ ... ])` in `test_utils.f90`, 104 call sites | `test_assertions`: 11 of 54 fail with `maxval` as helper |

- Two traps: macOS awk evaluates `NaN <= bar` as true, so the shell gates judge the text (`tests/numeric_fields.awk`);
  mapping a NaN to +Inf would pass every lower-bar control, so the helper returns NaN.
- The search for an existing body of `max_or_nan` found only finiteness predicates (`state_arrays_finite`,
  `finite_block`); none returns a maximum.

## The 84 candidates

Verdict per candidate and per site: [nan_gates.tsv](nan_gates.tsv).

- [M] 69 real, 15 false positives. Of the real ones 68 are fixed here; one is open (next section).
- [M] The lexical scan also missed `test_eos:205,206,277` (labelled guarded, but blind), `test_qnm_surface_moments:198`,
  `test_qnm_band_survey:265,268` and further judgements fed by `row_gap` and `window_residual`. All fixed.
- [M] A NaN planted at each of the 104 sites: 100 passed before and fail now; 4 failed some checks before and fail more
  now. Two of the sites need the opt-in `ladder`, two a single NaN, and two (`test_potential_qnm:564`,
  `test_qnm_pointwise:562`) their branch forced in a scratch copy, because no registered row reaches them.
- Denominator scales, regularisers and maxima that are only printed keep `max` / `maxval`.

## Still NaN-blind, because production drops the NaN first (found, not changed)

_Since fixed on the detached head of `GRASS.wt/nan_production` (not on dev), with a check per site and an audit of the
other leads below: `nan_production.md`._

Each was run on a scratch copy with a NaN planted at one point. The planted copies never entered `src/`.

| Production | Test that still passes | [M] observation |
|---|---|---|
| `qnm_tensor_grid_mod.f90:632-644`, degree guard `quadratic_block_terms` | `test_qnm_block_sweep:106` | NaN at the held-out evaluation: status 0, gap 4.218e-16, exit 0. NaN in a fitted node: status 0 and the same gap; only the neighbouring :107 catches it now |
| `displacement_qnm_mod.f90:1047,1108`, `local_rows` | `test_m0_rotating_qnm:108` | residual NaN at one node: 24 passed, rows 4.832e-15 / 2.232e-15 |
| `axisymmetric_neutral_mod.f90:698-699`, baryon and Delta j residuals | `test_m0_rotating:231` | row NaN at one node: 22 passed, residual 4.0491e-16 |

- The plants show that these maxima lose a NaN. They do not show that a production run creates one there.
- Same form, not run: `axisymmetric_neutral_mod.f90:255,264`, `stationary_f_mode_mod.f90:385`,
  `potential_qnm_mod.f90:348,362,1530,1603`, `qnm_mode_mod.f90:797,1379,2289`.
- Checked and not reported as a bug: the `>` tests in `neutral_constraint_mod.f90:239-243`. The solver refuses
  non-finite residuals first (`stationary_f_mode_mod.f90:259-261`); read in code, not run.

Also open, outside the three gates:

- `test_dirac_qnm.f90:99-100`: `.not. any(...)` reports "no root in the empty band" for a NaN root ([M] in a small program).
- The regression gate still compares only the first field by value. Pinning the later ones needs new tolerances
  (chi is printed F7.4), which is the owner's decision.

## Newly failing checks: none

- [M] Selected rows, 1 thread: 43 on base and 45 on the fix in Release, 14 on the fix in Debug. All exit 0 with no
  unexpected FAIL line.
- [M] Old and new parser give identical output and exit codes on 28 stored real properties / reference pairs.
- [M] The driver's finite output is byte-identical (result, defect and coefficient lines).
- Printed test diagnostics are not all bit-identical. Three rows differ: a wall-time field (`test_dirac_qnm_spectrum`);
  `TAIL_FIRST_LAW` 1.1e-16 to 5.8e-17 and 0 to 4.4e-17 (`test_eos`, identical with `-ffp-contract=off`); a spectrum gap
  3.94e-16 to 3.45e-16 (`test_qnm_band_survey`, identical at -O0; base alone varies 3.37e-16 to 3.94e-16 between flag
  sets). All are rounding or timing, far below their bars.

## Not verified

Checked at landing: [M] the full ctest set on the merged tree (over dev 371cb34, later commits docs only), Release,
1 thread: 71 of 71 pass, 0 unexpected FAIL lines, 650.7 s. Log `GRASS.wt/nan_landing/scratch/nan_landing_ctest.log.zst`,
untracked, md5 c868cee27b0e5c65e4235cc6e9a459c0.

Linux and other awks, sanitizers, other compilers, the whole `make test-neutral-physical` target (its new
line was run on the CMake-built driver), opt-in modes other than `ladder` and the forced branches.

## Evidence and resources

- `GRASS.wt/nan_gates/scratch/nan_gates_logs.tar.zst`, untracked, 176 KB, md5 45890bac3548dff75e1648452e630e92, round
  trip identical. Rebuild: the scripts are in the archive.
- [M] Peak RSS: builds 577 MB, rows 2.02 GB, opt-in ladder 2.88 GB, driver 367 MB. No swap growth.
- Scratch build trees remain in that worktree; nothing was deleted.

Rollback: `git revert` of the commit that adds this file.
