# Test assertions that passed on NaN

_2026-11-22, detached worktree `GRASS.wt/nan_assertions`, base dev 2ba29dd. Test code only: no production source, pin or
tolerance changed. Committed on that head only; bringing it to dev needs the owner's approval._

## Cause and fix

`tests/unit/test_utils.f90:9,26` (unfixed) failed a check on `x > tol`, which is false for every NaN. Now:
`.not. (x <= tol .and. ieee_is_finite(tol))`, in both helpers.

| Input | Before | Now |
|---|---|---|
| NaN expected, actual or tolerance | pass | fail |
| Equal infinities, same sign | pass | fail: "near" has no meaning there; test them with `assert_true(x == inf)` |
| Infinite expected (relative helper) | pass | fail |
| Infinite tolerance | pass | fail (no caller passes one) |
| Finite cases, including equality to the tolerance and zero tolerance | unchanged | unchanged |

- [M] `tests/unit/test_assertions.f90`, 34 checks: 16 fail on the old helpers, 34 pass now (-O0, -O2, -O3, Debug, ctest,
  `tests/Makefile`). Its "FAIL: deliberate:" lines are the expected ones.
- [M] In a real test: a NaN planted in "NaN rejection clears density" (`test_bh_toroid_updates.f90:95`) exits 0 with
  34 passed on the old helpers, exit 1 now.

## Newly failing checks: none

- The change can only turn a pass into a failure, so a clean run needs no baseline.
- [M] All 22 registered rows whose program calls either helper (182 calls in 19 files), 1 thread, Release and Debug
  (`-finit-real=nan`): all exit 0 and print no unexpected FAIL line. The logs were searched, because an exit code alone
  would miss a failure in a regex-judged row.
- [M] Combined export (dev + d02pcf fix 96a1d73 + the inertia and traceT patches + this): the same rows pass, with
  `test_d02pcf` and the two inertia assertions (26 / 26 in the static-tide rows); of five regression rows, the three GR
  ones fail only on the known `Slow rot. I` pins.
- Not run: the unregistered static-tide modes (`801`, `low-compactness 801`, `diagnose`, `six-field`). Their main
  values already pass a finiteness check first. Reopen when one is registered.

## Other comparisons that pass on NaN (reported, not changed)

> Update 2026-11-22, [nan_gates.md](nan_gates.md): items 1-4 are fixed in the tests, except where production drops the
> NaN first. Of the 84 candidates 69 are real and 15 false. The scan also missed some: test_eos :205, :206, :277 are
> not guarded (their finiteness check runs after the maximum has lost the NaN). Item 5 is unchanged.

1. **max / maxval of errors.** [M] gfortran 15.2 at run time, -O0 to -O3: `max` drops a NaN in either argument order,
   an accumulated maximum of only NaNs stays 0, `maxval` drops it unless every element is NaN. (With constants folded at
   compile time -O3 can differ, so test this only with run-time values.) [M] Proven in a real test: a NaN planted in
   `test_eos.f90:198` leaves 87 of 87 passing. A lexical scan finds 84 such assertions in 20 files without a guard
   on the statement: [nan_assertions.tsv](nan_assertions.tsv). They are candidates, each needs a look.
2. **`if (x > bar) error stop`.** `tests/neutral/physical_f_mode_driver.f90:80,91,94` (velocity normalisation, T/W and
   Omega benchmarks) continue on a NaN.
3. **`tests/neutral/test_physical_f_mode.sh`.** [M] :41 accepts a completed run whose results are all NaN (it only
   looks for the markers); :22-26 accepts a refusal whose enrichment shift is NaN.
4. **`tests/check_regression.sh:33,58`** reads only the first number after "=". [M] A NaN in that field fails, but a NaN
   in a later field passes (binding energy, bracketed chi, second central-density column), and so does NaN before a
   unit whose digit equals the reference ("NaN g/cm^3" against 3). [M] Not a NaN but the same parser: a three-digit
   exponent (1.0+150) reads as 1.0 and passes against 1.0.
5. **Assertions never judged.** `test_static_tide diagnose` stops at :194 before `test_summary`;
   `test_static_tide_refinement_refused` is judged by a regular expression only, so failures before the refusal pass.
6. Clean: `assert_true` with `<=`, `test_gh_moments` `require`, `check_nonradial_block.sh` ([M] a NaN frequency fails).

## Correction

`records/core/d02pcf_nan_guard.md` (96a1d73) first said 190 uses in 21 files; that counted imports, definitions and
its own new test. It is 182 calls in 19 files. That test's comment "assert_rel_near passes a NaN" becomes stale once both land.

## Not verified

Linux, sanitizers, other compilers, the full ctest label set (rows that never call the two helpers cannot change:
`assert_true` is untouched; two sentinels were run).

## Evidence and resources

- `GRASS.wt/nan_assertions/scratch/nan_assertions_logs.tar.zst`, untracked, md5 22ffd8fd5536817e81784c9bbe7afc8d,
  round trip identical.
- [M] Peak RSS: builds 590 MB at `-j 2`, rows 996 MB.
- Registration sits two lines from the d02pcf lane's, so the two merge without conflict ([M] three-way merge, 0 conflicts).

Rollback: `git revert` of the commit that adds this file.
