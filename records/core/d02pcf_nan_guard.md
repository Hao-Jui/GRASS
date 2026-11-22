# d02pcf: the NaN guard that never fired

_2026-11-22, detached worktree `GRASS.wt/d02pcf_nan`, base dev 2ba29dd. Landed on dev 2026-11-22 as 38da782 and dd018cf
(lanes 96a1d73, 48f3367), owner's approval. Line numbers of the defect are those of the unfixed source._

## Cause

| Candidate | Observation | Verdict |
|---|---|---|
| `max` drops the NaN, `nag_compat_mod.f90:212` | traced: component 2 has err_i = NaN, err stays 0, at -O0 and -O3 | **cause** |
| `ieee_is_nan` folded or blind | true on that err_i at both levels; no fast-math flag in the build | refuted |
| The NaN never reaches err_i | it does | refuted |
| A NaN `t` / `tout` never enters the loop (:167), so :242 returns success | traced: dist NaN, loop not run, flag 2, 0 steps | **second cause** |

So a NaN slope was integrated to `tout` and returned with flag 2.

## Fix (`src/tool/nag_compat_mod.f90`)

- The guard tests the five stages and the step itself, not `err`: a non-finite step is retried at h/10.
- A non-finite `y` or `tout - t` (NaN, Inf, overflow) is bad input, flag 8. `step_count` is set before every return
  (the early returns left it undefined, and the caller prints it).
- A non-finite slope at `tout`, or over a zero interval, returns flag 6.
- Termination: a retry multiplies a finite h by 0.1, so it reaches HMIN = 1e-12 within 321 retries from the largest
  double; an accepted step counts toward MAX_STEPS = 200000. A finite `tout - t` is what keeps h finite: without that
  check, an infinite h times 0.1 would retry for ever once the guard works.

No function is added.

## Callers

`rg -i 'd02pcf|nag_compat'` over the tree: one caller, `moment_inertia` (`src/core/analysis_mod.f90:510`), reached from
`solution_properties` on converged models only (OneModel, MRcurve, the accepted shoot) and from `test_static_tide`.
It already turns flags other than 2 into `error stop`.

Does any run rely on the silent pass-through? None found:

- [M] 84 models at 1 thread (N1 and MPA1, seven densities, four axis ratios; scalar-tensor B 2-2.5e4; 51-1601 nodes),
  each on dev and on dev with the proposed Slow rot. I patch (`ec48f5d`): 67 solve, 0 give a non-finite result today,
  84 of 84 identical with the fix in both cases. The 17 others fail in the equilibrium solver, the same way.
- [M] 18 rows reaching `solution_properties` / `moment_inertia` plus sentinels, `-O3`, 1 thread: all pass, 12 properties
  files byte-identical, logs identical apart from timers and test numbering.

## Refusal paths

- [M] `tests/unit/test_d02pcf.f90`, 22 checks: 17 fail on the unfixed source, 22 pass with the fix at -O0, -O3, with the
  CMake Debug flags, through ctest and through `tests/Makefile`. Covered: NaN and Inf stages, NaN first and last slope,
  a recoverable NaN trial step, zero, backward, huge and overflowing intervals, a step below the spacing of t, NaN/Inf y, t, tout.
- [M] `moment_inertia` fed a NaN energy (interior, centre) or radius: exit 0 with NaN before, exit 1 with
  "d02pcf failed" after. A NaN exterior scalar is refused once the inertia patch integrates the exterior; dev never reads it.

## Found, not fixed

1. `tests/unit/test_utils.f90`: `assert_near` and `assert_rel_near` pass when given a NaN ([M] 2 of 2); 182 calls in 19
   files (corrected 2026-11-22 from 190 in 21, which counted imports and definitions; since fixed on dev as 42e75da,
   lane `GRASS.wt/nan_assertions`). The new test compares through `assert_true`. The two assertions of the proposed inertia patch use that helper.
2. `~/ptmp/OscillationTub/src/common/nag_compat_mod.f90:212-215` has the same dead guard, under its radial solver
   (`mod_qnm.f90:290`) and the exterior solver of every f, p and g mode (`mod_aks.f90:198`; first called axial here,
   corrected 2026-11-22), which give GRASS's 1-D references. Fixed at 1d32cd3 (on OscillationTub main), where the
   caller also needed an edit: this fix alone aborts working p-mode searches there.
3. A NaN `relerr` / `abserr` is still replaced by the floor (`max`, :146-147). Reopen if a caller computes its tolerances.

## Not verified

ASan/UBSan (gfortran on this Mac has no runtime for them), Linux and other compilers, the full ctest label set, whole
MR sequences. The CI workflow's unit-test regex does not select the new test (nor several existing ones).

## Evidence and resources

- Scripts and logs: `GRASS.wt/d02pcf_nan/scratch/d02pcf_nan_logs.tar.zst`, untracked, md5
  d59426a28de9958db7a8f416567cbd22, round trip identical.
- [M] Peak RSS: build 576 MB at `-j 2`, rows 1.04 GB. Single-file test compiles and runs did not hold the suite lock; no timing is claimed.

Rollback: `git revert` of the commit that adds this file.
