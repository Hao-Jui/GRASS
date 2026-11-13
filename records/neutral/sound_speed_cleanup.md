# Shared sound-speed cleanup — 2026-11-13

Owner answered the pending scope question: fix shared cleanup in both parameter
panels. Supersedes the earlier test-only decision in README/HANDOFF. Added
`if (allocated(sound_speed)) deallocate(sound_speed)` at line 309 of both
`src/para_panel.f90` and `tests/CI/para_panel.f90`, matching adjacent field
cleanup. The production panel remains ignored/untracked; its local fix was
applied and tested, and the tracked CI panel carries the persistent schema fix.
All other parameter settings are unchanged.

Before editing, candidates were shared cleanup omission versus an allocation
held independently by the new neutral test. The minimal discriminator uses
only precision_mod/para_mod, initializes once, calls cleanup twice, and checks
`allocated(sound_speed)`. Both panels printed
`SOUND_SPEED_CLEANUP=FAIL: array remains allocated after cleanup`; the isolated
program exits 1. This reproduces the omission without any neutral code.
Cause: allocate_fields:278 allocates sound_speed; deallocate_fields:291-317
previously omitted it. Its new guarded deallocation is at line 309.

Call sites checked with `rg -n '\b(initialize_theory|allocate_fields|deallocate_fields)\b' src tests -g '*.f90'`:
both panels' allocate_fields call deallocate_fields; initialize_theory calls
allocate_fields; `regrid_mod.ensure_runtime_grid:158` calls allocate_fields.
`main` and six integration programs call initialize_theory. Fixing the shared
cleanup covers their allocation route without editing those callers.

The existing neutral derivative test now uses full initialize_theory on six
iterations instead of manually owning grid arrays. It sets sound_speed to a
nonzero value between initializations, checks zero initialization each time,
then changes SDIV from 5 to 7 and checks resized/reset storage. Explicit cleanup
and repeated cleanup both leave the array unallocated. Existing 24 derivative
assertions are retained; 10 lifecycle assertions bring this test to 34.
Existing CMake, Make and CI test selection already includes this program.

Executed commands (complete scripts retained in `cleanup_commands.log`):

```sh
/usr/bin/time -l bash /private/tmp/grass-sound-speed-check.sh /private/tmp/grass-sound-speed-before
/usr/bin/time -l bash /private/tmp/grass-sound-speed-validation.sh
```

The first command's wrapper captures the expected failing discriminator for
each panel and continues; individual failures are explicit in `cleanup-before.log`.
It recorded 1.00 s wall/0.61 s CPU; sandboxed kern.clockrate access prevented
complete RSS statistics. No rerun was needed to establish this reproduced
failure. The post-fix run was allowed resource measurement and checked each
panel, then built production plus CI targets in an isolated Debug CMake tree
and ran `ctest --test-dir ... --output-on-failure -V -R
'^(test_neutral_.*|create_output_dirs|test_gr_uniform)$'`.

Results: both panels `SOUND_SPEED_CLEANUP=PASS`; 7/7 CTests passed. Neutral
numeric counts: 216 + 26 + 40 + 34 = 316 assertions; six dispatch refusal paths
also passed. Existing GR uniform regression passed. Resource results:
17.95 s wall, 16.63 s total CPU, 98,877,440 B peak RSS, zero swaps. Estimate
was <0.3 GiB for build/equilibrium and <0.1 MiB for tiny field arrays;
OMP_NUM_THREADS=1, VECLIB_MAXIMUM_THREADS=1, sequential build. Preflight swap
4810.75 MiB; the latest Jetsam report was the existing 09:36 report. No new
memory-heavy job was stacked.

Falsifiers checked: independent test allocation caused the original failure;
sound_speed survives cleanup; repeated initialization fails; resizing retains
old length/data; repeated cleanup fails; existing derivative/GR regression
changes. The isolated before/after discriminator and targeted regressions
reject those alternatives. End-to-end restart regridding, Linux/sanitizer
execution and allocation exhaustion were not rerun; no other grid/restart
behavior was changed. The physical neutral metric BVP remains unfinished.

Both panels' content hashes, after removing only the previously added neutral_m
and this new cleanup line, match the pre-neutral hashes. `git diff --check`
passes. No field lifecycle or physical solver change beyond this omission.

Evidence is retained here; the minimal Fortran source is disposable evidence,
not a production implementation. Rebuild the commands' temporary paths before
reuse. After saving evidence, the owned before/after compile directories and
Debug source/build tree are removed; no user outputs or build trees are touched.
Measured cleanup sizes: 172 + 172 + 33,480 = 33,824 KiB by `du -sk`.
