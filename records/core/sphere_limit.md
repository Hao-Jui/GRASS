# The sphere limit of the rotating equilibrium and the removal of the near-sphere Omega cutoff

_2026-11-22. Diagnosis (detached `bcead47`), then the owner-approved fix landed in the commit that adds this file.
Data of the diagnosis: [sphere_limit.tsv](sphere_limit.tsv). Every run was single-threaded unless stated. Fixture
unless stated: N1 K100, e_c = 2e15 g/cm^3, uniform rotation, 401 x 41 Legendre, delta = 1 - rp/re. "Strict" = radius
and field change 1e-12; "default" = radius change 1e-7._

## What was wrong

1. **The crash.** `update_angular_velocity` (`src/theory/spin_updates_mod.f90`) ended the run whenever an
   *intermediate* iterate had no real Omega (1 - exp(re^2 dPhi) < 0), or the differential law had no root on it.
   Public RNS v2.0 `equil.c` sets Omega = 0 for such an iterate and continues
   (https://github.com/cgca/rns/blob/main/source/rns.v2.0/equil.c, read through a fetch summary).
2. **The cutoff** `TOLERANCE_SPHERICAL = 1e-3` entered GRASS in `2c41960` (2025-11-27); it is not from RNS, which tests
   exact equality. It hid that crash for delta < 1e-3 by returning a nonrotating star labelled with the requested axis
   ratio (at 9.99e-4: M -3.2e-4 to -3.6e-4, R_circ +3e-4, R_e +6e-4 to +8e-4 relative, Omega 0). It did not protect:
   MPA1 1.9e15 stopped at 1.001e-3, and warm starts from axis 0.65-0.75 stopped at every delta from 1e-3 to 5e-2 tested.
3. **Uryu near the sphere.** FMAX_INITIAL, FMAX_STEP and TOLERANCE_ROOT are absolute while F and Omega vanish linearly
   with the equatorial speed. A lower start and step alone, or a tighter root alone, left failures; both cure them.
4. **A trigger, not the cause:** `src/core/sphere_mod.f90:71` seeds alpha = (lambda - nu)/2; RNS seeds
   (gama - rho)/2 = lambda. The error moves r_e by 2.6 % on the first iteration and makes one iterate overshoot from
   a cold start. Correcting it alone is NOT a fix, and it is NOT landed (see "Rejected").

## The change

| File | Change |
|---|---|
| `spin_updates_mod.f90` | Threshold deleted; the remaining test is the exact-sphere predicate of the other five branches. An iterate without Omega is skipped as in RNS; the same rule is extended here to an iterate without a differential-law root (RNS v2.0 has uniform rotation only, and no check of the final iterate). The uryu start, step and root tolerance scale with min(1, v/0.1), v = sqrt(1 - exp(re^2 dPhi)). |
| `rotation_solver_mod.f90` | A skipped iterate cannot end the iteration; a solve that skipped one also needs settled fields (the existing neutral field test). Without this, a warm start returned Omega 8 % and M 1.5e-3 off. No solution by the 2000-iteration cap is `error stop`, with the former diagnostics. |
| `brent_mod.f90` | Optional `found` on `brent_core` and `find_omega_e`; absent, behaviour is unchanged. |
| `shoot_solver_1d_r_ratio_mod.f90` | The shooter's copy of the cutoff (`min(rr, 1 - 1e-3)`) removed; a spherical start still maps to 0.999. |
| `shoot_mod.f90` | 1D shooting from a sphere evaluates its residual at the same model as its coordinate. |

Function added: `skip_iterate_without_omega` (internal). Search: every assignment `Omega_e = 0` and every `r_ratio`
test in `src/`. Nearest body: the exact-sphere branch two screens above, which cannot serve because it must not clear
F_j (that would change the printed Fmax of spherical models).

A skipped iterate, traced on `2a0f0c4` (MPA1 1.9e15, delta 9.99e-4, cold, code units; v over the radii inside r_e):

| Iteration | 3 | 4 (skipped) | 5 | 6 | 48 (converged) |
|---|---:|---:|---:|---:|---:|
| [M] x = re^2 dPhi | -7.05e-4 | +3.25e-4 | -3.48e-4 | -6.75e-4 | -6.82e-4 |
| [M] Omega | 0.0725 | 0 | 0.0431 | 0.0644 | 0.0741 |
| [M] omega at the equator | 0.0179 | 0.0195 | 0.0067 | 0.0139 | 0.0234 |
| [M] largest v | 0.0265 | 0.0200 | 0.0187 | 0.0260 | 0.0261 |

Omega = 0 is therefore not a static fluid: the dragging omega is kept, gives v proportional to |omega| r sin(theta), and
relaxes toward zero for one step before it recovers.

Two copies of "1e-3" stay on purpose. The m = 0 rotating neutral solver keeps its own admissibility bound
(`axisymmetric_neutral_mod.f90:136-137`): with it removed the root at delta 1e-4 lands +9.0e-4 from the radial root,
where linear scaling of the delta 1e-2 gap (-1.97e-3) gives -2e-5. `RR_MAX` in the shooter only places the
finite-difference probe.

## Regressions

- [M] Full ctest, 67 rows: dev `e3db8b1` 67/67, this change 67/67 (`f8ab145` has the same src and tests). Every output
  file and every log line identical except the wall-time column (row 47), backtrace addresses (row 28) and one stale
  probe file copied in rows 1-24, which those rows do not write.
- [M] Sweep outside the old window (144 models: N1 and MPA1, three laws, delta 1.001e-3 to 0.4): 130 bitwise
  identical, 5 dev failures now converge, 0 lost, 8 fail in both, 1 moved (uryu at delta 1e-2, v < 0.1: M unchanged
  at 1.60e-5 from strict, Omega 2.01e-4 -> 2.00e-4).
- [M] Shooting grid (84 cases: 1D and 2D, starts 1 / 0.95 / 0.7, chi 0.002-0.5): 22 dev successes identical, 60
  failures now converge, 0 crashes left, 2 former crashes (2D from 0.7, chi 0.002 and 0.004, delta < 2e-5) stall at
  9.2e-4 and 2.9e-5 (exit status 0 at `873e639`, 1 since the fix below).
- [M] **Regression found after landing: failure exit status.** The grid above had no unreachable or invalid target.
  54 cases with such targets (chi and J, 1D and 2D, three starts), dev `e3db8b1` -> `873e639`: converged 3 -> 16,
  nonzero exit 32 -> 9, exit 0 without a model 19 -> 29. Eleven inputs that failed loudly exited 0: the old crash
  was their only refusal, and `shoot_mod.f90:142-146` accepted a stall. A scratch candidate (`error stop` at `:145`
  and `:154`) gives 16 / 34 / 4 and passes 67/67 with identical outputs; the 4 left are the older bare `stop` at
  `shoot_solver_2d_mod.f90:245` (non-finite residual). Landed (owner "Yes, land it") in the commit that adds
  this sentence; on that tree all 11 are nonzero again, no converged case is lost and the 82 converged models of the
  84-case grid print identically. The stall message no longer says "accepting solution".
- [M] `shoot_solver_2d_mod.f90:245` is `error stop` since the owner's "Yes, fix it": 16 / 38 / 0 on the same 54 cases,
  82 converged models identical, the 15 ctest rows that can shoot pass.

## Near-sphere verification

| Check | Result |
|---|---|
| [M] Cold and warm starts, delta 2e-3 to 1e-4, 26 models (N1, MPA1; 101-1601 nodes; uniform, const_j, uryu) and 8 warm seeds | 0 of 146 fail |
| [M] Default against strict, cold, 26 models | delta 9.99e-4: M <= 1.03e-5, Omega <= 1.11e-4; delta 1e-4: M <= 1.17e-5, Omega <= 1.24e-3 |
| [M] Default against strict, warm, delta 1e-4, 8 seeds | M <= 6.8e-7, Omega <= 3.0e-5 |
| [M] Cold against warm at strict tolerance | equal to the printed digits for uniform and const_j; uryu warm does not reach 1e-12 |
| [M] J/Omega at delta -> 0 against an independent TOV + Hartle RK4 integration, 801 nodes, e_c 5e14 / 1.2e15 / 2e15 / 2.8e15 | +1.60e-4 / +1.17e-4 / +9.3e-5 / +7.9e-5 |
| [M] Continuity at the old edge, strict, Omega/sqrt(delta) at 1.001e-3 and 9.99e-4 | N1 1.725175 / 1.725176, MPA1 1.486291 / 1.486287, const_j 0.564171 / 0.564170, uryu 0.650821 / 0.650820 |
| [M] OneModel path at 1e-4: GR three laws, MDIV 41 and 61, scalar-tensor (B, mphi) = (30, 0.2), (12, 0.01) | all converge, nonzero Omega and J |
| [M] Threads 1 / 2 / 4 (uryu, 1e-4); Debug `-fcheck=all` (four near-sphere cases) | bitwise; no runtime error |
| [M] delta 2.2e-16, prolate, NaN, rp/re 0.5 / 0.2 / 0 | exit 1 |

## Limits

- Omega at delta = 1e-4 converges at first order in h, because the pole surface lies within a cell of a node:
  Omega/sqrt(delta) at 201 / 401 / 801 / 1601 is 1.727875 / 1.725163 / 1.723375 / 1.722371 (N1) and
  1.465854 / 1.485247 / 1.494714 / 1.499381 (MPA1 0.8e15). Linear extrapolation puts 401 nodes 0.2 % (N1) and
  1.2 % (MPA1) from the limit.
- Verified down to delta = 1e-4. Below about 1e-5 the O(h^2) alpha defect below dominates Omega.
- The Hamiltonian L2 diagnostic is large near the sphere, on dev outside the old window as well: scalar-tensor
  B 12 at delta 1.001e-3 gives 2.24e3 on both binaries, 6.3e3 at 1e-4, while M, J and phi_0 are smooth.
- The default r_e-only stop can still end early on solves that skip no iterate; in the sweep dev itself is up to
  3e-3 in M from strict (N1 2.8e15, delta 0.4).

## Rejected

- **Seed correction (`sphere_mod.f90:71`) alone.** [M] Strict fixed points unchanged (<= 7e-12), but default stopping
  points move: 64/67 rows (`test_static_tide_refined` 1.93e-10 against a 1e-10 pin, `test_nonradial_block` Im,
  `test_gr_uryu` GH M4 2.22e-4 against 1e-4); worst sweep error 3.0e-3 -> 4.8e-3 in M; warm starts still crash (10
  cases). Reopen only with approval to re-pin, together with the stopping criterion.
- **Threshold replaced without the settled-field condition.** [M] The 8 % warm-start Omega error above.
- **Subtracting a spherical reference's alpha defect** (for the jump below): [M] F jump 1.346e-6 -> 2.9e-9, but no
  accuracy gain (M, M_b, J errors 2-3 % larger), one sphere solve per h_c, `m0_tangent` fails, rotating pins move.

## The axis-1 jump (not changed by this commit)

- Axis 1 sets alpha = (gama - rho)/2 (`rotation_solver_mod.f90`, `impose_rigid_rotation`); every other axis integrates
  `update_alpha_potential`, and the solved spherical fields satisfy isotropy only to O(h^2). Algebraic alpha removes
  99.5 % of the jump; a surface-on-node singularity (equal jump at 400 / 401 / 402 nodes) and the conditioning of the
  square root (expm1 form equal) are refuted.
- [M] M jump at 101 / 201 / 401 / 801 / 1601 / 3201 nodes: 1.174e-5 / 2.960e-6 / 7.425e-7 / 1.853e-7 / 4.634e-8 /
  1.158e-8 Msun. Dirac F: 1.346e-6 and 1.458e-6 at refinement 1 and 2, erratic at 4; 1 % of F's own error at 401.
- The stage-I continuity ladder 0.998 / 0.995 / 0.99 crosses the kink at delta = 0.01/refinement where the surface
  passes a node, so its intercept does not measure the jump alone (1.115e-5 at refinement 2 with the jump removed).
- Whether the Green split or the surface kink supplies the isotropy error is not separated.

## Regression tests (2026-11-22, owner "Yes, add tests")

| Row | Holds |
|---|---|
| `test_gr_near_sphere` (`test_neutral_dispatch near-sphere`, MPA1 0.8e15, 401 x 41) | For uniform, const_j and uryu, cold and warm from axis 0.7: Omega at delta 1e-4 equals sqrt(delta/1.001e-3) times the cold Omega at delta 1.001e-3 within 1e-2. [M] largest gap 8.04e-4. |
| `test_neutral_dispatch` (existing row, extended) | 1D shooting from the sphere reaches axis 0.9999 (chi 0.01: 0.9999012); a stalled shoot, a non-finite 2D residual and a model that never has a real Omega exit nonzero with their message. |

Function added: `check_near_sphere`, internal to `tests/neutral/test_neutral_dispatch.f90`. Search: sqrt-of-delta,
near-sphere and Omega-scaling checks under `tests/`: none. The nearest body, the axis ladder of
`test_m0_rotating.f90:86-90`, is tied to the m = 0 neutral solve and its 1e-3 admissibility bound. Equilibrium setup
and exit checks reuse the existing dispatch driver and script. The new cases set `run_task = MRbuild`, which skips
both the SACRA export and `Res/res.rst` (`output_helper` returns before either; corrected 2026-11-22, the first
version of this paragraph named the export only). These cases read neither file.

[M] Red and green: `e3db8b1` fails the near-sphere row (Omega 0), `873e639` fails the stall check, `2a0f0c4` the
non-finite check, dev passes. Reverting one hunk at a time, 11 of 13 are caught: cutoff, skipped iterate, missing
root, uryu scaling, settled fields, last iterate skipped, Omega cap exit, shooter clamp, spherical start, stall exit,
non-finite exit.

Not guarded: the exits at the 2000-step relaxation cap and the 1000-step shooting cap. The one usable recorded input
of the first (uryu, MPA1, delta 0.1) takes 20 s at 201 nodes and times out (30 s) at 101 and 401, and any repair of
that solver failure would break such a test; no recorded input reaches the second. Reopen with a deterministic input
or an injectable iteration cap (production change, needs approval).

Not verified: Linux, and the sanitizer job, which will run the extended dispatch row (this Mac cannot link libasan,
also for the untouched `test_ad`).

## Test export path (2026-11-22, owner "Yes, fix it")

Test libraries compiled the production SACRA folder (`spin_integration_mod.f90:677`), so every test solve with output
on and `run_task /= MRbuild` replaced the same-named file there; 18 rows can reach the writer. The folder now comes from
`export_paths_mod`: `src/export_paths.f90` keeps the production path, `tests/CI/export_paths.f90` gives `./Res/`, and
`grass_ci_lib` (CMake) and `CI_SOURCES` (Make) substitute the second exactly as they substitute `para_panel`.
`test_restart_format` asserts that the test path is not absolute.

Reuse: the `para_panel` substitution (`CMakeLists.txt` `grass_ci_lib`, `Makefile` `CI_PARA_FILE`). No function added.
Rejected: a panel variable (needs the owner's ignored local panel), a production flag or environment variable
(parameter rule; a direct test run would stay unsafe), `MRbuild` per test (OneModel rows and `test_restart` need output).

- [M] At 371cb34, 20 rows (18 writers, `test_restart_format`, `test_gr_near_sphere`), every path redirected vs this
  change: exit codes, property files, `res.rst` and printed lines equal apart from timers and the assertion count;
  15 of 15 exports byte-identical; 0 files changed in the production folder. Production objects differ only in 43
  source line numbers (+1) in `spin_integration_mod`; the production binary holds the same path. With the production
  path wired into the test library `test_restart_format` fails (exit 1). Debug: `test_restart`, `test_restart_format` and `test_neutral_dispatch` pass.
- [M] At 0b0523c: 13 rows and 2 fixtures pass (48.7 s, peak RSS 0.81 GB), 9 exports in the working `Res/`, 0 files
  changed in the folder; none of 49 test binaries holds the production path.
- [M] Make: `bin/libgrass_ci.a` holds `./Res/` and not the folder; `bin/libgrass.a` holds the folder (scratch
  Makefile with `spin_derivatives_mod` moved ahead of `constraint_mod`). Top-level `make` fails before and after this
  change: `constraint_mod` precedes its dependency `spin_derivatives_mod` in `SOURCES` (since 4be32a2; also
  `records/qnm/quasiradial_block.md:149`), and past that `main.f90` needs `src/utilities/constantJ_mod.f90`, missing
  from `SOURCES` since b05936c. Not fixed here.
- Effects: a full suite writes its exports (23 files, 86 MB in a recorded clean run) to the working directory's ignored
  `Res/`. On Linux CI the open used to fail softly (`exporter_mod.f90:64`, folder absent), so the writer body now runs
  there and under the sanitizer for the first time: not verified. Trees at older commits still write to the folder.
- Not changed: the other absolute literals, unreachable from tests (`analysis_mod.f90:380`, `MRcurve_mod.f90:86`,
  `shoot_mod.f90` `output_seq`), and test runs still replace the repository's `Cont/properties.dat`, `Res/res.rst`
  and `Res/1dprofile.dat`.

## Found, not fixed

- "Slow rot. I" (`analysis_mod.f90`, `moment_inertia`) is wrong: at N1 2e15 J/Omega exceeds it by 5.4 % (1601 nodes)
  to 8.7 % (101), and J/Omega agrees with the independent integration to 1e-4. Cause not investigated.
- Bare stops outside the shooting exits, for example `spin_updates_mod.f90:201` (negative F_equator) and
  `rotation_solver_mod.f90:56` (NaN scalar): exit status 0, none hit by the recorded runs.
- uryu at some moderate axis ratios fails before and after (for example MPA1 0.8e15 at delta 0.1).

## Not verified

Realistic SR tables, other uryu exponents, MDIV above 61, MODE_REGRID, the sequence tasks, the F jump on realistic
equations of state. No Wolfram script was run: no new identity is used.

## Resources and procedure

[M] Peak RSS 2.03 GB (`test_qnm_block_sweep`), builds 0.58 GB at `-j 2`. Diagnosis runs between 01:23 and 02:06 on
2026-11-22 did not hold the suite lock (timings void); every run of the landing held it. Scratch drivers and logs:
`GRASS.wt/sphere_limit/scratch*`, untracked, left for the owner to remove.
