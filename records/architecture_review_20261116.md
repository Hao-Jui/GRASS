# Architecture review: three perturbation solver families — 2026-11-16

Independent read-only review requested by the owner; reviewer Opus (not the
designer of the layout), trees `dev` 960ac0d and worktree
`/Users/horay/ptmp/GRASS.wt/qnm_lane1` 8cf5707 (full-GR lanes 1-2, unmerged).
Nothing compiled or run. Unlabelled statements were read in code by the
reviewer; [I] inferred; [U] not checked. Dispatcher spot-checked ten citations
(listed at the end): all hold. Owner's architectural ruling of the same day
(HANDOFF 2026-11-16, zero-frequency ownership) is folded in.

## Answer to the central question
Three well-separated formulations on a genuinely shared mathematical base,
with a PACKAGING defect. Each shared operation exists once (point geometry,
linearised Ricci, trace-reversed stress, angular matrices, band solve). Gauges,
closures and eigen structures differ for mathematical reasons. The code already
follows the zero-frequency ruling: one production locator per neutral point,
nothing in src/qnm locates one, no omega = 0 switch, the IL closure refuses
m = 0, omega = 0 explicitly. Defect: the formulation-independent layer lives
inside two neutral modules named `stationary_*`, and the verifier imports the
owner's entry module. Fix = a few moves, no redesign.

## Dependency graph (from `use` statements)
- neutral: stationary_metric_mod <- lapack only. stationary_f_mode_mod <-
  stationary_metric, trial_functions, energy_projection, f_mode_continuation,
  spectral_hub, ope_eq, regrid, toolkit. axisymmetric_fluid_rows_mod <-
  stationary_metric. radial_neutral_mod <- stationary_metric, fluid_rows, JFNK,
  spin_workspace, rotation_solver. axisymmetric_neutral_mod <- stationary_metric,
  fluid_rows, trial_functions, f_mode_continuation, stationary_f_mode.
  neutral_constraint_mod <- stationary_f_mode, axisymmetric_neutral; used by
  core/shoot_solver_2d_mod.f90:194 and utilities/shoot_mod.f90:31.
- qnm: radial_qnm_mod <- stationary_metric, fluid_rows, radial_neutral,
  neutral_constraint (only `polytrope_table`), f_mode_continuation.
  qnm_metric_rows_mod <- stationary_metric. qnm_tensor_grid_mod <-
  stationary_metric, stationary_f_mode (grid, angular matrices),
  qnm_metric_rows. potential_closure_mod <- stationary_metric, qnm_metric_rows
  (constants only).
- Nothing in neutral or core uses qnm. No module cycle.

## Zero-frequency ruling against the code
- Locator: shooting FIX2 = 'neutral' (core/shoot_solver_2d_mod.f90:227-228) ->
  `evaluate_neutral_constraint` -> `solve_stationary_f_mode` (m >= 2) or
  `solve_axisymmetric_neutral` (m = 0). Equilibrium tangent, relabelling term
  and rank cut, angular-momentum guard exist only in src/neutral.
- src/qnm/quasiradial: `solve_radial_qnm` has no caller in src; the sigma_F^2
  zero-crossing search exists only in tests/neutral/test_m0_radial_qnm.f90 and
  is asserted against the neutral root. `S_VALUES = [0, 1, -1]`
  (radial_qnm_mod.f90:59) samples polynomial coefficients in s; not a switch.
  The pencil has no delta r_e column and no equilibrium tangent: sigma^2 = 0 is
  a crossing to verify against, not the constrained stationary problem [I].
- Shared bodies at omega = 0: geometry, `linearized_ricci`, stress, displacement
  rows are safe (the neutral production path already uses them there). Lorenz
  rows/band assembly only require finite lambda; the future QNM DRIVER must
  refuse lambda = 0 — not the pointwise bodies (the LU-vs-Q check needs
  lambda = 0 at m >= 2). IL closure: `rigid_admission` refuses real
  s^2 <= kappa^2, so m = 0, lambda = 0 is refused (potential_closure_mod.f90:
  186-187). At m >= 2, lambda = 0 is admitted when s^2 > kappa^2: that point is
  a cross-validation boundary with the SF neutral solver; the IL route verifies
  the CFS point and never locates it [I].
- Legibility: partly. Blurred by: the verifier importing the owner's entry
  module; no header stating the role; the stage-3a test living in
  tests/neutral with FIX2 = 'neutral' and printing "QNM_NEUTRAL e_c root".

## Findings
| # | Finding | Evidence | Verdict |
|---|---|---|---|
| F1 | Grid, angular matrices, `field_jets`, band solve, surface quadrature live in the m >= 2 driver module (1029 lines, also f-mode driver, static tide, writer); the full-GR lane already edited it | wt stationary_f_mode_mod.f90:476-577, :925-992, :396-464; qnm_tensor_grid_mod.f90:6 | genuine, medium |
| F2 | `stationary_point` carries geometry for every family mixed with SF/Euler state; callers fill e, p, u, uc by hand, no defaults: a forgotten assignment gives a silently wrong stress [I]; no bug today | stationary_metric_mod.f90:11-25; radial_qnm_mod.f90:107-112; potential_closure_mod.f90:50-53 | genuine, deferrable |
| F3 | Verifier depends on the owner's entry module (SAVE state) for one string test, duplicated inline elsewhere | radial_qnm_mod.f90:11,65; neutral_constraint_mod.f90:248-251; axisymmetric_neutral_mod.f90:146 | genuine, trivial |
| F4 | Euler LU vs IL closed-form Q: same operator on the rest space at real s (2.2e-16..8.8e-16, one point, measured, printed without a bar). Neutral needs the inverse applied to right-hand sides plus its gradient (`euler_dmatrix`) and rcond at real s; IL needs complex s, the explicit tensor, D_f and kappa^2. An LU cannot give kappa^2; a common interface would be artificial | stationary_metric_mod.f90:76-109, 397-431; potential_closure_mod.f90:89-99, 162-164 | justified difference |
| F5 | Three gauges, three unknown layouts, three eigen structures; assemblers share only the jet map | — | justified; do not unify |
| F6 | The shared band assembler has metric rows only and no seam for matter terms; the two closures have different layouts, so the "two-closure check" can share only pointwise rows, frame, outgoing factor and node block [I] | qnm_tensor_grid_mod.f90:153,206-207 | risk for lane 3 |
| F7 | `f_mode_continuation_mod` holds generic eigen/overlap code; qnm sources under NEUTRAL_SOURCES; five inline copies of EOS-state lines | — | cosmetic |
Session collisions: none today; recurring shared files are stationary_metric_mod,
stationary_f_mode_mod, f_mode_continuation_mod, build/test lists, HANDOFF.md.

## Proposed changes (smallest coherent set; none authorised by this record)
| Change | Modules | Benefit | Cost | Regression risk | When |
|---|---|---|---|---|---|
| C1 bar (<= 1e-13 relative) on the LU-vs-Q equivalence; accept both bodies | tests/qnm/test_qnm_pointwise.f90 | equivalence becomes a regression guard; unblocks the lane-1 merge | ~5 lines | none | now |
| C2 move verbatim grid, angular, `field_jets`, band, quadrature, `uniform_background_enthalpy` into one module; stationary_f_mode_mod re-exports | stationary_f_mode_mod, qnm_tensor_grid_mod use line, build lists | QNM stops importing the drivers; shared bodies get one owner | ~250 lines moved | low-moderate [I]: cross-module inlining may change rounding; byte rows physical_f_mode x6, static tide x2, test_m0_rotating, test_qnm_tensor_grid, sentinel test_stationary_metric; a byte difference stops for the owner | at the lane-1/2 merge wave |
| C3 move `polytrope_table` to a low-level module; drop radial_qnm's import of neutral_constraint_mod | 3 files | verifier no longer depends on the owner's entry module | ~6 lines | none; refusal rows | next m=0-session commit |
| R1 one-line role statement in the headers of radial_qnm_mod and potential_closure_mod | 2 headers | roles readable in code | 2 comment lines | none | now |
| C4 split geometry base type from the stationary extension | 7 modules, 5 tests | names match roles; no hand-filled fields | high churn, both sessions | moderate: all neutral and qnm byte rows | defer; reopen on a fourth consumer, a bug from an unset field, or the next neutral re-pin |
| C5 lane-3 brief: per-node matter-block seam; driver refuses lambda = 0; no omega = 0 locator for any m | brief only | settles the two-closure check; keeps the ruling | text | — | before lane 3 |
Not to change: no abstraction over closures or gauges; no lambda = 0 refusal in
pointwise bodies; no arithmetic change in the Euler LU, `stationary_response`,
`linearized_ricci`, `prepare_point_geometry`; no merging of assemblers; no
complex `select_physical_overlap` before stage 4; no rename or move of the
stage-3a test (its outputs are byte rows).

## Not inspected by the reviewer
Test bodies beyond grep; Wolfram scripts; build flags (C2's rounding risk is
inferred); Makefile order; most of axisymmetric_neutral_mod; energy_projection
and trial_functions bodies; docs/neutral_modes_plan.md.

## Dispatcher spot-checks (all confirmed in the worktree)
radial_qnm_mod.f90:8-12 imports; qnm_tensor_grid_mod.f90:5-7 imports;
stationary_metric_mod.f90:11-25 type fields; `polytrope_table` definition and
its three uses; stationary_f_mode_mod line count and procedure list;
potential_closure_mod.f90:186-187 admission refusal; shoot_solver_2d_mod.f90:227
neutral case; no src caller of `solve_radial_qnm`/`solve_radial_neutral`;
`S_VALUES` at radial_qnm_mod.f90:59; FIX2 and the "QNM_NEUTRAL" print in
tests/neutral/test_m0_radial_qnm.f90:53,110.
