# Full-GR QNM lane 1 — pointwise metric rows and IL potential closure (stages 1 + 2) — 2026-11-16

Opus lane, brief `~/.celephais/briefs/brief_fullgr_qnm_lane1_opus_20261116.md`, scope
`records/qnm/fullgr_solver_plan_2.md:109-145` (P9). Worktree /Users/horay/ptmp/GRASS.wt/qnm_lane1, detached.
HEAD at acceptance bdfaa9e; dev had moved, so execution started from the dev tip
`5a327393ef3c027957b555b9ea91fda57ad9c48d` (ruling 1). Later dev moves (to 34a8c93) were docs/records only
(`git diff --stat 5a32739 34a8c93`: HANDOFF.md and records/ only) and were not merged.
Labels: [M] measured here, [P] from code/derivation, UNVERIFIED as stated.

## What landed

| File | Content |
|---|---|
| `src/neutral/nonaxisymmetric/stationary_metric_mod.f90` | `linearized_ricci`: two trailing optional outputs `connection_change(4,4,4)` (dGamma^a_bc) and `connection_change_gradient(4,4,4,4)` (partial derivative, last index), copied after the Ricci loop inside `if (present(...))`; no existing statement or local touched |
| `src/qnm/qnm_metric_rows_mod.f90` | `evaluate_qnm_metric_rows`, `pure_gauge_metric`, private `complete_jets`, `geometry_finite`; public `PAIR_FIRST/PAIR_SECOND` |
| `src/qnm/potential/potential_closure_mod.f90` | type `potential_point`; `prepare_potential_point`, `evaluate_potential_closure`, `rigid_admission`, private `permutation_sign` |
| `tests/qnm/test_qnm_pointwise.f90` | 175 checks, gates 1, 2, 4-8 |
| `wolfram/egal_fullgr_pointwise.wl`, `tests/reference/qnm_pointwise.ref` | K2 reference (section `cases`), W-TR (section `wtr`) |
| `CMakeLists.txt`, `Makefile`, `tests/CMakeLists.txt`, `docs/TESTING.md` | build lists next to the m=0 entries; one test row; component total 530 -> 705 |

Conventions (P1): shared bodies take a complex time factor `lambda` (d_t -> lambda) and integer m
(d_phi -> i m). Full GR: lambda = i omega; s = -i u^t (lambda + i m Omega) (= gamma(omega + m Omega)).
Metric jets: per component (value, d_r, d_theta, d_rr, d_rtheta, d_thetatheta), pairs
tt tr tth tph rr rth rph thth thph phph. The matter source of the rows is the caller's:
full row = `rows - 8 pi stress` with `stress` from `evaluate_potential_closure`.

## Call sites of shared code changed

Only `linearized_ricci`. At 5a32739: `stationary_metric_mod.f90:446` (`stationary_response`, called from
`stationary_f_mode_mod.f90:186,224,333,727,730,843,846,849,888`), `tests/neutral/test_stationary_metric.f90:180`,
`src/qnm/quasiradial/radial_qnm_mod.f90:278` (m=0 session; was :241 at 76b04da, :251 in its uncommitted state
during acceptance). All pass five positional arguments; the optional outputs are absent there. New callers:
`qnm_metric_rows_mod.f90` (`evaluate_qnm_metric_rows`), the test.
Shared bodies called unchanged: `prepare_point_geometry`, `circular_velocity`, `trace_reversed_stress`,
`prepare_stationary_point` (test only, gate 4).

## Reuse table and functions added

Searches run (rg, src/tests/wolfram, excluding Legacy_branches, build*, .claude):
`rg -n -i 'vorticity|levi|signature|epsilon4|lie deriv|lorenz|de ?donder|admission|kappa2|zgetrf|zgesv|cross_product' src`
(no hits); `rg -n -i 'gauge|killing' src` (SF gauge comments only);
`rg -n 'matmul\(point%dg\(:,:,c\), *point%u\)|du_cov|duc *=' src` (inline at stationary_metric_mod.f90:72,88,413);
`rg -n 'linearized_ricci' src tests`; plan searches `fullgr_solver_plan.md:12-17` not rerun.

| Added | Nearest existing body | Why it cannot serve / what is reused |
|---|---|---|
| `evaluate_qnm_metric_rows` | `stationary_response` stationary_metric_mod.f90:208-449 | SF six-field basis, d_t=0, m 2..5, no Lorenz term. Reuses `linearized_ricci` (+ outputs) |
| `complete_jets` (private) | inline Killing-jet fills stationary_metric_mod.f90:372-375 (phi), radial_qnm_mod.f90:263-266 (t) | inline in byte-pinned / must-not-touch procedures, not callable; one body here serves h and z |
| `pure_gauge_metric` | none in Fortran; Wolfram `hGauge` egal_fullgr_gauge.wl:41-43 | Lie_z g from g, dg, ddg; value and first jets only (no third background jets) |
| `prepare_potential_point` | `prepare_stationary_point` :29-116 (Euler LU) | refuses m outside 2..5 and Omega <= 0, real sigma; gate 4 shows the same operator — see below. Reuses `prepare_point_geometry`, `circular_velocity`; d_b u_a one line (inline-only elsewhere) |
| `evaluate_potential_closure` | `evaluate_axisymmetric_fluid_rows` (displacement closure, other session) | different closure. Reuses `trace_reversed_stress` twice by linearity (complex delta rho, delta p) |
| `rigid_admission` | Wolfram egal_fullgr_admission.wl only | none in Fortran |
| `permutation_sign` (private) | none | Levi-Civita sign |

Test-only (ruling 2): the conformal expected value of `test_stationary_metric.f90:161-192` is re-derived in
`test_qnm_pointwise.f90` for complex lambda and m=0 (that test is a byte row; programs cannot share internal
procedures). Wolfram: the IL setup loop and the gauge lane's registration loop are executed from their held
source (the registration once more with the gauge-lane names substituted); `ilObject` from
egal_fullgr_einstein.wl; the trace-reversed variation reuses the six-field `scalarChange`/`einsteinChange`
bodies with Ricci replaced; writer helpers from egal_m0_fluid_rows.wl:27-77 (ruling 4, file unmodified).

## Gate 4 — closed-form Q against the existing Euler matrix: OWNER DECISION NEEDED

[M] At real s = m Omega u^t (lambda = 0, m = 2..5, rotating sample point, Omega = 0.08):
`max|Q_IL24 . (D M_existing D^-1) - q^a_b| / max|q^a_b|` = 8.8e-16, 4.4e-16, 2.2e-16, 2.2e-16 with
D = diag(1, i, i, 1) (the existing phase map, stationary_metric_mod.f90:435,439); without D the gap is
4.1, 1.3, 0.79, 0.59. s from both bodies agrees to print precision (0.1590, 0.2386, 0.3181, 0.3976).
Outcome: **same operator by two algorithms** (prediction [P]: D^-1 M_IL20 D is real symmetric for rigid cold
flow and equals the existing matrix on u-perp; the u u parts are annihilated by Q). Reasons for keeping the
closed form (`prepare_potential_point`): s is complex for QNMs (the existing body is a real LU of a real
matrix); the admission determinant D_f = s(s^2-kappa^2) and kappa^2 come from the closed form; making
`prepare_stationary_point` complex is forbidden by ruling 6 and would touch the byte-pinned neutral path.
OWNER DECISION NEEDED: accept the two bodies, or another route. The dispatcher holds this part.

## Gate table (each once; tests/qnm/test_qnm_pointwise.f90 unless stated)

| Gate | Scope | Bar (measure) | Measured [M] |
|---|---|---|---|
| 1 K1 conformal identity | flat and rotating nonconstant background, lambda = 0.13+0.41i, m = 0,2,3 | 2e-11, max entry gap / f | dR 4.9e-15, C 1.2e-15, grad_(aC_b) 1.2e-15, grad h 1.2e-15 |
| 2 K2 Wolfram | 9 cases (3 points x m 0,2,3), complex lambda, rotating, 430 numbers each | 1e-12 relative per entry, absolute below 1e-14 | metric rows (dR, C, grad C, grad h) 5.0e-15; pure gauge C = L1 z 1.1e-15; closure (Q, F, delta u, flux, R30 terms, delta rho, delta p, delta(T-gT/2), kappa^2, s) 5.7e-15 |
| 3 W-TR | symbolic, IL chart, abstract dR, grad C, dT, R_bg, T_bg | exact zero | ten components `InputForm[0]`; BG-E1 term nonzero off shell |
| 4 inverse | Q.M_IL20 = q: m 0,2,3, two complex lambda; Omega = 0 without dragging | 1e-13 (max gap / max entry) | 8.3e-16; Q - q/s 9.8e-17 (kappa^2 = 0) |
| 4 Euler | m 2..5, real s | reported | same operator, 2.2e-16 to 8.8e-16 (section above) |
| 5 admission | s = 0, +-kappa, 0.3, -0.2 at kappa^2 = 0.25; passes 0.3+1e-3 i, 0.6, -0.7, 0.4 i; kappa = 0: 0 refused, 0.1, 0.1 i pass; NaN s, kappa^2 < 0 bad input; window point s = kappa/2 refused with NaN Q | status | all as predicted |
| 5 kappa two ways | IL22 vs fullgr_admission.md:144-147 closed form | 1e-13 relative | 0.17812633957583113 vs ...107 (3.4e-16); u^t two ways |
| 6 G-PAR | theta -> pi-theta of point and all jets, sector epsilon = -1, m 0,2,3 | 1e-13 | metric rows 2.7e-16; pure gauge 0; closure 0 |
| 7 wrong variants | lambda -> -lambda (K2), dropped t-phi jet (K1, m 2,3), Q^ba flux (K2) | must miss: > 1e-3, > 2e-11 | min 2.18; 1.72; min 1.07 |
| 8 refusals | NaN metric jet, Inf lambda, NaN gauge vector, H = 0, K = 0, K < 0, NaN background, closure on refused point, NaN V | non-OK, NaN output | all |

G-PAR prediction stated before the run (test comment, check_parity): a component with n theta indices changes
by epsilon (-1)^n; Q^ab by (-1)^n (background tensor; orientation-reversal invariant, il92_full_gr_2.md:152-154);
kappa^2 and s unchanged; V, delta rho, delta p and both R30 terms by epsilon.
Wolfram self-checks per case (egal_fullgr_pointwise.wl, printed): IL-chart metric = GRASS metric, u.u = -1,
C[2 grad z] - L1 z (held G3 identity) and genericQ.qInv - q^a_b all below 1e-56. Reseeds 0; structural zeros 0;
seeds {point, m, case} = {1,0,100} ... {3,3,303} in the reference header.

## Gate 9 — byte rows against build-qnm1-base (start commit 5a32739, built once)

Runner (disposable, scratch): each binary with the ctest command line and environment, stdout+stderr and
mode files kept; compared with `cmp` after masking only wall/CPU timing values (`took`, `Elapsed Time [s]`,
`cpu s`, `STATIC_CPU_SECONDS`) and backtrace return addresses of the two error-stop refusal rows.

| Row | Raw-differing lines (all masked fields) | Masked result | Mode file |
|---|---:|---|---|
| test_stationary_metric | 0 | identical | — |
| physical_f_mode_newtonian | 2 | identical | identical md5 82e76304b510ce6acc4405e425d48ef8 |
| physical_f_mode_relativistic | 2 | identical | identical md5 566cb19de75ae99c53e3b31e39a0071a (= 94aef4f cross-check) |
| physical_f_mode_fixed_mass | 9 | identical | identical md5 e6f38e799b39c0276ec41cbf4ba56153 |
| physical_f_mode_weighted_normalization | 2 | identical | identical md5 a973715752eec52d0fa4d18fa4d5142e |
| physical_f_mode_reject_continuity, _point | 17 each (timings + 8 backtrace addresses) | identical | none written (refused) |
| test_static_tide, _low_compactness | 2 each | identical | — |
| test_m0_radial_qnm (landed in 5a32739, calls linearized_ricci at radial_qnm_mod.f90:278) | 2 | identical | — |
| test_m0_radial (sentinel outside reach) | 1 | identical | — |

Exit codes identical (0, reject rows 1 by design).

## Landing run

HEAD 5ecea23, lock /tmp/GRASS-suite.lock.d, `ctest --test-dir build-qnm1 -R '^(test_qnm_pointwise|test_stationary_metric|physical_f_mode_.*|test_static_tide|test_static_tide_low_compactness|test_m0_radial_qnm|test_m0_radial)$'`:
`100% tests passed, 0 tests failed out of 14` (rows plus fixtures neutral_polytrope_table, create_output_dirs),
total 111.05 s.

## Resources [M]

| Job | Wall s | CPU s (user) | Peak |
|---|---:|---:|---|
| base build (7 targets, -j 2, Release) | 14.05 | 22.43 | 290 MB (time -l) |
| lane build (first, failed compile; rebuilt incrementally) | 11.45 | 20.33 | 287 MB |
| test_qnm_pointwise first run | 0.20 | 0.00 | 7.5 MB |
| Wolfram wtr | 6.07 | — | 261 MiB watchdog tree |
| Wolfram cases | 18.20 | 17.35 | 197 MiB watchdog tree |
| byte rows base / lane | 116.6 / 111.4 | 114.3 / 110.0 | 851 / 848 MB |
| landing ctest | 111.07 | 110.35 | 848 MB |

0 swaps everywhere. No kernel left (`pgrep -fl WolframKernel` empty); Wolfram caches deleted by the script.

## UNVERIFIED and limits

- Pointwise only: no grid, assembly or solve; the rows' behaviour on GRASS grids (discrete off-shell background,
  surface) is untested here.
- `pure_gauge_metric` supplies value and first jets only; dR and grad C of its output are not meaningful.
- grad p in R30 is the equilibrium value H grad log u^t (IL3, ruling 7), not grid pressure jets.
- K2 points are manufactured (not equilibria); W-TR is off-shell exact, so BG-E1 terms are explicit there.
- The Euler-matrix equivalence is measured at 4 real s on one background point, not proved symbolically.
- tests/Makefile `neutral` target does not run the new test (ruling 9).
- The top-level Makefile SOURCES route was not built (its build/ directory is not this lane's); CMake only.
