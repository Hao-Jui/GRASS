# m=0 step 2c: rotating neutral point, displacement trials, energy-form projection

Date 2026-11-15. Brief `~/.celephais/briefs/brief_m0_neutral_rotating_opus_20261115.md` with its
continuation (concerns 1-8 ruled; design (i)-(vi) accepted). Start HEAD ab88da7 (dev; acceptance
read at cb982c0, only docs commits from other sessions in between). Scope: N=1, K=100 polytrope.

## Design (accepted at acceptance)

- Unknowns: displacement trials only (zeta^r, zeta^theta), three regular even-parity families from
  `make_trial_functions(0, ..., polar=)`. Per trial, rows 3, 4, 7 of
  `evaluate_axisymmetric_fluid_rows` are solved pointwise for (delta n, delta h, delta Omega); the
  stored enthalpy is never differentiated; perturbations are Eulerian at fixed r_e.
- Metric response: (J_m + J_f P) dpot = -J_f a_i with the central frozen-state tangent, restarted
  GMRES (parameterised `gmres_jfnk_step`), implicit stop 1e-8, true residual barred at 1e-6.
- Rows 5:6 projected against the trials with weight beta in the energy form
  A_ji = sum dV n u^t [(dE_i + j dOm_i) b_j + dOm_i dj_j]; G = metric-free part of A; signed scalar
  lambda_F of A y = lambda G y on the relabeling quotient; branch by overlap on (b, Omega-hat).

## Symbolic identities (wolfram/egal_m0_rotating.wl, once each)

Command: `/usr/bin/time -l /Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 2
wolfram/egal_m0_rotating.wl A` (then B, C), general circular block (g_tt, g_tphi, g_phiphi),
uniform background rotation, first integral h = E u^t.
| Identity | Content | Exact zeros | Counterterm (must be nonzero) | Result |
| --- | --- | --- | --- | --- |
| A | flow = delta ln u^t; delta E, delta j of the shared row; rows 5:6 = E(dU - dOm dF); dE + j dOm = E U; beta zeta.rows56 = div[(dE + j dOm) beta zeta] + (dE + j dOm) deltaBeta + beta dOm deltaJ | 7 | rows 5:6 without the first integral: nonzero | PASS |
| B | kappa = d(delta j)/d(delta Omega) = h u^t (c + u_phi^2); E F = j; metric-free density E f b + dOm dj = E cs2 b^2 + kappa~ Omega-hat^2, kappa~ = h u^t (c + u_phi^2 (1-cs2)) > 0 for 0 <= cs2 < 1 | 6 | cross term with the j-coupling dropped: nonzero | PASS |
| C | row 3 solved with grad n = (n/cs2) grad H, grad H = grad ln u^t: Delta ln h = f + xi.grad H = -cs2 [flow + T/2 + div xi + xi.grad ln(u^t sqrt(-g))]; vanishes with cs2 | 3 | grad n off the chain rule by k: Delta ln h = -k q xi^r (q = cs2/n) | PASS |
Resources: 2.03 s wall each; maximum RSS 89 / 89 / 180 MiB; 0 swaps; `pgrep -fl WolframKernel`
empty after each. Harness fixes (equations unchanged, recorded per the brief's standing authority):
C first returned a list {0,0} for the gradient identity (scalar test of the harness), then a
counterterm 0 because a replacement rule acted on an already evaluated symbol; both fixed by
summing squares and passing the gradient as an argument. No identity failed.

## Shared changes and their gates (each committed after its gate)

| Commit | Change | Call sites | Gate (once) |
| --- | --- | --- | --- |
| 95c2eb4 | `make_trial_functions` optional `polar`, `radial_slope`, `polar_slope`: m=0 displacement families; m=0 without `polar` still NEUTRAL_M0_DEFERRED | stationary_f_mode_mod.f90:153, :384; test_neutral_trial_functions (13) | test_neutral_trial_functions 216 passed |
| 3f7ad2c | surface-fitted quadrature extracted from `project_stationary_trials` into public `surface_fitted_quadrature`; `prepare_stationary_grid` public | project_stationary_trials (only caller); new module | physical_f_mode_relativistic mode md5 1aa93a23cb912ee25b15b9dc7aa37c8a (unchanged) |
| 345453e | `gmres_jfnk_step` body moved into public restarted `solve_gmres(operator, rhs, x, restart, cycles, tol, ...)`; jfnk wrapper keeps one cycle, its scaling and tolerance | jfnk_solve:180 (itself uncalled) | equilibrium set below |
| d9c1c71 | optional `delta_energy` from `evaluate_axisymmetric_fluid_rows`; optional `baryon_ratio` from `radial_baryon_compatibility` | radial_neutral_mod.f90:126, :200; test_m0_radial (4), test_axisymmetric_fluid_rows (5) | stdout byte-equal |
| b973915 | optional `log_enthalpy` from the quadrature; new module | as 3f7ad2c | mode md5 unchanged |
Equilibrium and neutral rows, start-HEAD binaries (ab88da7 code) against the new ones, back to back
in the repo root under the suite lock, stdout without timing lines and Cont/properties*.dat with
cmp: test_gr_uniform, test_gr_constj, test_gr_uryu, test_st_uniform, test_st_spherical,
test_restart (properties equal; stdout differs only in `took`/`Elapsed`/`Regrid-read` timing
lines), test_axisymmetric_fluid_rows, test_m0_tangent, test_m0_radial, test_neutral_trial_functions,
test_neutral_energy_projection, test_neutral_continuation, test_neutral_derivatives,
test_stationary_metric, test_static_tide, physical_f_mode_driver: all equal. 73 s wall.

## First measurements (development driver, polytrope, scalar one-off runs)

Cost at 401x41, (J,K) = (3,1), 13 trials: 1.0-1.1 s CPU per residual; (5,3), 45 trials: 2.7 s;
GMRES converges in 14 matvecs per trial (implicit 9.8e-9, true 3.0e-8 relative); peak RSS
143 MB (13 trials) and 270 MB (45). Background residual of the frozen map 0.8-1.9e-12.
Isolation (e_c 2.5e15, axis 0.9, 201x21): lowest eigenvalues (3,1) 1.518e-3, 0.520, 0.672;
(4,2) 1.393e-3, 0.520, 0.662; (5,3) 1.367e-3, 0.520, 0.657 - the second stays at 0.520.
Sign change at axis 0.99, 401x41, (3,1): lambda +2.395e-3 (2.55e15), -2.78e-4 (2.59e15),
-2.252e-3 (2.62e15).

## Check 1: nonrotating limit (polytrope 401x41, once per trial size)

Program `test_m0_rotating` with axis_deltas 1e-2, 5e-3, 2e-3 (scratch namelist; the registered
CTest runs 1e-2 only). Each delta: background at the 2b root enthalpy, first solve referenced to the
2b radial c_s^2 b(r) (overlap 0.9989, 0.9995, 0.9998), then brent on h_c at fixed axis ratio with
that reference held. Omega_e > 0 asserted on each background (passes). 2b root 2.590575300e15.
| (J,K) | gap 1e-2 | gap 5e-3 | gap 2e-3 | end slope | linear extrapolant - 2b | middle point off the line |
| --- | --- | --- | --- | --- | --- | --- |
| (4,2) | -2.626e-3 | -1.186e-3 | -3.120e-4 | 1.46 | +2.71e-4 (bar 2e-4: FAIL) | -6.5e-6 |
| (5,3) | -2.791e-3 | -1.352e-3 | -4.775e-4 | 1.14 | +1.05e-4 (bar 2e-4: pass, 53% of bar) | -6.6e-6 |
The three points lie on a line to 7e-6; the extrapolant moves by 1.7e-4 between the two trial
sizes, so the bar is met at (5,3) only (trial truncation dominates, see check 3). Roots (5,3):
2.583345149e15, 2.587073828e15, 2.589338207e15. Physical shift at delta = 1e-2: about -2.8e-3
(coefficient 0.28 per unit delta). Cost: 45.7 s (4,2), 66.5 s (5,3) wall for the three roots;
peak RSS 219 / 302 MB; 0 swaps.

## Check 2: row defects at the delta = 1e-2 root (once per trial size; CTest at (3,1))

Bars (m>=2 tolerances): pointwise rows solved locally <= neutral_linear_tol 1e-8 (para_panel.f90:57,
neutral_constraint_mod.f90:201-202); GMRES implicit <= 1e-8, true <= 1e-6 (ruling 2); projected
Euler rows <= neutral_conservation_tol 0.05 (neutral_constraint_mod.f90:204), normalised as the m>=2
continuity (stationary_f_mode_mod.f90:400-402) by the norms of its three cancelling terms E d f,
-E d H/2, -E dOm d F, beta-weighted on the surface-fitted quadrature; projected null <= ACCURACY 1e-5.
| Channel | (3,1) | (4,2) | (5,3) | bar |
| --- | --- | --- | --- | --- |
| lambda at root | 1.43e-9 | 3.47e-9 | -2.89e-9 | - |
| projected null eta_n | 4.56e-10 | 7.24e-10 | 4.59e-10 | 1e-5 |
| metric response true / implicit | 2.86e-8 / 9.52e-9 | 2.92e-8 / 9.48e-9 | 2.90e-8 / 9.61e-9 | 1e-6 / 1e-8 |
| GMRES matvecs per trial (max) | 14 | 14 | 14 | 120 cap |
| baryon (row 3), Delta j (row 4) pointwise | 3.5e-16, 4.9e-16 | 3.9e-16, 5.8e-16 | 4.1e-16, 4.7e-16 | 1e-8 |
| Euler rows 5:6 interior | 7.57e-3 | 3.02e-3 | 1.33e-3 | 0.05 |
| Euler rows 5:6, four-node surface band | 0.993 | 0.992 | 0.992 | reported |
| surface Delta ln h (RMS over its terms) | 3.3e-12 | 4.6e-12 | 4.0e-12 | reported |
| symmetry |A-A^T|_F/|A|_F (whitened) | 7.73e-2 | 6.57e-2 | 5.84e-2 | reported |
| same, metric part W = A - G only | 0.198 | 0.248 | 0.285 | reported |
| local identity |G - A_metric-free|/|G| | 4.1e-15 | 4.5e-15 | 5.2e-15 | reported |
| lowest three eigenvalues | 1.4e-9, 0.5090, 0.6934 | 3.5e-9, 0.5092, 0.6757 | -2.9e-9, 0.5092, 0.6692 | falsifier |
| rank / trials | 13/13 | 27/27 | 44/45 | - |
| j guard: min varpi|grad j|/(2j), min cylindrical slope | 0.662, 0.662 | | | > 1e-3 |
Pinned surface-margin nodes 1, step crossings of the enthalpy clamp 0, frozen-map background
residual 6.2e-13. The band value is the reconstruction, not the method: the solver never
differentiates f; the defect evaluates d f by stencils on the solver-grid field padded with zero
outside the star (the 2b clamp kink reappears there), whereas the projected rows use no derivative
of any response. The interior defect falls 7.6e-3 -> 3.0e-3 -> 1.3e-3 with the trial space.
Isolation (registered falsifier): the second eigenvalue stays at 0.509 for all three sizes - the F
eigenvalue is isolated, no drift toward 0.

Symmetry (ruling 1 item, reported): the continuum energy form is symmetric. The local part is
symmetric to 4e-15 and equals G (exact identity B). The metric part is not: |W-W^T|/|W| (201x21,
(3,1), axis 0.9) 0.193 at e_c 2.5e15, 0.056 at 0.5e15, 0.032 at 0.1e15, 0.035 at 0.03e15 and 0.01e15;
(1,0) 0.0021 at 0.1e15 and 0.028 at 2.5e15; radial-only (3,0) 0.0037 at 0.1e15. Resolution at
0.1e15, (3,1): 201x21 0.032, 201x41 0.031, 401x21 0.013; at 2.5e15 201x21 and 401x41 equal (0.0746
of A). Two parts, unattributed: one grows with compactness and is resolution independent; one
falls with radial resolution (surface cut of the source on the solver grid versus the
surface-fitted test quadrature). Candidates for the first: the KEH completion (alpha from its
first-order equation) is not the self-adjoint Einstein response for a non-conserved trial source.
Not tested. The energy-form algebra itself is exact (identities A-C); the root needs no symmetry.

## Check 3: trial-space convergence (once; roots by brent, 401x41)

| (J,K) trials | e_c root axis 0.99 | step | e_c root axis 0.65 | step | uniform-dOm root axis 0.65 |
| --- | --- | --- | --- | --- | --- |
| (3,1) 13 | 2.585803625e15 | | | | |
| (4,2) 27 | 2.583772671e15 | -7.9e-4 | 2.405112095e15 | | 2.403049253e15 |
| (5,3) 45 | 2.583345149e15 | -1.7e-4 | 2.404746031e15 | -1.5e-4 | 2.402761785e15 |
| (7,3) 59 | 2.583236570e15 | -4.2e-5 | 2.404692704e15 | -2.2e-5 | 2.402718072e15 |
| (7,5) 93 | 2.583236497e15 | -2.8e-8 | 2.404680452e15 | -5.1e-6 | 2.402715036e15 |
Axis 0.99: steps fall by factors 4.7 and 4.0 - converging, tail not flat (last step 4.2e-5).
Axis 0.65: steps 2.2e-5, 5.1e-6 - flat. Lowest eigenvalues at (7,5), axis 0.99 root: 1.8e-9,
0.5092, 0.6638. Trial-space uncertainty registered for
check 6: 1.7e-4 (the (4,2)->(5,3) step at 0.99, the largest recent step).
Falsifier (lowest three eigenvalues per size, check 2 table): second eigenvalue 0.509 at every
size - isolated. Cost per residual (401x41): 1.1 s (13), 2.1 s (27), 3.0 s (45), about 4 s (59).

## Check 4: constant-J turning point versus the neutral point (once at two axis ratios)

Disposable driver: J fixed at the value of the neutral model's background, seven h_c points
(spacing 1e-3, 2e-3, 4e-3 relative), r_ratio by brent to |J/J0-1| < 4e-9, quadratic
(Chebyshev) fit of M_b (`mass_radius`, full-grid quadrature, O(h^2) surface error of
m0_radial.md check 2) and of M; vertex central energy density [1e15 g/cm^3]:
| axis | M_b vertex (1e-3/2e-3/4e-3) | M vertex (1e-3/2e-3/4e-3) | spread | neutral (5,3) | uniform-dOm (5,3) |
| --- | --- | --- | --- | --- | --- |
| 0.80 | 2.456830 / 2.456890 / 2.457068 | 2.457153 / 2.457208 / 2.457389 | 2.3e-4 | 2.458309 | 2.458104 |
| 0.65 | 2.404995 / 2.404495 / 2.404165 | 2.404359 / 2.404084 / 2.403946 | 4.4e-4 | 2.404746 | 2.402762 |
Axis 0.80: the neutral point lies 3.75e-4 above the highest turning estimate, 1.6 times the fit
spread: ORDERING VIOLATED (brief: STOP). Axis 0.65: inside the spread. Same-discretisation
comparison (uniform-dOm variant = projected turning analogue): neutral above it by 8.4e-5 (0.80)
and 8.2e-4 (0.65, flat in trial size 8.58/8.25/8.21/8.17e-4). Resolution at axis 0.80, (4,2): neutral
minus M turning point +8.7e-4 at 201x21, +5.9e-4 at 401x41; uniform-dOm minus M_b turning
+9.8e-4 and +5.8e-4. Not attributed (discretisation versus physics); see the stop below.

## Check 5: Takami, Rezzolla & Yoshida (2011) eq. 3, reported (once, (5,3))

Their fit F^2(rho_c, beta) (K=100, Gamma=2, e = rho + p, G=c=Msun=1; coefficients a_n, b_n of
their eq. 3), neutral line F^2 = 0 solved for rho_c at our beta = T/|W|; their fit uncertainty
sigma_max ~ 1e-6 in F^2 gives the rho_c band quoted.
| axis | our rho0_c [Msun units] | T/|W| | Takami rho_c | band | ours/Takami - 1 |
| --- | --- | --- | --- | --- | --- |
| 0.99 | 3.174803e-3 | 2.312e-3 | 3.171012e-3 | 2.7e-5 (8.4e-3) | +1.2e-3 |
| 0.80 | 3.050027e-3 | 4.754e-2 | 2.950662e-3 | 2.1e-5 (7.2e-3) | +3.37e-2 |
| 0.65 | 2.995981e-3 | 7.730e-2 | 2.841124e-3 | 2.3e-5 (8.1e-3) | +5.45e-2 |
Their line agrees with ours near zero rotation and falls 3-5 % below ours at T/|W| = 0.05-0.08,
where they report the neutral line moving to smaller densities than the turning-point line. Our
neutral points lie at (0.80) or within 4e-4 of (0.65) the turning-point estimates above.

## Checks 6, 7, 8 and dispatch (registered CTest, (3,1); variants also at (4,2), (5,3), (7,3))

6a. Delta j dropped (delta Omega a free uniform unknown, no paired row; N x (N+1) whitened rows):
normalised null defect |R v|/|R|_F 1.9e-16 / 1.5e-16 at e_c 2.0e15 / 3.2e15 (axis 0.99), against
the production null defect 1.43e-2 / 1.15e-2 there (lambda +4.49e-2 / -3.60e-2). Kernel away
from the neutral point: PASS at every trial size (1.4e-16..9.6e-17).
6b. delta Omega uniform with the total-J row replacing pointwise Delta j: root at axis 0.80 is
2.6e-4 (3,1), 1.4e-4 (4,2), 8.4e-5 (5,3) BELOW the production root; at axis 0.65 8.6/8.3/8.2e-4
below. Criterion "distinguishable by more than the trial-space uncertainty (1.7e-4)": MISS at
0.80, met at 0.65 - but in the direction opposite to the briefed expectation (the uniform-rotation
analogue of the turning point lies below the neutral point). The CTest prints the separation and
asserts only that the variant root exists (proposed ruling; not barred until the owner rules).
7. Guard: rigid point scaled 0.931, cylindrical 0.931; manufactured j-constant gradient (Omega
gradient chosen so that row 4 gives grad j = 0) 5.4e-17 / 5.1e-17: refused (<= 1e-3). On the
neutral models 0.662 (axis 0.99). Constructing a vanishing gradient on a full background is not
reachable: differential laws are refused before the guard (first version).
8. Refusals (status, NaN residual): non-GR 1, const_j 1, MPA1 1, n_PT 1, NaN enthalpy 1, lost
branch 5 (reference = one polar trial, threshold 0.99), GMRES at tolerance 1e-30 4 (Ritz moduli
of the last cycle 0.58-1.40 plus one 1.8e-13 from the round-off-level residual), nonrotating 1.
Empty constrained space: no physical background constructs it in this design (rank 0 only for an
all-relabeling trial space); the find_projected_mode path is test_neutral_continuation.f90:125.
Dispatch: `evaluate_neutral_constraint` with neutral_m = 0 returns -8.561537543091498e-03,
bitwise equal to the direct call. The SHOOT_2D finish/enrichment path for m=0
(`finish_axisymmetric_constraint`) is NOT exercised (no shooting run registered).
Registered: `test_m0_rotating`, 23 passed, 0 failed, 61.2 s wall, peak RSS 204 MB, 0 swaps.
