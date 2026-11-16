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
