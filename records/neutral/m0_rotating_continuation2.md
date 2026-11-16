# m=0 step 2c, continuation 2: design as built, byte identity, paper mismatch, stop

Continues records/neutral/m0_rotating.md (same date, brief and HEAD chain).

## Design as built

`src/neutral/axisymmetric/axisymmetric_neutral_mod.f90`:
- `solve_axisymmetric_neutral(j_max, k_max, fd_eps, linear_tol, reference_coefficients, min_overlap,
  result, variant, reference_radius, reference_profile)` reads the converged background from
  para_mod, as `solve_stationary_f_mode` does. Refusals (status /= OK, residual NaN): non-GR,
  solver_type /= uniform, n_PT > 0, s_pwr /= 1, uniform angular collocation, MDIV < 5, a table
  other than `neutral_N*` (`shortcut:` comment, pending the owner ruling on realistic tables),
  Omega_e <= 0 or |r_ratio-1| < 1e-3, non-finite fields, failed local rows, vanishing or
  turning-over angular-momentum gradient (min varpi|grad j|/(2j) <= 1e-3 or a non-positive
  cylindrical slope), refused tangent, GMRES non-convergence (Ritz moduli recorded), empty space
  after the relabeling rank decision, lost / degenerate / complex branch.
- Local maps per point (`prepare_local_maps`): 11 calls of the shared rows at unit inputs give
  rows 3, 4, 7 and delta E as linear maps of the displacement jets (xi^r, xi^theta, d_r xi^r,
  d_theta xi^theta), the potential values and (delta n, delta h, delta Omega); the 3x3 fluid block is
  inverted with columns scaled by (n, h, 1) and rows 3, 7 by 1/n, 1/(n h). Background slopes:
  grad H = grad ln u^t (first integral), grad n = (n/c_s^2) grad H. Solver-grid nodes off the
  axis and centre use stored enthalpy and solver-grid jets (radial matrices of
  `prepare_stationary_grid`, theta matrices from D_mu, D2_mu); pole and centre values by
  three-point quadratic extrapolation; nodes within 1e-6 (h_c - H_min) of the floor carry nothing.
- Metric response: matvec = one central `apply_jacobian_fd` on [v; P v; 0] (delta r_e = 0), RHS
  one application on [0; a_i; 0]; `solve_gmres` restart 30, 4 cycles, stop at linear_tol |rhs|.
- Quadrature: `surface_fitted_quadrature` (n_s Gauss-Legendre nodes per ray up to s_*(mu) plus
  the surface node), delta potentials regridded quadratically in angle and interpolated in s.
- A = sum w [(dE + j dOm)_i b_j + dOm_i dj_j], w = dV n u^t; G from samples
  [sqrt(E c_s^2) b; sqrt(kappa~) Omega-hat]; SVD whitening (relative rank 1e-6), then
  `find_projected_mode` and `select_physical_overlap` unchanged; coefficients mapped back.
- Entry: `neutral_request_status`, `require_neutral_solver`, `evaluate_neutral_constraint`,
  `reset/accept_neutral_reference`, `finish_neutral_constraint` branch on neutral_m = 0
  (`evaluate_axisymmetric_constraint`, `finish_axisymmetric_constraint`); residual = lambda;
  fd_eps M0_FD_EPS = 1e-6 and the true-residual bar M0_TRUE_RESIDUAL_TOL = 1e-6 echoed in the
  banner; m>=2 paths textually unchanged. No parameter schema change.

Procedures added (searches as at acceptance: one Krylov body in src; no bilinear / canonical /
whitening / Ritz / extrapolation / ring-constraint body): solve_axisymmetric_neutral (nearest
solve_stationary_f_mode, stationary_f_mode_mod.f90:56: two-field SF metric and m>=2 velocity
inversion; solve_radial_neutral :37: dense column-1, Omega = 0), prepare_local_maps,
scaled_angular_momentum_gradient, displacement_trial_count, embed_displacement_coefficients
(nearest neutral_constraint_mod.f90:76-80, single-family layout), write_axisymmetric_mode (nearest
write_stationary_f_mode, physical_mode fields differ), lagrange_weights/lagrange3 (toolkit `interp`
is uniform-grid 9-point only), internal helpers of the solver; public `solve_gmres` is the moved
body of gmres_jfnk_step. Shared changes and call sites: m0_rotating.md table.

## Check 9: byte identity (after the last code commit 7c2de04; the set was also run at b78ea00)

Start-HEAD binaries (ab88da7 code) against the new ones, back to back under the suite lock:
test_gr_uniform, test_gr_constj, test_gr_uryu, test_st_uniform, test_st_spherical (stdout and
Cont/properties*.dat byte-equal), test_restart (properties equal; stdout differs only in the
`Regrid-read` timing line), test_axisymmetric_fluid_rows, test_m0_tangent, test_m0_radial,
test_neutral_trial_functions, test_neutral_energy_projection, test_neutral_continuation,
test_neutral_derivatives, test_stationary_metric, test_static_tide, physical_f_mode_driver
(stdout and mode file equal; md5 1aa93a23cb912ee25b15b9dc7aa37c8a). 74.6 s, peak 801 MB, 0 swaps.
Named rows `ctest -R '^(test_neutral_|test_stationary_metric|test_static_tide|physical_f_mode_|
test_m0_|test_axisymmetric_fluid_rows)'`: 20/20 passed, 128.5 s (run without the suite lock; no
other suite was running). test_neutral_dispatch passes with the retired deferral message replaced.

## Paper statements the code no longer matches (manuscript not edited; owner to rule)

~/ptmp/Manuscript/GRASS/main.tex, subsection "Onset of dynamical instabilities" (:704-):
1. eq. radial-ket and "eight linear equations for the eight entries" (eq. radial-operator): the code
   expands only (zeta^r, zeta^theta); U (via f), delta Omega and delta n are solved pointwise from
   eqs. radial-baryon, radial-angular-momentum and the EOS; the four potentials are not unknowns
   but the frozen-state tangent response.
2. "Displacements that are tangent to the surfaces of constant j and carry no baryon flux ... are
   removed": removed by a rank decision on the (b, Omega-hat) samples; near ones are kept.
3. eq. radial-free-surface as a condition: implied by eq. radial-baryon (c_s^2 -> 0), reported.
4. eq. radial-bordered (R_d with fixed ket b and bra q): the code's scalar is lambda of the
   energy-form pencil A y = lambda G y on the tracked branch, as eq. neutral-eigenproblem.
The nonrotating paragraph (eqs. radial-first-law, radial-turning-point) still matches 2b.
Also eq. radial-euler: imposed only weakly (projected against the trials in the energy form).

## Cost and resources (single thread; wall = CPU within 2 %)

Per residual at 401x41: 1.1 s (13 trials), 2.1 s (27), 3.0 s (45), about 4 s (59); every trial's
metric response takes 14 GMRES matvecs (one central tangent each, 3.4-3.7 ms) plus two; a root
by brent 12-15 residuals. Background solve < 0.1 s from a nearby seed.
| Job | Wall | Peak RSS | Swaps |
| --- | --- | --- | --- |
| start-HEAD build, 18 targets, -j 2 | 14.4 s | 204 MB | 0 |
| Wolfram A / B / C | 2.0 s each | 89 / 89 / 180 MiB | 0 |
| test_m0_rotating (registered, (3,1)) | 61.2 s | 204 MB | 0 |
| check 1 three roots (4,2) / (5,3) | 45.7 / 66.5 s | 219 / 302 MB | 0 |
| variants and roots at axis 0.65, (7,3) | 242.5 s | 438 MB | 0 |
| turning-point sequence (7 points) | 2.4 s | 21 MB | 0 |
| byte-identity set, final | 74.6 s | 801 MB (f-mode driver) | 0 |
| neutral ctest rows (20) | 128.5 s | not resolved | 0 |

## Unmeasured

801x81; MPA1 and any realistic table (refused); the SHOOT_2D finish/enrichment path for m=0;
axis ratios below 0.65; the solver-grid pole/centre extrapolation error in isolation; the
attribution of the metric-part asymmetry; Takami's turning-point line (no formula given).

## STOP (pre-registered branch: check 4 ordering violated)

Measured: at axis ratio 0.80 the neutral point (5,3) lies 3.75e-4 above the highest of six
turning-point estimates (spread 2.3e-4); at 0.65 it is inside the spread (4.4e-4). Against the
projected turning analogue (uniform delta Omega, same discretisation) the neutral point lies above
by 8.4e-5 (0.80) and by 8.2e-4 (0.65, trial-converged to 5e-6). Against Takami et al. the neutral
point is 3.4 % (T/|W| 0.048) and 5.5 % (0.077) higher in rest-mass density, beyond their 0.7-0.8 %
fit band; at T/|W| 0.002 it agrees to 1.2e-3. The nonrotating limit (check 1) passes at (5,3).
Not established: whether the excess over the turning point is discretisation (it fell from 8.7e-4
to 5.9e-4, (4,2), between 201x21 and 401x41) or the physics of the j-conserving zero-frequency
problem. Interpretation, unverified: if uniform rotation minimises the energy at fixed N and J,
the turning point is the secular onset and the j-conserving (dynamical) onset cannot precede it,
which is what this solver finds; this contradicts the brief's reference (c) and Takami's line.
Proposed rulings, one per branch:
(a) Discretisation candidate: one 801x81 run at axis 0.80, (5,3), of the neutral root, the
    uniform-dOm root and the turning sequence (~15 min, ~0.6 GB). If the excess falls below the
    turning-point spread, accept checks 4 and 6b at 401 with that evidence.
(b) Physics candidate: if the excess persists at 801, rule on the reference: reference (c) as
    briefed ("neutral <= turning point") versus the energy argument above, and how check 5 is read.
(c) Either way the CTest keeps check 6b report-only (separation printed) until the ruling.

## Owner-funded run (ruling 2026-11-15, branch (a)): 801x81, axis 0.80, (5,3), once

Same program and settings as the 401x41 row (`test_m0_rotating` with a scratch namelist:
SDIV=801, MDIV=81, j_trial=5, k_trial=3, axis_deltas=1e-2 as the branch-reference step, variant
axis 0.80; refusals off), then the disposable turning driver with J fixed at the neutral model's
background (J = 1.316728105763), seven points, spacings 1e-3 / 2e-3 / 4e-3. Central energy density
[1e15 g/cm^3]; excess = neutral over the highest of the six turning estimates; spread = (highest -
lowest)/highest; gap = (uniform-dOm - neutral)/neutral.
| grid, trials | neutral | uniform dOm | M_b vertex (1e-3/2e-3/4e-3) | M vertex (1e-3/2e-3/4e-3) | excess | spread | gap |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 201x21, (4,2), 2e-3 only | 2.460263098 | 2.459710728 | - / 2.457314534 / - | - / 2.458112470 / - | 8.75e-4 | 3.25e-4 (2 est.) | -2.25e-4 |
| 401x41, (5,3) | 2.458308956 | 2.458103517 | 2.456829731 / 2.456889733 / 2.457068417 | 2.457152510 / 2.457208295 / 2.457389124 | 3.74e-4 | 2.28e-4 | -8.36e-5 |
| 801x81, (5,3) | 2.457941554 | 2.457755352 | 2.457493163 / 2.457520854 / 2.457635378 | 2.457539223 / 2.457573368 / 2.457712124 | 9.34e-5 | 8.91e-5 | -7.58e-5 |
Pre-registered branch: excess (9.34e-5) > spread (8.91e-5) at 801x81 - stated, no further run.
Branch-reference step at axis 0.99 on the way: root 2.583270354e15, first overlap 0.99892; lowest
eigenvalues at that root 1.6e-9, 0.5093, 0.6687; 15 passed, 0 failed in the program's own checks.
Resources: program 683.6 s wall, 677.7 s CPU, peak RSS 1.394 GB, 0 swaps; turning driver 8.0 /
8.0 / 8.1 s, 73 MB, 0 swaps; build (-j 1) 21.5 s, 291 MB. Swap used 2546.25 MB before, between
and after (unchanged). Load: a concurrent ninja -j 2 build of another project ran throughout;
wall times include that load.
