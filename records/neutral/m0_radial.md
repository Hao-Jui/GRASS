# m=0 step 2b: nonrotating (radial) neutral point from the discrete tangent and the fluid rows

Date 2026-11-15. Brief `~/.celephais/briefs/brief_m0_neutral_radial_opus_20261115.md` with its
continuation (rulings 1-6). Start HEAD d56d17c (dev; acceptance read at 4ffd8e7, only docs and
wolfram commits from other sessions in between). Lane commits: d490a3a (module, build lists),
fd88fc9 (test, namelist, test lists, docs/TESTING.md), this record.

Outcome. Polytrope (N=1, K=100) at 401x41: check 1 passes; R_d agrees with the derivative of
the solver baryon integral truncated at the surface node to <= 3.9e-6 (bar 1e-4), but **check 2 as
briefed misses**: against the full-grid `mass_radius` M_b the gap is 1.57e-4, 1.66e-4, 2.66e-4.
The gap is the reference quadrature across the surface kink (second order: 6.3e-4, 1.6e-4,
3.9e-5 at SDIV 201, 401, 801), not a missing term of the coordinate map (section "Check 2").
Per the brief this is a STOP; the CTest encodes the proposed ruling (truncated reference, the
full-grid gap printed). Check 3 passes (root of R_d -5.9e-5 from the M_b maximum), check 6
passes. MPA1 is reported per term (ruling 4: its first-law gap is 9.7e-3 > 1e-5): R_d misses by
5-26% because the Eulerian representation is not resolved in the MPA1 crust at 401.

## Design as built

`src/neutral/axisymmetric/radial_neutral_mod.f90` (231 lines).
- `solve_radial_neutral(x, fd_eps, R_d, psi, status, normalization, equilibrium_rows, eulerian)`
  (:37). x is the packed frozen-state vector of `evaluate_axisymmetric_equilibrium_residual`.
  Unknowns psi = [delta_s rho, gama, alpha on all SDIV nodes; delta_s H on the fluid nodes
  1..n_fluid-1; delta r_e/r_e], n = 3 SDIV + n_fluid (704, 1404, 2804 at SDIV 201, 401, 801).
  delta_s H on the surface node (s_gp(n_fluid) = 0.5(1-1e-9)) is pinned to zero: the material
  surface stays on s_e and the clamp-kinked surface column of J is never used.
- Metric rows: one central `apply_jacobian_fd` per unknown (:81), the radial profile spread over
  all MDIV columns, column-1 entries of the rho, gama, alpha residual blocks (3 SDIV rows); the ww
  row vanishes identically for delta omega = delta Omega = 0 and is dropped. Workspace allocated
  once around the loop.
- Euler rows (:93-98): U_i - U_1 = 0, i = 2..n_fluid, U = delta_s H + (delta_s gama + delta_s
  rho)/2. With d_s H = -d_s nu inside the star (solver Bernoulli, spin_updates_mod.f90:288) the
  Eulerian and fixed-s forms of U coincide exactly, so delta r_e enters only J and the baryon row.
- Bordered solve: [A; q^T] psi = e_n by `dgesv` (:107), q = e_(central delta H) unless
  `normalization` is given; NaN refusal on non-finite or zero q and on info /= 0. The central
  delta_s H equals delta_E H (r d_r vanishes at r = 0) and the solver keeps H(0) = h_center
  (spin_updates_mod.f90:60, :288), so psi_0 = dx*/dh_center.
- Eulerian map (:114-121): delta_E q = delta_s q - s(1-s) d_s q (delta r_e/r_e) for rho, gama,
  alpha (stored fields are physical, items (i) of the acceptance), delta_E H = delta_s H +
  s(1-s) d_s nu (delta r_e/r_e) on the fluid nodes; d_s by `deriv_s_and_ss_1d`.
- `radial_baryon_compatibility(x, delta, R_d, status, euler_row)` (:135): per fluid node i >= 2,
  `prepare_point_geometry` at mu = 0 (:179) with jets from `deriv_s_and_ss_1d` and ds/dr =
  (1-s)^2/r_e, EOS at max(H, enthalpy_min) (:183), c_s^2 from `p_at_e_dual`, n from `n0_at_e`
  (analysis_mod.f90:409-410 convention), delta n = n delta H/c_s^2 (row 7, :189),
  `potential_variation_metric` (:195), `evaluate_axisymmetric_fluid_rows` at s = 0 with zero
  displacement (:200). delta beta = rows(3) u^t sqrt(-g) (:203); R_d = 4 pi int_0^R delta beta dr
  = -4 pi (beta xi^r)(R) by `integrate_profiles` over nodes 1..n_fluid (:206), in mass_0 units.
  xi^r itself is not formed (beta xi^r = -cumulative integral if needed).
- Surface node in the quadrature: it closes the d01gaf panel set with weight 0.32986 DS (next
  nodes 1.3208, 0.7667, 1.1014 DS; trapezoid would give 0.5) and carries the one-sided EOS limit.
  The quadrature stops there because delta_E beta jumps to zero outside the star; integrating
  across that jump would be first order.
- `radial_background` (private, :213): refuses size, non-GR, n_PT > 0, s_pwr /= 1, r_ratio /= 1,
  Omega_e /= 0, non-finite x, r_e <= 0, nonzero ww or omg, surface not on a node within 1e-4 DS
  of s_e (as stationary_f_mode_mod.f90:543-547), h_center <= H_min, |H(surface) - H_min| > 1e-6
  (h_center - H_min).

Procedures added: the two public ones above and the private refusal helper. Searches as in the
acceptance (no Eulerian-map, baryon-variation or bordered body; nearest: `mass_radius`
analysis_mod.f90:4, `solve_static_tide` stationary_f_mode_mod.f90:508, `find_projected_mode`
f_mode_continuation_mod.f90:13). Shared procedures changed: none, so no call sites move.
Deviations from the shared bodies, each ruled at acceptance: integrated Euler row instead of
rows(5) (axisymmetric_fluid_rows_mod.f90:77; reason: the clamp kink at spin_updates_mod.f90:320);
`deriv_s_and_ss_1d` jets instead of `field_jets` (its matrices are built only in the private
prepare_stationary_grid, stationary_f_mode_mod.f90:470-479); `select_physical_overlap` not needed.
The test replicates the analysis_mod.f90:92 baryon integrand (column 1) for the truncated
reference (`truncated_baryon_mass`); it reproduces mass_0 to 10 digits on the full grid.

## Check 1: kernel (once per EOS, background below the maximum)

A = metric + Euler rows, (n-1) x n, unknown r_e scaled as delta r_e/r_e. Reference tangent:
centred solver differences at dp/p = 1e-5. D_rel = |J t|_inf/|t|_inf (central, fd_eps 1e-6).
| EOS, SDIV, e_c | sigma_1 | sigma_(n-1), _(n-2), _(n-3) / sigma_1 | 1-|overlap| | sine | no r_e: smin/smax | D_rel |
| --- | --- | --- | --- | --- | --- | --- |
| N1, 401, 2.0e15 | 36.14 | 8.57e-4, 2.05e-3, 3.70e-3 | round-off | 1.1e-8 | 3.54e-4 | 7.19e-8 |
| N1, 201, 2.0e15 | 26.60 | 1.61e-3, 3.83e-3, 5.28e-3 | round-off | 8.5e-9 | 6.60e-4 | 6.74e-8 |
| N1, 801, 2.0e15 | 50.04 | 4.42e-4, 1.06e-3, 2.60e-3 | round-off | 7.7e-9 | 1.84e-4 | 6.65e-8 |
| MPA1, 401, 1.7e15 | 44.27 | 6.82e-4, 1.62e-3, 2.13e-3 | 3.9e-8 | 2.8e-4 | 2.57e-4 | 1.54e-7 |
Bars sigma_(n-1) >= 1e-5 sigma_1, 1-|overlap| <= 1e-5, no-r_e sigma_min >= 1e-5 sigma_max: pass
in every row. The family tangent's surface delta_s H is 7.1e-10 (pinning consistent). The
nonrotating polytrope central-mode D_rel (2a left it unmeasured) is 7.2e-8 at 401.

## Check 2: baryon row versus the solver's M_b (polytrope 401, then per term)

Reference dp agreement (1e-5 vs 1e-4, over the sequence scale): 6.5e-7, 1.2e-6, 2.0e-6.
Gap: relative away from the maximum, absolute over max|dM_b/dh| = 0.4725 near it.
| e_c | R_d [Msun] | solver dM_b/dh, dp 1e-5 | gap vs solver (1e-5, 1e-4) | truncated dM_b/dh | gap vs truncated (1e-5, 1e-4) |
| --- | --- | --- | --- | --- | --- |
| 2.0e15 | 4.725126100e-1 | 4.725867520e-1 | 1.57e-4, 1.58e-4 | 4.725119461e-1 | 1.4e-6, 7.6e-7 |
| 2.6e15 | -5.651684149e-3 | -5.573157953e-3 | 1.66e-4, 1.67e-4 | -5.652469839e-3 | 1.7e-6, 4.9e-7 |
| 3.2e15 | -2.868908911e-1 | -2.868144773e-1 | 2.66e-4, 2.70e-4 | -2.868919992e-1 | 3.9e-6, 6.2e-7 |
Per term at 2.0e15 (disposable drivers, relative to dM_b/dh): G - ref = 8.4e-7 (G = central
difference of `mass_radius` along psi: psi is the family tangent); truncated-quadrature fixed-s
derivative R_s - G = 3.5e-4; R_d - R_s = -5.0e-4 of which the relabelling identity R(m) = 3 M_b
on the truncated quadrature contributes 4.4e-8 (m = pure r_e relabelling direction) and the rest
is 3 (delta r_e/r_e)(M_b truncated - M_b full grid). The full-grid replica equals mass_0 to 10
digits; truncating its s-quadrature at the surface node changes M_b by 4.05e-5 and dM_b/dh by
-1.57e-4; R_d against it 1.4e-6. Order: gap vs solver 6.29e-4, 1.57e-4, 3.88e-5 at 201, 401, 801
(ratios 4.0, 4.0); M_b truncated - full 1.62e-4, 4.05e-5, 1.01e-5; gap vs truncated 4.8e-6,
1.4e-6, 7.6e-7. EOS consistency n/c_s^2 versus d n0(e(H))/dH: <= 6.6e-9 inside, 8.5e-6 at H = 1e-9.
Conclusion (measured): no coordinate-map term is missing; the briefed reference integrates across
the surface kink with d01gaf (analysis_mod.f90:117, :129), which is second order there.
Wrong variant (fixed-s perturbation in the fluid rows): gap 12.5 (polytrope), 6.5 (MPA1). Pass.

MPA1, 401, reported per term (ruling 4; first-law gaps below exceed 1e-5):
| e_c | R_d | solver dM_b/dh | truncated | gap vs solver | G - ref | R_s - G | R_d - R_s |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 1.7e15 | 4.6868e-1 | 6.3362e-1 | 6.3376e-1 | 0.260 | -2.5e-6 | 1.1e-3 | -0.261 |
| 2.1e15 | 6.8843e-2 | 1.7343e-2 | 1.7415e-2 | 0.081 (abs) | -1.5e-4 | 5.1e-3 | 2.96 (rel. to small ref) |
| 2.5e15 | -3.1370e-1 | -2.9725e-1 | -2.9727e-1 | 0.055 | 7.6e-6 | -4.2e-5 | 0.055 |
The miss is R_d - R_s, the relabelling identity on the grid: R(m)/3 - M_b = -4.97e-2, +4.00e-2,
+1.89e-2 at SDIV 201, 401, 801 (polytrope 3.3e-7, 4.4e-8, 9.0e-9). Location: the chain-rule
slope (n/c_s^2) d_s H departs from the grid slope of n by 0.53 of max|dn/ds| at node 196 (s =
0.4875, H = 0.0255), where c_s^2 falls from 2.9e-2 to 6.8e-3 between adjacent nodes (the MPA1
table feature of m0_tangent.md:94-98); n drops by 1e4 over the last 5 nodes (polytrope: 2.7e-5).
The fixed-s form agrees with the solver to 1e-3 (R_s - G), so the Eulerian representation, not
the tangent, is unresolved in the crust at 401.

## Check 3: neutral point (R_d root by brent_core, maxima by 7-point quadratic fits)

Fit: cheb_std_base degree 2 on h_center(1 + 2e-3 k), k = -3..3, around the 2.6e15 background.
| EOS, SDIV | e_c root of R_d | e_c max M_b | e_c max M | root-M_b | root-M | M_b-M |
| --- | --- | --- | --- | --- | --- | --- |
| N1, 401 | 2.590575300e15 | 2.590728914e15 | 2.590756002e15 | -5.93e-5 | -6.97e-5 | -1.05e-5 |
| MPA1, 401 | 2.157610860e15 | 2.116446675e15 | 2.117802776e15 | 1.95e-2 | 1.88e-2 | -6.4e-4 |
Polytrope: pass (bar 1e-4). Sign change, R_d [Msun]: +2.450e-2 at h_c 0.487672, -2.430e-2 at
0.497474 (bracket), -3.14e-4 at 0.492593, +9.5e-8 at 0.4925297, -1.6e-10 at the root 0.49252971;
backgrounds +0.4725 (2.0e15), -5.65e-3 (2.6e15), -0.2869 (3.2e15). MPA1: reported, not barred;
its root inherits the crust error of check 2.

## Check 4: first law from the sequence (gap = |dM/dh - E dM_b/dh| / |dM/dh|, dp/p 1e-5)

| EOS | e_c | dM/dh [Msun] | E dM_b/dh | E = h/u^t | gap |
| --- | --- | --- | --- | --- | --- |
| N1 | 2.0e15 | 3.658012e-1 | 3.657806e-1 | 0.773997 | 5.6e-5 |
| N1 | 2.6e15 | -4.199028e-3 | -4.210512e-3 | 0.755498 | 2.7e-3 (small numbers) |
| N1 | 3.2e15 | -2.130461e-1 | -2.130521e-1 | 0.742822 | 2.8e-5 |
| MPA1 | 1.7e15 | 3.894816e-1 | 3.932444e-1 | 0.620635 | 9.7e-3 |
| MPA1 | 2.1e15 | 1.134745e-2 | 1.038015e-2 | 0.598519 | 8.5e-2 |
| MPA1 | 2.5e15 | -1.740757e-1 | -1.740219e-1 | 0.585434 | 3.1e-4 |
Polytrope: the maxima of M and M_b differ by 1.05e-5 in e_c on this grid (check 3). The MPA1
first-law gap is not attributed (the n/c_s^2 identity holds to <= 1.4e-6 at five H values; the
crust resolution is the candidate, unverified).

## Check 5: resolution (polytrope)

| SDIV | e_c root of R_d | e_c max M_b | root-M_b | cpu s per R_d |
| --- | --- | --- | --- | --- |
| 201 | 2.589992819e15 | 2.590538294e15 | -2.11e-4 | 0.72 |
| 401 | 2.590575300e15 | 2.590728914e15 | -5.93e-5 | 2.73 |
| 801 | 2.590719795e15 | 2.590775197e15 | -2.14e-5 | 10.84 |
The root rises monotonically: +5.825e11, +1.445e11 (ratio 4.03, second order); the 201 run alone
misses the check-3 bar (2.1e-4), which is registered at 401 only.

## Shared derivative Euler row on the solution (ruling 2, once)

max|rows(5)| r_e/(E |U|) on the psi_0 solution: nodes 2..surface-4: 1.6e-11, 3.2e-11, 6.5e-10
(SDIV 201, 401, 801; MPA1 401 1.1e-11); last four nodes: 2.2e-2, 1.1e-2, 5.6e-3 (MPA1 4.4e-2).
In the interior the derivative form agrees with U uniform to round-off; within four nodes of the
surface its one-sided stencils leave a first-order residual.

## Check 6 and 7

Refusals (status, NaN R_d and psi): rotating axis ratio 1, angular velocity 1, scalar-tensor 1,
non-finite state 1, surface enthalpy off s_e 1, phase transition 1, zero and non-finite
normalisation 1, normalisation equal to a row of A (singular border, exact zero pivot) 4,
non-finite perturbation in the baryon row 1. Registered: `ctest --test-dir build-radial -R
'^test_m0_radial$'` -> `m0_radial: 21 passed, 0 failed`, 27.2 s.
Check 7, once after the last code commit (fd88fc9; binaries rebuilt at 3b518d8), start-HEAD
d56d17c binaries run back to back with the new ones under the suite lock: test_gr_uniform and
test_st_uniform Cont/properties*.dat byte-equal and stdout byte-equal without the timing lines;
test_m0_tangent (19 passed) and test_axisymmetric_fluid_rows (54 passed) stdout byte-equal;
physical_f_mode_relativistic mode md5 1aa93a23cb912ee25b15b9dc7aa37c8a on both sides. No file in
src/theory or src/core changed. Rows 14.0 s wall, peak RSS 801 MB (the f-mode driver), 0 swaps.

## Cost and resources

One R_d = n central tangent applications (2 residual evaluations each) + one dense LU; wall
equals CPU (single thread): 0.72 s (704 unknowns), 2.73 s (1404), 10.84 s (2804).
| Job | Wall | Peak RSS | Swaps |
| --- | --- | --- | --- |
| start-HEAD reference build (5 targets, -j 2) | 11.5 s | 213 MB | 0 |
| CTest polytrope 401 (incl. SVD of 1403 x 1404) | 27.2 s | 102 MB | 0 |
| polytrope 201 / 801 runs | 8.2 s / 149 s | 47 / 266 MB | 0 |
| MPA1 401 run | 34.2 s | 104 MB | 0 |

## Unmeasured

Rotating backgrounds; MPA1 above 401 for R_d (identity residual 1.9e-2 at 801, still falling);
xi^r profile; the singular-border refusal only through an exactly repeated row; check 4 for the
polytrope at other resolutions.

## Inputs for 2c (what does not carry over to a rotating background)

- The integrated Euler row is exact only at Omega = 0; rotating Euler is d_A U = delta Omega
  d_A(u^t u_phi) (paper eq. radial-euler) and needs the derivative rows 5:6, whose near-surface
  residual on an exact solution is 1e-2 (scaled) at 401.
- d_s H = -d_s nu and the pinned surface node use the uniform E and a surface on s_e in every
  direction; a rotating surface is on s_e only at the equator and sweeps polar nodes
  (m0_tangent.md:99-103).
- The spherical map reduces J to column 1 (dense n ~ 3 SDIV); a rotating J has ~6 SDIV MDIV
  unknowns: dense assembly is out, a matrix-free bordered solve is needed.
- q = central delta H and one border suffice only because the radial kernel is the h_center
  family; rotation adds the axis-ratio and angular-momentum directions and the axial pair
  (delta omega, delta Omega, Delta j row), decoupled here.
- With a crust (MPA1) the Eulerian baryon row is unresolved at 401 while the fixed-s form is
  consistent; either resolve the surface layer or evaluate the compatibility in the fixed-s form.
- The reference quadrature convention (full grid across the surface versus truncated) moves
  dM_b/dh at second order (1.6e-4 at 401).
