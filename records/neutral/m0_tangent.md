# m=0 step 2a: frozen-state equilibrium residual and finite-difference tangent

Date 2026-11-15. Brief `~/.celephais/briefs/brief_m0_neutral_tangent_opus_20261115.md`
with its continuation. Start HEAD f0b8211 (dev; other sessions committed records/qnm and
wolfram files in between). Lane commits: 91578a4 (parameterisation), 17520c4 (adapter).
Outcome: checks 1, 3, 4, 5, 6 done; check 2 passes for the nonrotating family, is a
marginal pass for the rotating central-enthalpy family and FAILS for the rotating
axis-ratio family. The failure is attributed to the discrete equilibrium family, not to
the tangent (section "Attribution"). STOP for a ruling on the axis-ratio row; the CTest
program is written but not registered or committed.

## Design as built

Frozen-state map T: one unrelaxed `rotation_solver` iteration with r_e, enthalpy and
angular velocity frozen. State x = [rho, gama, alpha, ww, enthalpy, omg | r_e] in the
variables `rotation_solver` returns (r_e-normalised compactified grid; ww, omg physical);
size 6 SDIV MDIV + 1. Residual R = T - x on [rho, gama, alpha, ww], size 4 SDIV MDIV.
T contains no parameter: h_center is read only by `update_equatorial_radius`
(spin_updates_mod.f90:60) and r_ratio only through the |r_ratio-1| < epsilon switches, so
the known answer is J dx*/dp = 0, and dR/dp at fixed x is asserted bitwise zero.

`evaluate_axisymmetric_equilibrium_residual(x, fx)` (rotation_solver_mod.f90:238-292), in
the solver's order: refuse (fx = NaN) for non-GR, non-finite x, r_e <= 0, or a spherical
background with omg /= 0 (:258); save the touched para_mod fields; `rescale_metric(r_e^2)`
(:270, as :79); `update_eos_and_velocity(..., frozen_enthalpy=.true.)` (:271, as :95);
`get_all_targets` into local arrays (:273, as :99); targets assigned with weight 1 in place
of the relaxation; `impose_rigid_rotation` or `update_alpha_potential` with the branch of
:106-110 (:275-279); ww / r_e (:280, as :113); pack R (:286); restore fields; allocate and
release the workspace only if it was not allocated. Not called: update_equatorial_radius,
update_angular_velocity, relaxation, mass_radius, output_helper. Fresh caches: precompute
rebuilds every field cache per call (spin_integration_mod.f90:444); the saved r_e and Uryu
caches are untouched.

Shared procedures changed (exact-symbol `rg -n -w` over src, tests):
| Procedure | Change | Call sites |
| --- | --- | --- |
| `rescale_metric`, `impose_rigid_rotation` | internal -> module procedures, bodies unchanged (rotation_solver_mod.f90:210, :225) | :79, :107, adapter |
| `update_eos_and_velocity` | optional `frozen_enthalpy` skips the Bernoulli and rotation-law enthalpy (spin_updates_mod.f90:283-305) | rotation_solver_mod.f90:95, adapter |
| `apply_jacobian_fd` | public; residual may be shorter than x (relaxation_mod.f90:371); optional status 1 non-finite x/v, 2 step < 1e3 ulps of max|x| (:353, :368), 3 non-finite residual; jv = NaN on refusal | :234, :321 (jfnk only), adapter users |
| `pack/unpack_relaxation_fields`, `relaxation_vector_size` | field stacks (SDIV, MDIV, n) (:115-140) | none before; adapter, test |
Added: one procedure, the adapter. Nearest bodies: `rotation_solver` (converges, relaxes,
writes output at :186-188), shoot Jacobians (shoot_solver_2d_mod.f90:249: whole solves over
scalar parameters). Step rule kept: eps_fd = fd_eps max(1,|x|_2)/|v|_2, forward difference.
`jfnk_solve` stays untouched: no caller; unusable for the bordered solve (single 12-vector
GMRES cycle without restart, square residual).

## Backgrounds and check 1

Direct route as test_static_tide.f90:80-91 (sphere, then rotation_solver; output off), MPA1,
401x41, Legendre collocation, uniform rotation, e_c = 0.8e15, axis ratio 1 and 0.7.
shooting = SHOOT_2D and FIX2 = 'neutral' select the field criterion of
rotation_solver_mod.f90:125-129; neutral_equilibrium_tol = 1e-12 reached on the first
rung (no iteration stop). Iterations: nonrotating 33, rotating 62 from the nonrotating
seed, neighbours 28-53 from the background seed.

| Background | rms rho | rms gama | rms alpha | rms ww | packed max | bar (rho,gama,ww) |
| --- | --- | --- | --- | --- | --- | --- |
| nonrotating | 2.07e-13 | 3.03e-13 | 2.01e-13 | 0 | 2.80e-13 | 1e-11, pass |
| rotating 0.7 | 1.15e-12 | 1.16e-12 | 1.19e-12 | 1.89e-13 | 1.21e-12 | 1e-11, pass |
rms(R_f)/rms(x_f) per field; packed max = |R|_inf/|x|_inf.

## Check 2: eps ladder (D_rel = |J v + dR/dp|_inf/|v|_inf, v = packed dx*/dp)

dR/dp at fixed x is bitwise zero in every row (asserted). MPA1 (CI settings), dp/p as headed:
| fd_eps | nonrot h_c 1e-3 | nonrot h_c 3e-4 | rot h_c 1e-3 | rot h_c 3e-4 | rot axis 1e-3 | rot axis 3e-4 |
| --- | --- | --- | --- | --- | --- | --- |
| 1e-4 | 8.29e-6 | 8.26e-6 | 2.11e-5 | 1.65e-5 | 1.23e-3 | 6.82e-4 |
| 1e-5 | 8.55e-7 | 8.29e-7 | 7.82e-6 | 3.10e-6 | 1.02e-3 | 1.99e-4 |
| 1e-6 | 4.02e-7 | 1.20e-7 | 7.18e-6 | 2.05e-6 | 1.00e-3 | 1.43e-4 |
| 1e-7 | 9.99e-7 | 7.54e-7 | 7.20e-6 | 2.10e-6 | 9.98e-4 | 1.37e-4 |
| 1e-8 | 7.75e-6 | 7.91e-6 | 1.10e-5 | 8.37e-6 | 9.99e-4 | 1.34e-4 |
| 1e-9 | 7.26e-5 | 7.26e-5 | 7.73e-5 | 7.56e-5 | 9.91e-4 | 2.01e-4 |
| 1e-10 | 8.00e-4 | 7.96e-4 | 8.67e-4 | 8.66e-4 | 1.29e-3 | 1.01e-3 |
Round-off branch below fd_eps 1e-7: D fd_eps = 8e-14 in every family. Truncation branch
above 1e-6 (nonrotating: D/fd_eps = 0.08 at 1e-5). Chosen fd_eps = 1e-6 (minimum in 4 of 6
columns; the axis columns vary by < 7% from 1e-6 to 1e-8). Minima: nonrotating 4.0e-7 /
1.2e-7 PASS; rotating central enthalpy 7.2e-6 / 2.1e-6 MARGINAL PASS; rotating axis ratio
1.0e-3 / 1.3e-4 FAIL (> 1e-5).
Per block at fd_eps 1e-6, dp 1e-3 (rho, gama, alpha, ww): nonrotating 4.0e-7, 1.2e-7,
2.5e-7, 0; rotating h_c 7.2e-6, 1.2e-7, 1.8e-6, 7.1e-6; axis 9.3e-4, 1.6e-7, 1.5e-4, 1.0e-3.

## Attribution (axis-ratio failure, rotating marginal rows)

Disposable drivers (scratch, not tracked); each line is one observation.
1. J is not the source: D is flat in fd_eps over [1e-7, 1e-5] in the failing rows
   (axis 1.02e-3, 1.00e-3, 0.998e-3) while it falls with dp. Extra diagnostic dp/p = 1e-4
   (outside the registered pair): rotating h_c 6.6e-7, axis 2.1e-5. So the error is in the
   centred family difference v.
2. Surface-node switching is refuted as the MPA1 cause: the rotating h_c family has 0 nodes
   changing in/out of the star across p +/- dp, yet D is proportional to dp; the axis family
   has 6 (dp 1e-3) and replacing their enthalpy entries by one-sided differences leaves D
   at 1.000e-3.
3. Location: the largest defect and the largest change of v between dp 1e-3 and 3e-4 sit at
   nodes with H - H_min = 0.0254 (rotating h_c, s=0.45 mu=0.35) and 0.0256 (axis, s=0.41,
   mu=0.79). eos/MPA1.dat rows 5183-5186 (H = 0.02549-0.02557, e = 1.7e14 g/cm^3) carry an
   abrupt drop of d ln e/d ln H from 4.06 to 3.33 to 1.59; the PCHIP interpolant is C1
   with a large curvature there, so x*(p) bends sharply when a node's enthalpy crosses it.
4. Same code on the smooth N=1 K=100 polytrope (eos/neutral_N1_K100.dat, e_c 2.09967e15,
   axis 0.7): central-enthalpy families become smooth (v blocks change <= 1e-7 between dp)
   and D falls to the FD floor; the axis family still changes 7% in its enthalpy block,
   concentrated at polar nodes just outside the surface (s=0.4125-0.4325, mu >= 0.79):
   the polar surface sweeps grid nodes as the axis ratio changes.
| fd_eps | nonrot 1e-3 | nonrot 3e-4 | rot h_c 1e-3 | rot h_c 3e-4 | axis 1e-3 | axis 3e-4 |
| --- | --- | --- | --- | --- | --- | --- |
| 1e-5 | 5.57e-6 | 5.29e-6 | 6.15e-6 | 5.84e-6 | 3.83e-5 | 3.17e-5 |
| 1e-6 | 9.01e-7 | 6.22e-7 | 1.00e-6 | 6.95e-7 | 1.06e-5 | 3.95e-6 |
| 1e-7 | 1.10e-6 | 8.27e-7 | 1.22e-6 | 9.41e-7 | 8.87e-6 | 2.14e-6 |
| 1e-8 | 7.96e-6 | 7.73e-6 | 9.07e-6 | 8.82e-6 | 1.82e-5 | 1.22e-5 |
(1e-4, 1e-9, 1e-10 rows: 5.3e-5..3.2e-4, 8.1e-5..1.1e-4, 7.1e-4..1.2e-3.) Forward-difference
floor on this EOS: about 6e-7 at fd_eps 1e-6, a factor 1.6 under the bar.
Interpretation (not measured further): the axis-ratio known answer is limited by the
family's smoothness on both tables, by the MPA1 table feature (100x) and, on a smooth
table, by polar surface switching; the tangent instrument itself is consistent.

## Checks 3, 4, 6

3. Linearity (MPA1 rotating, fd_eps 1e-6, v = h_c tangent, w = axis tangent, dp 1e-3):
   |J(v+w)-Jv-Jw|/|v+w| = 1.6e-6, |J(v-w)-Jv+Jw|/|v-w| = 2.2e-6. Reported, not barred.
4. Discriminator: axis tangent with the omg block zeroed, D_rel = 0.610 (6.1e5 x bar; 610 x
   the correct-variant defect 1.0e-3). Pass.
6. v = 0 gives jv = 0 exactly, status 0. fd_eps = 1e-17 refused, status 2 (the guard
   catches steps under 1e3 ulps only; the round-off branch above is documented, not
   refused). NaN in v refused, status 1, jv NaN. Spherical background with a nonzero omg
   direction: status 3, jv NaN; a rotating state at r_ratio = 1 gives fx = NaN (without the
   refusal, spin_updates_mod.f90:286-287 and spin_integration_mod.f90:170-171, :410 would
   zero it silently). r_e = 0 refused. The residual leaves the para_mod fields and the
   workspace allocation bitwise unchanged (asserted).
Test program (MPA1, fd_eps 1e-6, dp 1e-3): `m0_tangent: 18 passed, 1 failed`; the failure is
the axis-ratio check 2 row. Command: `test_m0_tangent tests/neutral/m0_tangent.nml`.

## Check 5: byte identity

Reference: start-HEAD binaries built in build-tangent before the first edit, run back to back
with the new ones under the suite lock; stdout with timing lines removed plus
Cont/properties*.dat compared with cmp. After 91578a4 and after 17520c4: test_gr_uniform,
test_st_uniform byte-equal. After the last code commit (17520c4): test_gr_uniform,
test_gr_constj, test_gr_uryu, test_st_spherical, test_st_uniform, test_restart and
test_axisymmetric_fluid_rows (54 passed) byte-equal; physical_f_mode_relativistic mode file
md5 1aa93a23cb912ee25b15b9dc7aa37c8a for both binaries; the polytrope table regenerated by
the new build has md5 672a8a1fbbd060f0ac746c7d63fa1c2d, equal to the table already present.

## Cost and resources

One residual evaluation (401x41, workspace allocated by the adapter): 1.47e-3 s wall,
1.47e-3 s CPU (mean of 50). One background solve 30-60 iterations, < 0.1 s.
| Job | Wall | Peak RSS | Swaps |
| --- | --- | --- | --- |
| start-HEAD build (9 targets, -j 2) | 8.8 s | 202 MB | 0 |
| test program, MPA1 | 0.69 s | 44.7 MB | 0 |
| ladder driver, MPA1 / polytrope | 1.66 s / not timed | 43.9 MB | 0 |
| identity rows (6 equilibrium, 2 sides) | 5.9 s | 21.7 MB | 0 |
| fluid rows + relativistic mode (2 sides) | 11.4 s | not resolved | 0 |

## Inputs for 2b (not acted on)

- At r_ratio = 1 the map is the spherical map: angular derivatives are zero
  (spin_derivatives_mod.f90:60-63), targets and alpha come from the equator column
  (rotation_solver_mod.f90:225-232); non-radial m=0 directions are projected out.
- Eulerian enthalpy perturbations beyond s_e are clamped (spin_updates_mod.f90:301, :320).
- The state lives on the r_e-normalised compactified grid: a caller with perturbations at
  fixed physical coordinates must map them to fixed-s ones, including the r_e variation.
- `apply_jacobian_fd` treats |v|_2 <= epsilon (absolute) as zero (relaxation_mod.f90:362).
- Measured forward-difference minima at fd_eps 1e-6 are 1.2e-7 to 6.2e-7; a 2b bar below
  that needs a central difference.
- On MPA1, finite differences along an equilibrium family degrade wherever grid enthalpy
  crosses H = 0.0255 (the tangent itself is unaffected, observation 1).

## Unmeasured

Polytrope discriminator (check 4) and fixed point; other resolutions; differential rotation;
a central-difference tangent; the origin of the MPA1 table feature (crust-core region is
an assumption from e = 1.7e14 g/cm^3).

## Proposed ruling (STOP)

Keep check 2 barred, with the brief's marginal band, on the MPA1 central-enthalpy rows
(nonrotating pass, rotating marginal pass). Report the axis-ratio row
unbarred, with its dp pair and this attribution, and keep check 4 barred on it. Then
register the test in CTest and Makefile, add the docs/TESTING.md row, and commit. Reopen an
axis-ratio known answer only with a smoother table and a polar-surface-aware family
difference, if 2c needs one.
