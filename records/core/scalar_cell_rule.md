# Scalar-tensor field in the cell Green rule

2026-11-27, code `0680e05`, test `0485733`, on eda7247. Design: `scalar_kernel_moments.md` (the Wolfram-checked split form).
## Change
Under GREEN_CELL with `has_scalar`, U = e^(gama/2) sphi is route 5 of `cell_green_targets` (`spin_integration_mod.f90`): even
multipoles, the U-form source at every mass (`transformed_scalar`), matter -2 pi B A^4 (e-3p) U e^(2 alpha) from the two
existing EOS weights (e-3p = (e+p)-4p), field part as in the native source. Kernel: D_n = I + O with d K(r, r_b), d J(r_a, r)
from `spherical_k_transfer` (omega-weight form) and `spherical_i_transfer` (H_l up to x = 1, then (1+Delta/x) e^(-Delta) f(x)/f(y),
f from H with exp(-x) apart below X_l = max(2, l(l+1)), finite sum above). `cell_kernel_moments` gains `scalar_mass`: pieces of
optical width <= 4, inner/outer windows of depth D (40 + 8k, the record's B_in/B_out <= 1e-15) above width 40, transfers factored at
the piece ends. Tables per (grid, lambda = m r_e, band) in `prepare_cell_rule`; transport by per-cell K, J in `cell_green_column`;
`matter_piece_moments` route 5; first integral + B/4 (sphi^2 - sphi_c^2) (`ray_first_integral`); `green_evaluate` optional
`scalar` (sphi, d/ds), used for the polar radius term (`spin_updates_mod.f90`) and the SACRA export (`green_evaluate_matter`). Both
refusals removed. No new parameter, module or selector value; GR keeps n_hi(5) = -1 and the native zero scalar route.
Not inherited from the native route: the mass switch (`spin_workspace_mod.f90:10`; no threshold, lambda = 0 gives the power law
exactly) and the clipped tables (`toolkit_mod.f90:145-157`, never called by the cell route). Unchanged: the frozen residual refuses ST
(`rotation_solver_mod.f90:267`); route 5 forms no curvature (jets feed only perturbation solvers, all refuse ST).
New bodies (owner-approved): `spherical_k_transfer`, `spherical_i_transfer` (nearest `spherical_k_value`, `spherical_i_value`,
`bessel_even_tables`: unscaled, clipped at 1e98, exp overflow past 709); extraction `spherical_i_power_series` (from
`spherical_i_series`, cap 64 -> 1024 terms, native x < 1e-3 unaffected); predicate `transformed_scalar`.
Design steps refuted on the way (code removed): ratio^l H(x_u)/H(x_v) up to X_l: H ~ e^x turns the rounding of x into x eps
(3.5e-14 at x = 320), moments missed the 1e-14 test (K3 abort, cell 400); depths measured from the anchors: Delta eps noise at
Delta ~ 294 (K1, lambda 1.66, cell 399). Both fixed as above.
## Measurements (scratch copies, CI panel at GREEN_CELL, one thread)
- K1 (`k1_check`, 401 unless noted): K vs native tables 2.9e-15; J, d 1.3e-15, 5.6e-16 for x <= 20 (native Miller); above x = 20 the
  native upward recurrence differs by 5.8e-11 (native's error). lambda = 0: (2l+1) moments vs power tables 4.6e-13, linear in p on the
  centre cell (adjacent 1); 2.1e-14 at 101. Split form (whole cell vs halves joined by transfers) 2.5e-14 at lambda 0.43, 1.66, 10
  (6.8e-15 at 101); lambda-independent, consistent with the centre-cell rounding (interpretation). The record's 1e-15 is not
  demonstrated in working precision. Composition K(a,m)K(m,b)/K(a,b) <= 4.3e-14 (Delta eps at Delta ~ 600). Scalar dD/ds vs central
  differences 4.6e-9 of the largest slope (difference noise ~2e-9).
- K2: GR at GREEN_CELL, new vs base, spherical and uniform CI rows: every Cont/ and Res/ file byte-identical. ST with sphi seeded 0,
  (a) B 0, mphi 0.05 and (b) B 500/30, mphi 1e-12: `Res/res.rst` byte-identical to GR at GREEN_CELL on both rows; all physical
  property lines identical.
- K3: `test_st_spherical`, `test_st_uniform` at GREEN_CELL pass (cell/pin - 1; native in brackets): spherical M -2.5e-6 (3.0e-7),
  M_b 5.5e-5 (3.0e-7), varphi(0) 4.1e-5 (1.1e-7), areal R -5.0e-5, donutization -5.7e-5; uniform M -8.6e-6 (-2.4e-5), Omega -2.7e-5,
  J -5.7e-6, varphi(0) -4.9e-5 (-5.1e-6), donutization -9.78e-5 (3.8e-6; marginal pass at tol 1e-4). 9.0 s and 11.1 s against
  native 1.1 s and 1.2 s; peak RSS 57 MB.
- K3 export (C7, 401 spherical, solver grid): sqrt(B) sphi vs nodal 1.6e-8 (scale 1.15), enthalpy vs nodal 1.4e-8 (stop level).
- K4 spherical ST (B 500, m 0.2) at 201/401/801, differences per doubling: cell M_b 1.55e-7, 1.3e-8 (order 3.6), varphi(0) 9.37e-6,
  8.9e-7 (3.4), coordinate R 1.48e-5, 1.5e-6 km (3.3), areal R 2.88e-5, 2.9e-6 km (3.3), M 2.8e-8 then at the print resolution;
  native varphi(0) 7.92e-5, 6.16e-5 (0.4), R 1.48e-4, 9.9e-5 km (0.6), M and M_b change sign. Cell differences shrink ~10x per
  doubling, native 1.3-1.5x. The scalar converges at the metric's rate (3.4 vs 3.3-3.6): the C4 reopening condition (scalar slower)
  is not met (one ratio per quantity). Donutization does not converge in either rule (cell 5.5e-6, 8.7e-6; nodal sign change).
  Cell 5.3/8.5/13.4 s, nodal 0.35/0.6/1.15 s; peak RSS 93 MB at 801.
- C6: `test_green_rule` 25 passed (2 new: massless 2.08e-14, bar 1e-12; split 6.75e-15, bar 1e-13); 6.8 s against 6.4 s.
- K5 (`ctest --preset release -j 2`, CI panel, GREEN_NODAL, `0485733`): 75/75, 345 s (base eda7247: 75/75, 357 s). Of 161 artefact
  files 160 are byte-identical; `Res/test_neutral_dispatch/output` differs in its elapsed-time lines only. No line moved: the
  relaxed 1e-13 bar was not needed.
## Adjacent (not changed)
1. The power-law tables' Gauss points carry the rounding of the cell width 1 - (1 - s_2), their anchor does not: relative p delta,
   delta = eps/s_2 (4.6e-13 at l = 20, 401) on the centre cell; route 5 anchors at the pieces' own ends and avoids it.
2. On a GREEN_CELL sphere `D2_metric_omega(:,2:)` is never set (nodal omega route skipped, cell n_hi(3) = 0): `Cont/moment_tail.dat`
   holds uninitialised memory (differs run to run, seen in K3).
3. The relaxation floor zeroes sphi < 1e-4 for s <= 1/2 (`spin_relaxation_mod.f90:395`), outside the Green map.
## Not checked
Differential laws under ST at GREEN_CELL; ST at mphi = 0 exactly end to end; restart/regrid and MR sweeps with ST under the cell
rule; the ST export on a grid other than the solver's. Evidence: `scalar_cell_rule_evidence.tar.zst` (+ `.md5`): logs, the
disposable instruments (`k_driver.f90`, `k1_check.f90`), scratch scripts and the run outputs.
