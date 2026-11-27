# Frozen-state residual under the cell Green rule

2026-11-27, code commit `c9bcd96` on 28e40b6. Follows `cell_rule_turning_point.md` (the refusal it diagnosed).
## Change
`evaluate_axisymmetric_equilibrium_residual` (`rotation_solver_mod.f90:289`) passes `frozen_enthalpy=.true.` to
`get_all_targets`, threaded through `project_integrate` and `cell_green_targets` to `ray_first_integral`
(`cell_green_mod.f90:258`). In that mode the profile the cell rule integrates is the stored enthalpy on every node
above the floor (the independent unknown); clamped nodes take the state's own first integral,
-(gama+rho)/2 - ln(1-v^2)/2 plus the law term, anchored on the last node of the wet run from the centre, with the
law's Omega_c the ray's centre angular velocity. Cubics, roots, pieces and EOS products are unchanged. The guard is
skipped only in this mode; frozen calls do not overwrite the Green representation of the last solve. No new body,
parameter or module; no caller changes. GREEN_NODAL never reads the flag.
Why the state sets both constants: `test_m0_tangent.f90:184-185` requires R(x) bitwise independent of the global
h_center and r_ratio, and after a solve `law_omega_c` is in physical units (`rotation_solver_mod.f90:189-190`,
`spin_updates_mod.f90:341`) while the frozen `omg` is in iteration units, which with the CI A_diff = 0.5 would put
0.5 A_diff^2 (Omega r_e - Omega)^2 on the dry nodes of a uniformly rotating star.
Anchor: last wet node (dispatcher preference). The centre anchor gives the same tangent-test numbers to all printed
digits (below). Limit: a probe lifting the first clamped node above the floor moves the anchor; no caller does so.

## Measurements (scratch copy with `tests/CI/para_panel.f90` at GREEN_CELL, one thread)
- `test_m0_radial` (N1 K100, 401 x 41): 22 passed, 0 failed; 227 s, peak RSS 118 MB. Root of R_d
  2.590745629809e15, M_b maximum 2.590768011396e15 g/cm^3 (relative -8.64e-6, bar 1e-4). Kernel: 1-|overlap|
  -2.2e-16, sine 1.43e-8, sigma_min/sigma_1 1.84e-4 (bar 1e-5). R_d vs solver dM_b/dh <= 9.5e-7 (bar 1e-4);
  module vs solver M_b -9.9e-10 (bar 1e-6). GREEN_NODAL root 2.590552772704e15: cell - nodal = +7.44e-5 relative.
- Base replay (rotating N1, e_c 2.5906e15, axis 0.9, 401 x 41): with H := H_min + max(Phi,0) the frozen entry
  against the ordinary checked call, max gap / max field: rho 7.8e-17, gama 0, alpha 8.8e-17, ww 7.2e-17 (bar
  1e-13). At the converged x itself (input lag 1.7e-13): 4.2e-13, 3.4e-13, 4.4e-13, 4.2e-13.
- Fluid-only enthalpy column (same background; delta H at node 189, s = 0.47, on all 41 rays; the polar root lies
  between nodes 190 and 191): central FD of the D2 columns against the linearised cell matter integral
  (`EOS_PRODUCT_RESPONSE` weights times the cardinal of delta H, d(e+p)/dH = (e+p)/c_s^2 + (e+p), dp/dH = e+p, no
  edge term since e+p and p vanish at the root), relative max gap at fd_eps 1e-5 / 1e-6: rho 3.8e-8 / 1.8e-9, gama
  6.4e-7 / 4.5e-9, omega 3.2e-8 / 2.1e-9, psi 3.7e-8 / 2.3e-9.
- `test_m0_rotating`: 23 passed, 0 failed (275 s, 288 MB); planted refusals nan_baryon, nan_delta_j, nan_refused,
  nan_tangent pass. Rotating root at delta 1e-2: 2.584529945148e15 (GREEN_NODAL 2.584522588955e15, +2.85e-6).
- `test_m0_tangent` (MPA1, 0.8e15, axis 0.7): 18 passed, 1 failed: rotating axis-ratio tangent defect 1.66e-5
  (bar 1e-6, marginal band 1e-5; GREEN_NODAL 3.62e-7). Central-enthalpy defects 8.0e-8 / 1.07e-7; the bitwise
  parameter-independence assertions pass.

## The axis-ratio tangent failure (cause not established)
Excluded: enthalpy nodes crossing the floor (0 in the probes, 0 between x- and x+), the anchor (centre and last-wet
anchors agree), the FD step (1.72e-5, 1.66e-5, 6.2e-6 at fd_eps 1e-7, 1e-6, 1e-5). The secant of R over the
family is 2.7e-7 against the local FD 1.66e-5, and the defect grows with the family step (dp_fraction 1e-6, 1e-5,
1e-4: 6.5e-7, 1.66e-5, 1.23e-4). With the smooth N1 K100 table in the same test (e_c 2e15) the defect is 5.4e-7
and all 19 assertions pass. Reading: along the MPA1 axis-ratio family the cell-rule map or its equilibria are not
twice differentiable at the 1e-5 level, plausibly from the tabulated crust inside the cell EOS products; the
frozen representation is not implicated by these controls. At dp_fraction 1e-6 the test would pass (6.5e-7).

## Suite (CI panel, GREEN_NODAL, `c9bcd96`)
`ctest --preset release`: 75/75 passed, 120 s wall, 577 s CPU. Against the dev outputs of 96913b3 the 26 neutral
rows and 67 of 68 neutral artefact files are identical; the rest differ only in timing lines, backtrace addresses
and the EOS banner format (the base was produced with the main tree's uncommitted `eos_mod.f90` print edits).

## Adjacent (not changed) and not checked
After any frozen call `law_omega_c` stays in physical units; a GREEN_CELL `mass_radius` before the next solve
(`cell_ray_integrals`, law_scale = r_e) would add the spurious law term above for uniform rotation with A_diff > 0.
Not checked: GREEN_CELL runs of `test_static_tide*`, `test_neutral_dispatch`, `test_m0_rotating_qnm`; the frozen
continuation under differential laws (the uryu law reads global constants); the cause of the MPA1 defect.
Evidence: `neutral_cell_operator_evidence.tar.zst` (+ `.md5`): logs, the disposable instrument
(`instrument_neutral_cell.f90`, `instrument.patch`: scratch-only matter-response routine, tangent diagnostics),
the panel patch, run scripts and the row-comparison script.
