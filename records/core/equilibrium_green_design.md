# Does GRASS exploit its Green-function representation? Order ledger and one uniform scheme

2026-11-25. Design study, no production change. Worktree `GRASS.wt/green_design`, detached at dev `37d0108`.
Brief `~/.celephais/briefs/brief_equilibrium_green_design_fable_20261125.md`. Labels: [D] derived, [M] measured,
[C] conjectured. "Model" = the disposable 1-D replica described under Falsifiers, not GRASS itself.

## Answer

No. The second order is a property of the quadrature rule, not of the formulation. GRASS sums the Green integrals
with nodal weights and gives the evaluation node wholly to the outer sum (`spin_integration_mod.f90:327-355,
368-395`). The Green kernel has a slope jump at r' = r, and a nodal rule cannot see it: the result carries the error
(Delta r^2/12) x source at that node, for every multipole and route [D, Wolfram, M to 6e-4]. This is the truncation
error of a second-order finite-difference Laplacian; in one planar dimension the two solutions are identical. Two
further limits are also rule-made: the matter source is sampled at nodes although it vanishes like depth^q at a
surface that is unaligned on rotating rays and steep in a crust (order q+1, erratic on a crust profile), and the
first four nodes use end weights in truncated sums (centre defect). The formulation admits the order of the source
reconstruction: "one reconstruction per cell, exact kernel, EOS applied to the interpolated enthalpy" gave fourth
order in the model for q = 1 to 3, aligned or cut surface, with or without a crust, with the same error (7e-5 at
33 nodes, 1.4e-5 at 49, 9e-7 at 97, 1e-9 at 513). Not determined: rotating rows and the metric-gradient terms.

## Order ledger (from code at 37d0108)

| Item | Where | Smooth data | At the surface | Belongs to |
|---|---|---|---|---|
| Radial rule of the Green integrals | effective `d01gaf` weights `spin_workspace_mod.f90:68,159`; interior weights equal DS [M]; cumulative sums `spin_integration_mod.f90:327-355` (rho, scalar, psi), `:368-395` (gama, omega), `:406-421` (Bessel) | whole interval 4; split 2, error (Delta r^2/12) S [D, M] | q+1 [D, M model] | rule |
| Centre | `lp(1)=0`, `rs(1)=rs(2)`, `out(1)=rs(1)` `:327,337-338,351-352,386-388`; end weights of nodes 1-4 inside truncated sums | value 2, coefficient 1.97 / 0.07 / 1.31 of the interior one at nodes 2-4 [M model]; slope 1 [M `centre_green.md` G1] | — | rule |
| Angular projection | Lobatto weights x P_2n `spin_workspace_mod.f90:94`; product weights for gama, psi `:112-113`; omega `:125`; LMAX 10 `tests/CI/para_panel.f90:101` | exact to the degree of the rule; sphere 41 -> 81 changes the TOV gap by 0.002 % [M `m0_fixed_point.md`] | integrand in mu has a (mu_* - mu)^q edge at fixed s: algebraic in MDIV [C]; rotating MDIV spread 0.2-4 ppm at 801 [M `mdiv_floor.md`] | rule and grid |
| Source evaluation | d_s of gama, rho, ww, sphi `spin_integration_mod.f90:67-70`, five-point fourth order, one-sided closures at two end nodes `spin_derivatives_mod.f90:45-50`; d_mu spectral `:71`; second derivatives only for the massive scalar `:80-93` | 4 | fields are C^(2+q) across the surface, a centred stencil gives q+1 there, q+2 after integration [C] | stencil and regularity |
| alpha | sphere: algebraic `rotation_solver_mod.f90:242`; rotating: psi Green route `spin_integration_mod.f90:302-313` plus axis condition `:536` | as the radial rule | as the radial rule | rule |
| First integral, EOS | algebraic enthalpy `spin_updates_mod.f90:309-315`; PCHIP in log space above the first table point, analytic tail below `eos_mod.f90:652-659`; tail Gamma <= 2 enforced `:150`, so q = 1/(Gamma-1) >= 1 | no discretisation; e(h) is C^1 at table knots, so a rule not aligned with the knots is limited to 3 [C] | e ~ depth^q, p ~ depth^(q+1) | table representation |
| Surface | matter only for s <= s_e and h > h_min, dry nodes clamped `spin_updates_mod.f90:322,341,347`; sphere: surface on the middle node; rotating: inside a cell on every ray but the equator | — | nodal rule q+1 with a coefficient that depends on the position in the cell [D, M model]; erratic on a crust profile [M model] | rule |
| Radius, pole and equator values | nine-point barycentric `interp` (`toolkit_mod.f90:20`) at s_p, s_e `spin_updates_mod.f90:44-50`; r_e algebraic `:55-61` | 9 | q+2 at the surface point [C] | regularity |
| Outer boundary | compactified to SMAX = 1 - 1e-9 `para_panel.f90:102`; integrands regular at s = 1 | no truncation; the relative error of the split term grows like 1/(1-s) in the far zone [D] | — | — |
| r_e rescaling | `rotation_solver_mod.f90:221-234` | exact | exact | — |
| Stop rule | radius only, 1e-7 `rotation_solver_mod.f90:49,78` | not a discretisation; hides the order unless run at 1e-12 | | — |
| Global diagnostics | `surface_truncated_integrals` `analysis_mod.f90:236`: degree-8 fit root, `d01gaf` to s_* | 4 | q+1 (zero end value, cubic through depth^q) [C] | rule |

## Propositions

1. [D, Wolfram, M] Split identity. Write the route as out(s_k) = B(s_k) sum_{j<k} w a phi + A(s_k) sum_{j>=k} w b phi
   with B a = A b (continuity of the kernel). Euler-Maclaurin at the split node gives
   out - exact = (DS^2/12)(B a' - A b') phi(s_k) + O(DS^4), and B a' - A b' = N (J/r)^2 with N = 4n+1 (rho, scalar),
   4n (psi), 2(2n-1) (gama), 4n-1 (omega), the Green normalisation of each route
   (`wolfram/green_kink_coefficient.wls`, all four True). In field terms: error = (Delta r^2/12) x the
   multipole-truncated source, Delta r = DS dr/ds, no derivative of the source. Model at 129 nodes: ratio of the
   native error to this formula 0.9994-1.0002 on 0.1 < s < 0.45; Wolfram sum at s = 0.3: 0.99984, 0.99996, 0.99999.
2. [D] In one planar dimension the nodal Green sum equals the three-point finite-difference solution exactly (the
   discrete Green function of the second difference is the continuous one at the nodes). GRASS's rule is the
   radial analogue: same order, same origin.
3. [D] Smooth source. If u_h = G[P f] with ONE reconstruction P f and exact kernel integrals, then u_h - u =
   G[P f - f]: the order of the reconstruction, any order. [M] cubic gives 4.00 in the model and 3.8-4.1 in GRASS
   kernels (`green_split_product.md`).
4. [D, M model] depth^q source, grid not aligned. A nodal rule has error h^(q+1) times a coefficient periodic in
   the surface position (generalised Euler-Maclaurin). Model, interior corrected by proposition 1, nodes >= 5:
   orders 2.00-2.03 (q = 1), 2.56-2.79 (1.71), 3.50 (2.5), 3.84-4.01 (3). A cubic through depth^q has the same order
   (2.72-2.97 at q = 1.71). Writing the matter source as F(s) E(H(s)), F and H smooth, E the EOS, and applying E
   to the interpolated H gives the order of the smooth reconstruction, independent of q and of the position of
   the surface in the cell: 4.00 in every model case.
5. [C] Rotating star. Radially each ray is case 4. What remains without a surface-fitted map: (i) the potentials
   are C^(2+q) along a ray, so the metric-gradient source terms and their stencils are limited to q+2 (3 for
   N1, 3.71 for MPA1, no limit below 4 for q >= 2); (ii) the angular rule integrates across the surface at fixed
   s, algebraic in MDIV. Best achievable order without the map: min(order of the reconstruction, q+2) in SDIV at
   fixed MDIV. Spectral convergence is excluded: the fields are not smooth across an interface the grid does not
   follow [D].
6. [M model] On a crust profile every scheme that samples or interpolates the matter source in s stalls: native
   6.6e-5, 2.7e-5, 2.3e-5 at 129, 257, 513 (orders 1.27, 0.25); the 2026-11-23 variant 1.0e-4, 3.4e-5, 2.2e-5.
   The GRASS record on MPA1_SR (orders 2.40 rho, 1.78 gama between 1601 and 3201, centre defect 2e-6) is not
   explained by proposition 1 alone: node 1 carries no split term. [C] it is this surface and crust term.

## Why the 2026-11-23 scheme roughened the field

Two separate defects; the model ablation separates them.

1. [D] Two interpolants for one cell. Inner panel integrals used the stencil ending at the panel's upper node,
   outer ones the stencil starting at its lower node (`green_split_product.patch:278-283`: `first = max(1,
   cell-2)` against `first = cell`; kept in stage A, `centre_green.md` "Scheme and code"). The source seen by
   evaluation node k is then P_k f, different for every k, and no single function satisfies L u_h = P f. Going from
   node k to k+1, cell k changes interpolant; the increment of u_h acquires
   B_k int a (p_fwd - p_back) = O(h |p_fwd - p_back|). For a smooth source this is O(h^5). Where the source varies
   by its own size across a stencil (crust, depth^q edge), p_fwd - p_back is O(f): the second difference of u_h is
   wrong by O(f/h) there. The native rule never has this defect: node k leaves the outer sum and enters the inner
   one with the same weight and B a = A b.
2. [D] Cubic through depth^q. A one-sided cubic extrapolated over the cut cell is exact only for integer q <= 3:
   N1 (q = 1) cured, MPA1 (1.71) and crust tables not; order q+1, the same as the nodal rule.
3. [M model] Crust profile, Hamiltonian-type residual (seven-point sixth-order Laplacian as `ope_eq_mod.f90:193`,
   L2), 513 nodes, on-node / cut surface: native 2.0e-4 / 2.5e-4; 2026-11-23 variant 3.0e-3 / 2.5e-3; the same
   variant with one centred cubic per cell 5.2e-5 / 6.2e-5; exact nodal field 1.5e-4 / 5.9e-5. From 33 to 513
   nodes the variant's residual falls at order 1.02, the native one at 1.71. Defect 1 alone produces the
   roughness (factor 40-58); defect 2 alone costs order, not smoothness.

Required property: the discrete field must be the exact Green image of one reconstructed source per ray,
u_h = G[P f], the same P for both kernels and all evaluation nodes; and P must not interpolate the EOS factor in s.

## Scheme: one reconstruction per cell, exact kernel

1. Per ray and cell, one reconstruction of each source, used for the inner kernel, the outer kernel and every
   evaluation node. Cells are the native ones; the surface s_*(mu) is an extra break on its ray.
2. Non-matter terms and the smooth matter prefactors (exponentials of the potentials, velocity factors,
   `spin_integration_mod.f90:148-203`): centred cubic through four native nodes, values and derivative stencils as
   now. The r^2 factor (`s2_geom`, `spin_workspace_mod.f90:78`) moves from the source into the kernel, which
   removes the 0/0 at the centre that the 2026-11-21 patch extrapolated.
3. Matter: every matter term is a smooth prefactor times e+p or p (e - 3p and the omega bracket are combinations).
   The enthalpy of the first integral, unclamped, is interpolated by the same cubic across the surface; s_* is its
   root; e+p and p are integrated against prefactor x kernel on panels broken at the images of the EOS knots, the
   tail panel by the analytic depth^q moments. This applies in every wet cell (no surface zone).
4. Kernel moments: per cell and multipole, the integrals of kernel x cubic cardinal, precomputed once per grid;
   scaled recurrences in r_k/r_j as now (`f2n`). Centre: the same rule; no special node.
5. Order of operations: radial cell moments per ray, then the angular projection (linear, so exact), then the
   cumulative sums. Alpha, psi, scalar and Bessel routes use the same cumulative body with their kernels.

Bodies (search: `rg -n 'surface_power_moments|fitted_panel_rule|surface_product_quadrature|surface_fitted_quadrature|
lagrange_monomials|d01gaf|radial_quad_weights|surface_truncated_integrals|gama_projection_weights' src`):

- `surface_product_quadrature` (`perturbation_grid_mod.f90:258-492`) is the body for step 3: enthalpy by PCHIP on the
  ray, knot images by `brent_core` (`:351-364`), knot panels condensed on six nodes (`crust_products :421`), tail by
  `surface_power_moments` (`tail_products :445`, `:496`). Parameterise in place: (a) the two endpoint hat
  functions summed (unit weight); (b) kinds (density response, e+p) -> (e+p, p), tail exponents q and q+1;
  (c) first cell = 1 instead of seven nodes inside the tail join (`:336-337`); (d) the first integral through the
  rotation law of `spin_updates_mod.f90:324-333` instead of `uniform_background_enthalpy` (`:243`). Callers to
  keep bitwise: `displacement_qnm_mod.f90:260`, `potential_qnm_mod.f90:691`, `stationary_f_mode_mod.f90:167,549`.
- `fitted_panel_rule` (`:184`) alone does NOT serve: without knot breaks the model error on the crust profile is
  2.1e-6 at 513 against 1.1e-9, erratic (the model crust is C^0 at its knots, GRASS tables are C^1: upper bound).
- Layering: `spin_integration_mod` cannot use `perturbation_grid_mod` (which uses `spin_updates_mod`). The shared
  bodies move to the tool layer (`toolkit_mod` / `spectral_hub_mod`) and are called from both.
- Kernel moments: nearest bodies `gama_projection_weights` (`toolkit_mod.f90`, same construction in mu) and the
  removed `compute_radial_product_weights` / `checked_product_panel` (`green_split_product.patch:306-381`), restored
  with one centred stencil per cell in place of `radial_inner_first` / `radial_outer_first`.
- Replaced: the loops of `green_rho`, `green_multipole`, `green_bessel` by one cumulative body. Deleted:
  `rad_left_rho`, `rad_right_gama`, `rad_ratio_s` (`spin_workspace_mod.f90:82-84`). To move onto the same rule:
  `virial_grv2` (`spin_integration_mod.f90:570`), `output_helper` (`:652`) and `surface_truncated_integrals`
  (`analysis_mod.f90:131,236`), whose own fit and bracket caused the stage-A stops. Callers of the split:
  `get_all_targets` from `rotation_solver_mod.f90:103,284`.

Expected order. l = 0 matter-dominated routes: 4 [M model]. Fields of a star with q >= 2: 4; 1 <= q < 2:
min(4, q+2) [C]. Angular: unchanged [C]. Cost [C, arithmetic only]: per iteration at 401 x 41 about
(200 cells + ~300 knot panels) x 4 points x 41 rays = 8e4 EOS evaluations and kernel sums against 8e3 EOS
evaluations now; estimate 3-4 times the present ~3 ms per iteration (0.51 s for 18 iterations at 3201 x 41, scaled). At equal error the model needs 65 nodes
where the native rule needs 513 (4.5e-6 against 4.9e-6, q = 1.71) and on the on-node crust profile no native grid up to 513 reaches
the 1.5e-5 that 49 nodes give.

## Falsifiers and results

Model (`build-test/green_design/green_model.f90`, bars in `PREREGISTERED.txt` written before the first run): l = 0
rho route, u = (1/r) int_0^r r'^2 S + int_r^inf r' S, production grid layout, native scheme = the `green_rho`
loop with the real `d01gaf` weights. S = F E(H), H = 1 - (r/r_*)^2. Profiles: smooth; E = H^q; crust (powers 1.71,
3, 12, 1.5 joined at H = 1e-5, 0.01, 0.013). Surface on the middle node or cut at 0.37 of a cell. Errors are
max over nodes relative to u(0); orders on 129 -> 257 -> 513. N native; NE native minus the term of proposition 1;
D the 2026-11-23 variant; C1 one centred cubic per cell with the same cut extrapolation; P2 the scheme.

| Test | Bar | Result | Verdict |
|---|---|---|---|
| T1 split identity, smooth, 129 | ratio within 5 % of 1 | 0.9994-1.0002 | pass |
| T1 NE order, smooth | >= 3.5 | 2.00 (nodes 2-4); 3.08, 3.05 from node 5 | fail |
| T2 N order, on-node | 1.8-2.2 | q = 1: 2.00, 2.00; q = 1.71: 1.77, 1.88 | q = 1.71 marginal fail |
| T2 NE order, on-node | min(4, q+1) +- 0.35 | q = 1: 2.00; q = 1.71: 2.38, 2.27 (from node 5: 2.79, 2.75) | fail at q = 1.71 |
| T3 NE order, cut | q+1 +- 0.35 | q = 1: 2.02, 2.01; q = 1.71: 2.12, 2.12 (from node 5: 2.56, 2.64) | fail at q = 1.71 |
| T2, T3 P2 order | >= 3.5 | 3.99-4.01 in all eight cases | pass |
| T3 D order, cut | >= 3.5 at q = 1; <= 3.1 at q = 1.71 | 3.67, 3.82; 2.97, 2.72 | pass (wrong variant fails as registered) |
| T4 Ham_D / Ham_N, crust, 257 and 513 | >= 10 | on-node 9.4, 14.8; cut 3.4, 9.7 | fail (one of four) |
| T4 Ham_P2 / Ham_N | <= 2 | 0.14, 0.74; 0.68, 0.23 | pass |
| F1 (after run 1) NE from node 5 | smooth >= 3.5; cut q+1 +- 0.35 | 3.05; 2.03 (q = 1), 2.64 (1.71) | smooth fail, cut pass |
| F2 (after run 1) no knot breaks / P2, crust 513 | >= 10: knot panels needed | 1900 | needed in the model |

Errors, native -> scheme, at 49 / 97 / 513 nodes: q = 1.71 cut 5.8e-4 -> 1.4e-5 / 1.5e-4 -> 8.2e-7 / 5.6e-6 -> 1.0e-9;
crust on-node 1.1e-3 -> 1.5e-5 / 1.6e-4 -> 9.0e-7 / 2.3e-5 -> 1.1e-9; crust cut 8.4e-4 -> 1.4e-5 / 2.1e-4 -> 8.3e-7 /
4.3e-6 -> 1.0e-9. The 2026-11-23 variant on the crust profile, on-node: 1.0e-3 / 1.9e-4 / 2.2e-5.

Reading of the failed bars.
- NE (the split term subtracted, no other change) is not fourth order: nodes 2-4 keep a second-order error, and
  from node 5 the order is 3.05-3.08. The identity holds; the corrected rule is not a scheme.
- T4: the wrong variant's residual is 3.4-14.8 times the native one, not >= 10 throughout. The registered margin
  was too large; the direction, the order 1.02 against 1.71 and the ablation stand.
- [M model] The Hamiltonian-type residual of the EXACT nodal field on the crust profile is 8.9e-5 at 257 and 1.5e-4
  at 513; the scheme's residual equals it to three digits, the native one is 1.35-7.3 times it. On a crust EOS this
  norm detects roughness; it cannot rank schemes that are more accurate than the native rule. Ranking needs the TOV
  gap (sphere) or a refined reference (rotating).

Wolfram: one script, 2.0 s wall against a 60 s bar, watchdog cap 2 GiB. Model: 0.25 s, 2.9 MiB peak. Logs
`build-test/green_design/run1.log` (first run), `run.log` (with F1, F2); `green_model_run1.f90` is the first-run source.

## Ranking

1. The scheme above. Only candidate that removed the split, centre and surface terms together in the model; error
   independent of the star type; best at small grids (ratio to native 40-250 at 49-97 nodes).
2. Spectral elements in s with a cut cell. Same principle with a higher degree; the scheme's degree is a
   parameter, so this is its continuation. Without a fitted map the cell holding the surface stays at q+2 [C], and
   kernel tables per ray are needed. Reopen with the surface-fitted map.
3. Richardson on the native rule. Needs an expansion in powers of h with fixed coefficients. Broken by the
   non-integer power h^(q+1), by its coefficient changing with the surface position on every rotating ray, and by
   the crust regime (native orders 1.27, 0.25 on-node; 0.89, 3.94 cut in the model). Doubles the grid, against
   the small-grid goal.
4. Split term subtracted in place (NE). One line per route, free; leaves the centre and the surface. Useful as a
   test of proposition 1 inside GRASS, not as a scheme.
5. Defect correction with the perturbation operator. Differentiates C^(2+q) fields twice across an unaligned
   surface, O(h^q) locally [D]; gives up what the Green integral provides. Not tested.

## Not determined

- Nothing here was run inside GRASS. Proposition 1 is verified on a replica of the `green_rho` loop with the real
  weights; l > 0, gama, omega and psi only symbolically.
- Rotating stars: the angular rule across the surface, the q+2 limit of the gradient terms, convergence of the
  iteration with the new map, loss of the surface root on cut rays (the stage-A failure mode).
- Whether C^1 table knots need panel breaks in GRASS (the model's knots are C^0), and the size of the order-3 term.
- High multipoles near the centre with one centred cubic per cell (the 2026-11-21 product measurements used
  directional stencils); the Bessel route.
- Cost: an arithmetic estimate, no timing.
- Attribution of the MPA1_SR 1601 -> 3201 orders (proposition 6) to the crust term.

## First step to fund

One frozen pass on the exact mapped TOV state with the scheme in a scratch copy, spherical routes only (rho
monopole, gama n = 1), using the existing instrument (`evaluate_axisymmetric_equilibrium_residual`,
`rotation_solver_mod.f90:249`; `m0_fixed_point.md` D2): MPA1_SR and a crust table (SLy_SR), 101 / 201 / 401 x 41.
Decision it changes: fund the full implementation or not. Bars to register: one-pass defect of rho, gama, alpha at
401 <= 1/100 of native and order >= 3.5 on 101 -> 201 -> 401; Hamiltonian norm <= 2 x native on the crust table; the
2026-11-23 variant (directional stencils) fails the Hamiltonian bar in the same run. No iteration, no rotating row,
no test re-pin. If it passes, the second step is one rotating crust row iterated to 1e-12 with its iteration count.
