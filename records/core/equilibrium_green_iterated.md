# Cell Green rule in the iterated equilibrium solver

2026-11-25 · worktree `GRASS.wt/green_rule`, base dev `9be2546` · prototype behind `green_rule = GREEN_CELL`, nothing landed ·
brief `~/.celephais/briefs/brief_green_rule_iterated_opus_20261125.md` · [TSV](equilibrium_green_iterated.tsv)

**Label: ITERATION.** K0 passes. The sphere passes B1 (fields 19 to 42 times closer to TOV than native 1601), B3 and B4.
At axis ratio 0.60 the cold start stops on the first iterate in all six rows, so B4 fails there and B2/B3 cannot be
measured. At 0.80 the rows converge in as many iterations as native. R_e and every field pass B2. M and J fail B2, and
most of that miss is the production mass integral, not the rule (restricted check below).

## Headline errors by kind (all continuations)

ABSOLUTE: against the mapped TOV state, which reproduces the archived M and R (K0); its own field accuracy is not
recorded here. CROSS: against native at high resolution, whose error is about |1601−3201|/3
(second order). SELF: successive resolutions of one rule. Relative, MPA1_SR unless marked.

| quantity | figure | kind | section |
|---|---|---|---|
| sphere fields, rule 201 (rho) | 7.1e-8 (SLy 3.5e-8); native 1601 1.4e-6 | ABSOLUTE | B1 |
| sphere M, rule 201 | 8.7e-5, equal to the production mass integral on the exact state | ABSOLUTE | B1 |
| axis 0.80 fields, rule 201 against 801 (gama) | 1.1e-7 (SLy 9.2e-8) | SELF | C4 E2 |
| axis 0.80 fields, rule 401 against native 3201 | 3.2e-7 to 8.3e-7, native 3201's own error (before P3) | CROSS | B2 |
| axis 0.80 M / R_e / J, rule \|401−801\| | 1.6e-9 / 1.9e-9 / 5.7e-9; native \|1601−3201\| 3.5e-9 / 1.1e-6 / 2.7e-7 | SELF | C4 |
| export metric, 201 at 1601 points | 8.1e-8 (`interp` surface e 1.2e-2, Green 1.5e-7) | ABSOLUTE | C5 X1 |
| export at 0.80, 201 on the 801 nodes (gama / e) | 1.1e-7 / 1.9e-7 (`interp` e 1.1e-2) | SELF | C5 X2 |
| const_j M / R_e / J, rule \|401−801\| | 1.0e-9 / 7.5e-9 / 1.7e-7 (J at the root-tolerance floor) | SELF | C7 |
| const_j fields, rule 401 against native 3201 | 3.9e-7, native 3201's own error (about 4e-7) | CROSS | C7 |
| uryu M / R_e / J, rule \|401−801\| | 5.3e-8 / 2.3e-7 / 4.1e-7 (peak between nodes; nodal peak 1.9e-5 / 3.1e-5 / 8.2e-5) | SELF | C7b |
| uryu fields, rule 401 against native 3201 | rho 1.2e-7, gama 4.9e-7 (nodal peak 2.8e-5); native 3201's own error about 2e-7 / 8e-7 | CROSS | C7b |
| uryu fields, tight-tolerance rule 401 against production native 3201 | 1.4e-5: the production root tolerances bias every uryu row | CROSS | C7b |

## What ran (from code)

- State: `eos_file` MPA1_SR (e_c 8.6622797046284025e14 g/cm^3) and SLy_SR (1e15), with h_center = h_at_p(p_at_e(e_c))
  as in `starting_model_mod.f90:38-40`. GR, `solver_type='uniform'`, MDIV 41 Legendre (`tests/CI/para_panel.f90:36`),
  LMAX 10 (:103), s_pwr 1 (:34), SMAX 0.999999999. SDIV 101 to 3201, set at run time.
- Starts (ruling 6): the sphere starts from the mapped TOV state (`tov_map.f90` from the m0 tarball). Rotating rows
  start cold from `sphere` at the target r_ratio. At each SDIV both rules use the same start.
- Stop at 1e-12 through `shooting=SHOOT_2D, FIX2='neutral', neutral_equilibrium_tol=1e-12`. These only set
  `convergence_tol` (`rotation_solver_mod.f90:48-50`) and the message at the 2000-iteration cap (:172). `shooting` and
  `FIX2` are read nowhere else on this path; `starting_model_mod.f90:53` is not called. The arithmetic is otherwise
  unchanged and identical for both rules. The stop tests field updates as well as the radius (:131-135). Brief commit
  6df7eec has the same content as HEAD's 9454451 (empty diff).
- Rule (`spin_integration_mod.f90:605` `cell_green_targets`):
  - One cubic per cell, from the centred four-node stencil, for every source on each ray; the same cubic serves the
    inner kernel, the outer kernel and every evaluation node.
  - Kernel moments are exact per cell, one set per inner power p and outer power q: rho (2n+1, 2n), gama (2n, 2n-2),
    omega (2n+1, 2n-2), psi (2n, 2n). The cumulative prefix and suffix sums are scaled by (r_k/r_k+1)^p,q.
  - Wet cells and the centre cell use T/r^2 against r dr. Cells beyond the first outward root of the unclamped first
    integral use T against dr/r.
  - Matter enters as prefactor x (e+p) and prefactor x p. The EOS is evaluated at the cubic of the first integral, with
    panels broken at the EOS knots and the analytic tail (`eos_cell_products`).
  - Order: radial moments per ray, then the existing angular weights, then the sums.
- Non-matter source (ruling 1): T = S_metric - r^2 (A (e+p) + B p), with A and B read from `build_source_terms`. The
  centre value of T/r^2 is the limit of the same expression, T''(0)/2, taken with `deriv_s_sub` twice; this is not a
  separate centre treatment.
- Scope: scalar and Bessel routes stay nodal. Only GR with uniform rotation is accepted. Globals and the Hamiltonian
  come from the unchanged production diagnostics (`analysis_mod.f90:134-143`, `miscellaneous_mod.f90:200`,
  `constraint_mod.f90:17`).

## K0 (frozen pass, MPA1_SR 401 x 41, 1 thread)

Native defects reproduce the record to all 18 printed digits: 4.55402981985991967e-5, 1.74855501230294322e-5,
5.00445892202737590e-5. That required the archived donor's H_c, 0.28463780163929542.

With h_at_p(p_at_e(e_c)) = 0.284637801639232302 instead, the defects change in the 9th digit. Two causes were
candidates: an H_c difference and a code difference. Rerunning with the donor H_c gave the bitwise match, so the cause
is the H_c difference.

Cell rule: 4.30982e-8 / 7.02554e-8 / 4.08816e-8 (record 4.30982e-8 / 7.02554e-8 / 4.08816e-8). **Pass**, 8 digits
against the 2 required. Both regenerated TOV profiles reproduce the archived known answers:
- MPA1_SR: M 2.60336503953676246 km, R 12.0176827462764155 km.
- SLy_SR: R 11.1222196976168970 km, mass 1.41084180441249 (GRASS units).

The SLy_SR profile needs e_max 3.63e15; with 4.17e15 it misses in the 10th digit.

## B1 sphere, iterated to 1e-12 (gaps to the mapped TOV state, field-peak norm)

| EOS | rule SDIV | rho | gama | alpha | dM/M | mass-integral floor | dRe/Re | iterations |
|---|---|---|---|---|---|---|---|---|
| MPA1 | cell 101 | 5.79e-7 | 1.29e-6 | 7.38e-7 | 1.44e-3 | 1.44e-3 | 9.7e-8 | 24 |
| MPA1 | cell 201 | 7.10e-8 | 7.51e-8 | 8.05e-8 | 8.66e-5 | 8.66e-5 | 4.5e-9 | 21 |
| MPA1 | cell 401 | 2.77e-8 | 4.91e-8 | 2.55e-8 | 6.50e-6 | 6.55e-6 | -1.9e-9 | 15 |
| MPA1 | native 1601 | 1.38e-6 | 2.81e-6 | 1.68e-6 | 1.60e-6 | 7.56e-7 | -1.1e-7 | 25 |
| MPA1 | native 3201 | 2.45e-7 | 7.34e-7 | 3.12e-7 | 3.62e-7 | 2.32e-7 | -7.0e-8 | 23 |
| SLy | cell 101 | 6.37e-7 | 1.07e-6 | 7.56e-7 | 1.18e-3 | 1.18e-3 | 8.6e-8 | 23 |
| SLy | cell 201 | 3.54e-8 | 6.54e-8 | 4.14e-8 | -2.30e-5 | -2.30e-5 | 1.6e-8 | 20 |
| SLy | cell 401 | 1.26e-8 | 1.94e-8 | 1.21e-8 | 1.80e-5 | 1.80e-5 | 4.6e-10 | 15 |
| SLy | native 1601 | 9.21e-7 | 2.77e-6 | 1.12e-6 | 1.02e-6 | 5.52e-7 | -4.7e-7 | 24 |
| SLy | native 3201 | 1.62e-7 | 7.05e-7 | 2.07e-7 | 2.25e-7 | 1.49e-7 | -1.4e-7 | 22 |

The floor column is the production `mass_radius` evaluated on the exact mapped TOV state at the same grid.

**B1: fields pass** on both tables; cell 201 is 19 to 42 times closer than native 1601.

**M is limited by the production mass integral** (ruling 3): the cell rule's dM/M equals the floor to 2-3 digits on
every row, and the floor at 201 (8.7e-5, 2.3e-5) exceeds native 1601's |dM/M| (1.6e-6, 1.0e-6). The scheme's own error
in M is below what this diagnostic can resolve at 201.

## B2 rotating, axis ratio 0.80 (relative self-differences)

| EOS | global | cell \|201-401\| | native \|1601-3201\| | ratio | cell \|101-201\| | cell 401 vs native 3201 |
|---|---|---|---|---|---|---|
| MPA1 | M | 9.06e-6 | 3.5e-9 | 2600 **fail** | 3.8e-4 | 3.8e-6 |
| MPA1 | R_e | 1.75e-7 | 1.12e-6 | 0.16 pass | 2.3e-6 | 3.9e-7 |
| MPA1 | J | 1.64e-5 | 2.74e-7 | 60 **fail** | 9.8e-4 | 9.1e-6 |
| SLy | M | 1.90e-6 | 1.83e-7 | 10 **fail** | 2.4e-4 | 4.1e-6 |
| SLy | R_e | 1.21e-7 | 1.09e-6 | 0.11 pass | 1.4e-6 | 3.6e-7 |
| SLy | J | 3.480e-7 | 3.466e-7 | 1.004 **marginal fail** | 6.4e-4 | 8.4e-6 |

Field self-differences (report-only, at common nodes) are 3 to 18 times smaller than native's:

| EOS | cell 201-401: rho / gama / alpha / omega | native 1601-3201: rho / gama / alpha / omega |
|---|---|---|
| MPA1 | 1.8e-7 / 2.0e-7 / 1.9e-7 / 8.4e-7 | 1.2e-6 / 2.4e-6 / 1.2e-6 / 2.8e-6 |
| SLy | 9.9e-8 / 1.4e-7 / 1.1e-7 / 4.6e-7 | 1.1e-6 / 2.4e-6 / 1.1e-6 / 2.6e-6 |

Field orders from 101-201-401: 3.9 / 3.8 / 3.9 / 3.8 for MPA1 and 3.6 / 3.7 / 3.7 / 3.5 for SLy. Cell 401 against
native 3201 differs by 3.2e-7 to 8.3e-7, which is native 3201's own second-order error d(1601,3201)/3. **Trusted rotating
field reference: cell 401.** No reference is trusted for M or J below the mass-integral floor.

**Restricted check** (pre-registered conditional): production `mass_radius` run on the cell-rule 401 fields restricted
to the 201 nodes.

| EOS | dM/M diagnostic only (fixed fields) | share of the 201-401 M miss | dJ/J diagnostic only | share of the J miss |
|---|---|---|---|---|
| MPA1 | 8.86e-6 | 98 % | 1.52e-5 | 93 % |
| SLy | -2.02e-6 | 106 % | -2.9e-7 | of opposite sign |

The field part of J is 1.2e-6 (MPA1) and 6.4e-7 (SLy). Both are still above native's 1601-3201 J differences
(2.7e-7, 3.5e-7); native's M and J self-differences are 3 to 350 times smaller than its own field self-differences.

**Failing region: the production surface-truncated mass integral** (`analysis_mod.f90:236`), not a Green-rule region.
The rule's own field self-difference maxima sit at node 2 (centre cell) for rho, alpha and omega, and 7 cells inside
the polar surface for gama (i 75, j 41 at 201). Which of these drives the residual J part is not determined.

## B3 Hamiltonian norm (production diagnostic), cell / native at the same SDIV

- Sphere: MPA1 0.55 / 0.31 / 0.31 and SLy 0.44 / 0.27 / 0.28 at 101 / 201 / 401. The cell norm equals the exact TOV
  state's norm to 3 digits (2.59e-4 against 2.59e-4 at MPA1 201).
- Rotating 0.80: MPA1 0.25 / 0.44 / 0.91 (**marginal pass** at 401) and SLy 0.17 / 0.34 / 0.86. Cell 201 and 401
  plateau at the native 3201 norm (4.7e-4 MPA1, 1.7e-4 SLy).
- **B3 passes on every measured row**; the 0.60 rows have no cell solution.

## B4 iterations to 1e-12 (cell / native, same SDIV 101 / 201 / 401)

| Rows | Cell | Native |
|---|---|---|
| Sphere MPA1 | 24 / 21 / 15 | 32 / 30 / 28 |
| Sphere SLy | 23 / 20 / 15 | 31 / 29 / 28 |
| 0.80 MPA1 | 48 / 49 / 48 | 48 / 47 / 49 (1601, 3201: 48, 48) |
| 0.80 SLy | 46 / 46 / 46 | 45 / 46 / 46 |

All within 1.5x.

**0.60: 6 of 6 cell rows stop on call 1** (the first iterate), both tables, all three grids, at the equatorial ray,
cell 1. The cold iterate's unclamped first integral rises from the centre to node 2: MPA1 0.270618 to 0.270667 at 101,
SLy 0.230888 to 0.230902. The rule refuses a wet cell whose enthalpy does not decrease (ruling 2; no splitting
implemented). The iterate is identical in both solvers, because the first integral is formed before any Green integral.
Native passes through it and converges in 67 to 72 iterations. Zero completed iterations, so there is no residual
history. No sphere row and none of the 6 cell rows at 0.80 hit the refusal.

## B5 nothing else moves

- Native selector: `test_gr_uniform` `Cont/properties.dat` is byte-identical to the base build of 9be2546.
- `test_displacement_qnm`, `test_potential_qnm` (IL) and `test_qnm_surface_moments` (direct test of the moved body):
  every printed non-timing line is identical to base (104, 62 and 105 lines). All four tests pass.
- The native frozen pass reproduces 18 digits (K0). **Pass.**

## Report-only

- Wall per iteration, 1 thread, machine shared with two other lanes:
  - Cell rule: 83 / 85 / 89 ms at 101 / 201 / 401 on the sphere, and the same at 0.80.
  - Native: 0.35 / 0.66 / 1.24 ms. That is 230x / 130x / 70x, against the design estimate of 3 to 4x.
  - The cost is flat in SDIV. [C] It is the knot panels per ray (the SR tables have about 5900 rows, all crossed on
    every ray); not profiled.
  - Cost at equal accuracy: on the sphere cell 101 beats native 1601 in every field, at 2.0 s against 0.13 s. At 0.80
    cell 101 trails native 1601 by 1-4x and cell 201 leads it, at 4.2 s against 0.23 s.
- Sphere orders to TOV, cell 101 to 201: 3.0 / 4.1 / 3.2 (MPA1) and 4.2 / 4.0 / 4.2 (SLy). From 201 to 401 the gaps
  reach the mapped-TOV floor; the maxima sit at node 2, s = 0.0025.
- Source check (ruling 1, sphere, off node 1, general against closed forms), relative:
  - rho at most 3.3e-15. Gama 2.0e-12 to 5.0e-12, which misses the 1e-12 bar but stays under 1e-8. The miss sits at
    interior wet nodes (node 4 to 68), where the subtracted matter part is 3.7e3 (MPA1) to 7.5e3 (SLy) times max |T|.
  - Centre values against the old analytic forms: 2.1e-4 at 101 down to 2.4e-8 at 401. This moves the frozen defects
    by less than 1e-6 of themselves.
- Other 0.80 globals, cell |201-401| against native |1601-3201|: M_b 1.0e-5 / 1.7e-7, T/W 4.6e-6 / 1.7e-7, Omega
  6.6e-7 / 9.0e-7, GH M2 5.5e-5 / 3.6e-6. GH extraction returns status 2 at SDIV 101 for both rules.
- Peak RSS: 117 MiB for solves, 0.57 GiB for builds and tests. Swap unchanged.

## Functions (reuse search, nearest bodies)

Search used:
`rg -n 'surface_power_moments|fitted_panel_rule|surface_product_quadrature|lagrange_monomials|d01gaf|gama_projection_weights|green_rho|green_multipole|gauss_legendre' src`
and `rg -i 'subroutine \w*green\w*' src`. The only other Green bodies are bh_toroid's pointwise kernels.

- **Moved to `toolkit_mod`** and called from both sides:
  - `lagrange_monomials` (was `perturbation_grid_mod.f90:225`) and `surface_power_moments` (:496, still re-exported).
  - `prepare_eos_product_rule` (setup of base :294-310) and `eos_cell_products` (cell body and contained procedures of
    base :340-491). They take the kind pair (response, number or pressure) and the enthalpy model as procedure arguments.
  - `surface_product_quadrature` calls them; its callers are identical in every printed digit.
- **Parameterised in place:** `gauss_legendre_refined` / `gauss_legendre_rule` (`spectral_hub_mod.f90:61-103`); the
  default arithmetic is unchanged.
- **New in `spin_integration_mod`:**
  - `prepare_cell_rule` and `cell_kernel_moments` (:446-560), adapted from the patch's
    `compute_radial_product_weights` / `checked_product_panel`. The nearest body is `gama_projection_weights`
    (`toolkit_mod.f90:296`); it has no r dr/ds measure, no s→1 endpoint split and no per-cell power scaling.
  - `cell_route_powers` and `cell_green_column` (:564-598), generalising the patch's `green_product`. Nearest are the
    native `green_rho` / `green_multipole` loops, kept behind the selector.
  - `cell_green_targets`, `cell_angular_weight` and `cell_sources` (:605-855).
  - `check_cell_sources` (:860), an assertion helper only.
  - Selector `green_rule` in `tests/CI/para_panel.f90:29-30`.
- **Deleted: none.** The native loops are needed for B5; the patch's copies were not reintroduced.

## Not checked

- The 0.60 members under the cell rule; a warm start or splitting at the cubic's extremum is the untested way through.
- Rotating MDIV dependence. `virial_grv2`, `output_helper` and `surface_truncated_integrals` stay nodal.
- Scalar-tensor rows. Where the per-iteration cost goes.

Rebuild: extract the evidence tarball below and run `with-lock.sh build_work.sh`, then `tov.sh build`,
`tov.sh run EOS e_c 3.63e15`, `run_rows.sh TAG EOS RULE SDIV START RATIO` and `make_tsv.sh` from its root.
Evidence: `equilibrium_green_iterated_evidence.tar.zst` (harness, scripts, run and test logs, md5 in its manifest).

## Continuation 2 (2026-11-25): cost at matched accuracy, any cell cubic, mass and J on the rule

Commits f53e549 (any cubic), cdcab3f (cost), and this one (mass and J). Matched-accuracy table:

- Each entry is the smallest native SDIV that reaches the rule's error at that grid, with the native/rule wall ratio in
  parentheses. Ratios above 1 mean the rule is cheaper. Native SDIV is interpolated log-log on 101/201/401/1601/3201.
- **n/r**: native 3201 does not reach the rule's error; the ratio then uses the 3201 wall, so it is a lower bound.
- Wall: whole solve, median of 3, one job on a shared machine. Rotating rows include the cold sphere guess, which both
  rules pay (about 0.13 s). Sphere rows start from the TOV map. Native 3201 walls are 0.27 / 0.63 / 0.82 s (sphere /
  0.80 / 0.60, MPA1_SR), with 23 / 48 / 68 iterations.
- Error references: sphere against TOV; rotating against the knot-exact rule at 801.
- Fields are the largest of rho, gama, alpha and omega; each field separately is in the TSV.

| EOS shape SDIV | rule wall s / iterations, after (before) | fields, before | fields, after | R_e | M | J |
|---|---|---|---|---|---|---|
| MPA1 sphere 101 | 0.069 / 24 (2.09) | 2389 (0.10) | 2389 (2.8) | 1831 (2.1) | 2537 (3.0) | – |
| MPA1 sphere 201 | 0.119 / 21 (1.88) | n/r (0.15) | n/r (2.2) | n/r (2.2) | n/r (2.2) | – |
| MPA1 sphere 401 | 0.173 / 15 (1.40) | n/r (0.19) | n/r (1.5) | n/r (1.5) | n/r (1.5) | – |
| MPA1 0.80 101 | 0.287 / 49 (4.31) | 863 (0.07) | 863 (0.98) | 1223 (1.2) | 408 (0.70) | 286 (0.64) |
| MPA1 0.80 201 | 0.416 / 49 (4.56) | 3103 (0.14) | 3103 (1.5) | n/r (1.5) | 945 (0.71) | 833 (0.67) |
| MPA1 0.80 401 | 0.667 / 48 (4.75) | n/r* (0.14) | n/r* (0.95) | n/r (0.95) | n/r (0.95) | 1717 (0.59) |
| MPA1 0.60 101 | 0.329 / 68 (6.15) | 1217 (0.07) | 1217 (1.2) | 789 (0.98) | 245 (0.58) | 148 (0.52) |
| MPA1 0.60 201 | 0.504 / 68 (6.28) | n/r* (0.13) | n/r* (1.6) | n/r* (1.6) | 2084 (1.2) | 2475 (1.3) |
| MPA1 0.60 401 | 0.849 / 68 (6.60) | n/r* (0.12) | n/r* (0.97) | n/r* (0.97) | 3157 (0.96) | n/r (0.97) |
| SLy sphere 101 | 0.069 / 23 (1.94) | 2592 (0.11) | 2592 (3.0) | n/r (3.8) | 1724 (2.0) | – |
| SLy sphere 201 | 0.117 / 20 (1.72) | n/r (0.15) | n/r (2.2) | n/r (2.2) | n/r (2.2) | – |
| SLy sphere 401 | 0.176 / 15 (1.36) | n/r (0.19) | n/r (1.5) | n/r (1.5) | n/r (1.5) | – |
| SLy 0.80 101 | 0.277 / 46 (4.05) | 1251 (0.08) | 1251 (1.2) | 1518 (1.3) | 423 (0.73) | 416 (0.73) |
| SLy 0.80 201 | 0.403 / 46 (4.17) | n/r (0.15) | n/r (1.5) | n/r (1.5) | 1885 (1.0) | 1160 (0.80) |
| SLy 0.80 401 | 0.643 / 46 (4.40) | n/r* (0.14) | n/r* (0.96) | n/r* (0.96) | n/r (0.96) | 2552 (0.81) |
| SLy 0.60 101 | 0.337 / 69 (5.99) | 1576 (0.08) | 1576 (1.4) | 930 (1.1) | 262 (0.60) | 299 (0.62) |
| SLy 0.60 201 | 0.504 / 69 (6.19) | n/r* (0.14) | n/r* (1.7) | n/r (1.7) | n/r (1.7) | n/r (1.7) |
| SLy 0.60 401 | 0.896 / 72 (6.84) | n/r* (0.13) | n/r* (0.97) | n/r* (0.97) | n/r (0.97) | n/r (0.97) |

`*`: the rule's error is below the gap between the 801 reference and native Richardson (3.8e-8 to 2.7e-7 in the
fields, 3e-9 to 1.2e-7 in R_e). Native cannot confirm those errors; the rule's own 201→401→801 convergence supports
them. M and J use the rule's 801 with its own mass integral as reference, which has no independent check.

**Reading.**
- Fields and R_e: after the restructure the rule costs less wall than the native solve of equal accuracy on every row
  except 0.80/0.60 at 401. There the rule is 3% to 5% dearer than native 3201, which is still 10 to 40 times less
  accurate.
- Before the restructure, native was 5 to 15 times cheaper on every row.
- M and J at 0.80, and at 0.60 101: native reaches the rule's error at SDIV 150 to 2550 and is cheaper (0.52 to 0.81).

### Q1 cost per iteration: IMPLEMENTATION

Profile per iteration (temporary timers, reverted; MPA1_SR, 1 thread):

| row | before total / EOS cell products | after total | after split |
|---|---|---|---|
| sphere 401 | 92.8 / 87.9 ms | 10.1 ms | EOS about 7.0, nodes 2.7, rest 0.4 |
| sphere 101 | 86.2 / 84.8 ms | 2.7 ms | |
| 0.80 401 | 95.5 / 88.2 ms | 11.5 ms | |

- Native per iteration is 0.35 ms at 101 and 1.24 ms at 401.
- Operation count per iteration at 401, before:
  - 41 rays × 4201 crossed knots = 172,241 Brent knot solves, with 1.0e6 crossing evaluations.
  - 4 EOS evaluations per knot panel: 7.2e5 EOS evaluations.
  - 7.2e5 points condensed at 36 mult-adds each.
  - None of this depends on SDIV.
- After:
  - 41 tail-join crossings.
  - 4.9e4 EOS evaluations: 6 Gauss points per wet cell part and ray.
  - Identity condensation, because each part is one panel of the condensation nodes' own Gauss rule.
- Restructure (R1, R2, R3 and R5 as ruled):
  - R1: panels break only at levels where the interpolant is not C¹ (the tail join and phase-transition rows).
  - R2: grid-only node tables.
  - R3: projected non-matter in the cells whose form is the same on every ray.
  - R5: rule cached per table.
- The 70 to 230 times came from panelling every table knot on every ray, so the label is **IMPLEMENTATION**.
  - Floor: 6 EOS evaluations per wet cell per ray against 1 per node natively (8200 at 401). Measured: 8 times native
    per iteration.
  - Rule 101 against native 1601 on the sphere: 0.069 s / 24 iterations against 0.13 s / 25 iterations.
- R1 decision run, every rule row at 101/201/401 on both tables and all three shapes:
  - Field, R_e and Hamiltonian errors move by at most 1.3e-4 of themselves (ratio 0.9999 to 1.0000 against 1.5).
  - Fields move by at most 2.6e-11 relative, largest at 101.
- Tables between the tail join and e_c: no phase-transition rows by the loader's criterion. The largest third
  difference of ln e against ln H is 21 times (MPA1_SR) and 24 times (SLy_SR) the median, at the first table rows; no
  row exceeds 100 times. No non-smooth knot was found.

### Q2 any cell cubic

Monotone enthalpy is a requirement of the crossing search only, not of the rule. Treatment:
- Each wet-capable cell is split at the sign changes of the cubic's derivative (stable quadratic roots; a double root
  is not a split).
- Each monotone piece holds at most one root and crosses each break level once.
- A rising piece is reflected (x → a+b−x) and goes through the same shared body.
- The tail weight is measured from the piece's own root. Otherwise it uses the nearest root in the direction of
  decreasing enthalpy; inward of the first run that is the mirror of the first root through the centre.
- Every h > 0 part of cells 1..L counts; cells beyond L are dry and use the bounded form.

Checks:
- Monotone cells give one piece with the 0d3f846 calls. Sphere 401 on both tables and SLy_SR 0.80 401 are bitwise;
  MPA1_SR 0.80 401 differs by 8e-14 because cells split in some iterate.
- Order: turning points are smooth interior points. Boundedness: the tail quotient is the mean of h′ over the piece.
- **Axis 0.60, cold: 6 of 6 rows converge**, in 68/68/68 (MPA1_SR) and 69/69/72 (SLy_SR) iterations against native
  68/68/67 and 72/69/69. B4 passes.

### Step 3 mass and J on the rule, B1–B5 after all steps

- `mass_radius` matter columns 1–5 run under the selector through `cell_ray_integrals`, with the third EOS kind
  (rest-mass density, tail exponent q+1).
- **B1-M passes.** Cell 201 dM/M is 7.8e-8 (MPA1_SR) and 4.8e-8 (SLy_SR), against native 1601 at 1.6e-6 and 1.0e-6. The
  rule's mass integral on the exact TOV state is 1.2e-7 and 4.9e-8 at 201.
- B2 at 0.60 passes on every global: cell |201−401| / native |1601−3201| is 0.16 / 0.02 (M), 0.08 / 0.04 (R_e) and
  0.14 / 0.009 (J).
- B2 at 0.80:
  - R_e passes (0.16, 0.11).
  - M passes on SLy_SR (0.77) and fails on MPA1_SR (66). Native's M self-difference there, 3.5e-9, is 300 times below
    its own field self-difference.
  - J fails (4.9, 2.3).
  - [C] At 0.80 the polar surface s_p = 0.444 is off-node, while at 0.60 (0.375) it sits on a node of 201/401/801. The
    nodal 9-point pole interpolation in the radius equation (`spin_updates_mod.f90:44-46`) may be what limits 0.80. Not
    tested; the cheapest test is a pole on a node, or the pole value taken from the cell cubic.
- B3 passes on every row. Marginal: 0.91 (MPA1_SR 0.80 401), 0.96 and 0.996 (MPA1_SR 0.60 201/401), 0.94 and 0.993
  (SLy_SR 0.60). At 0.60 both rules plateau at 9.7e-3 (MPA1_SR) and 4.5e-3 (SLy_SR).
- B5: on the final tree the four tests give byte-identical properties and identical printed non-timing lines.

**Functions.**
- New: `cubic_turning_points` (no existing quadratic-root helper; the reuse search found only Brent).
- `ray_matter_pieces` and `ray_first_integral` are moved out of `cell_green_targets` and shared with the new
  `cell_ray_integrals`. Its nearest existing body is `surface_truncated_integrals` (`analysis_mod.f90:236`), which
  cannot serve: it integrates a nodal fit, and the rule needs the EOS at the interpolated enthalpy.
- Extended in place: `prepare_eos_product_rule` (break levels, Gauss order, rest-mass join) and `eos_cell_products`
  (break levels, identity condensation, kind count, rest-mass tail). The QNM callers keep every knot and 4 points.
- Nothing deleted.

**Not checked:** the 0.80 pole hypothesis; EOS evaluation with a search hint; MDIV dependence; scalar-tensor.
Evidence: `equilibrium_green_iterated_c2_evidence.tar.zst` (harness, timing/error/matched tables, profiles, test logs; md5 in MANIFEST2.md5).

## Continuation 3 (2026-11-25): cause of the axis-0.80 M and J self-convergence miss

**Result.** The cause is candidate (a), the polar surface lying between nodes: with the pole on a node, the same star
passes B2 on both tables. But the funded treatment (2), polar values from the cell cubic, makes 0.80 worse. So none of
the four pre-registered labels fits. Closest: POLE as the cause, with the cure not found. The code for (2) was removed;
its patch is in the evidence. The matched-accuracy M and J cells for 0.80 are unchanged.

Candidates, each with its test:
- (a) polar values interpolated from nodes: (2), plus the pole-on-node control (3).
- (b) the mass integral's per-ray roots and tail weights: the ray split (1).
- (c) the r_ratio constraint at a nodal value: the same test as (a), because s_p is fixed and only its interpolated
  values enter.
- (d) anything else that (1) shows.

**(1) Split of rule 201 against 401, relative.** ΔM/M = Δ(ray integral) + 3 ΔR_e/R_e, and ΔJ/J = Δ(ray integral) +
4 ΔR_e/R_e; the sums match the B2 numbers to 3 digits.

| EOS | M: ray integral | M: 3 ΔR_e/R_e | J: ray integral | J: 4 ΔR_e/R_e |
|---|---|---|---|---|
| MPA1_SR | −2.9e-7 | +5.3e-7 | +6.4e-7 | +7.0e-7 |
| SLy_SR | −2.2e-7 | +3.6e-7 | +3.1e-7 | +4.9e-7 |

- M's ray part: bulk cells −3.9e-7 and −3.7e-7, surface cells +0.9e-7 and +1.4e-7, centre 1e-12, on the middle and
  polar ray thirds.
- J's ray part: surface cells +4.0e-7 and +4.2e-7, on the equatorial and middle thirds.
- No single ray carries more than 2e-8 (M) or 5e-8 (J), so (1) finds no localised ray or cell, and the R_e term is as
  large as the ray terms. That (b) and (d) are not independent causes rests on control (3); the split was not repeated
  at the node ratio.

**(3) Control, pole on a node:** r_ratio = 89/111, so s_p = 0.445 sits on a node of 201, 401 and 801. Current code,
rule |201−401| against native |1601−3201|:

| EOS | M | R_e | J |
|---|---|---|---|
| MPA1_SR | 2.0e-8 vs 2.3e-8 (0.86) | 2.7e-8 vs 7.7e-7 (0.04) | 7.7e-8 vs 7.1e-7 (0.11) |
| SLy_SR | 2.0e-8 vs 1.2e-7 (0.17) | 2.4e-8 vs 8.8e-7 (0.03) | 6.9e-8 vs 8.1e-7 (0.08) |

B2 passes. The rule's self-differences are 6 to 17 times below those at 0.80 (M 2.3e-7 / 1.4e-7, R_e 1.8e-7 / 1.2e-7,
J 1.3e-6 / 7.9e-7).

**(2) Polar values from the cell cubic** (so the cubic root of the polar first integral is s_p; replaces the 9-point
`interp` at `spin_updates_mod.f90:44-46` under the selector only):
- 0.80 is worse, M 4.9e-7 / 3.8e-7, R_e 3.6e-7 / 3.2e-7, J 2.9e-6 / 2.3e-6, about 2 times the current values.
- The 801 reference moves by 1.4e-8 / 1e-8 / 8.6e-8 (M / R_e / J).
- Controls behave as expected. At the node ratio the results are identical to 3 digits. At axis 0.60, 201 and 401
  move by 1e-12 or less (pole on a node); 101 moves by 5e-6 to 2e-5 (there s_p = 0.375 is off-node).

[C] Mechanism: the metric is C^(2+q) at the polar surface, so any nodal polynomial interpolant there (9-point or cell
cubic) has an O(h^(q+2)) error with a constant that depends on where s_p sits in its cell. That error sets r_e through
the radius equation (`spin_updates_mod.f90:55-61`) and enters M ∝ r_e³ and J ∝ r_e⁴. Native's bar is unusually small
here: its M self-difference at MPA1_SR 0.80 is 300 times below its own field self-difference.

Next step, not run: take the polar values from the rule's own Green integrals evaluated at r_p, using exact kernel
moments with a partial cell. That involves no interpolation. It would replace the three pole `interp` calls in
`update_equatorial_radius` (caller `rotation_solver_mod.f90:86`) for every axis ratio.
Evidence: `equilibrium_green_iterated_c3_evidence.tar.zst` (split tool, row scripts, logs, refuted patch).

## Continuation 4 (2026-11-25): the Green representation at any point; the polar surface from it

**Result: CAPABILITY-HOLDS; POLE-CURED with the pre-registered P3 form (P1 refuted).** Commits f0e5611 (move),
a78da35 (evaluator), f92d996 (centre, node and basis fixes), d4775e9 + b89554b (pole), 2716be9 (readme).
- The rule's representation is evaluated at any (s, mu). At the nodes it returns the solved fields to ≤ 1.05e-12 and the
  targets' D_n to 2.4e-16 (bars 1e-11, 1e-13). Off the nodes on the sphere its fields carry the nodal solution's own
  TOV error and nothing more; nodal `interp` adds error at the surface and outside, and its d/ds is worse by up to
  1000× (rho at the surface; 1–40× for gama).
- Axis 0.80, rule |201−401|, M / R_e / J: MPA1_SR 2.3e-8 / 2.9e-8 / 9.4e-8, SLy_SR 2.2e-8 / 2.5e-8 / 7.7e-8. Before:
  2.3e-7 / 1.8e-7 / 1.3e-6 and 1.4e-7 / 1.2e-7 / 7.9e-7. That is within 1.2× of the pole-on-node control. B2 against
  native |1601−3201| now passes on both tables, except MPA1_SR M (2.3e-8 against native's 3.5e-9, the unusually
  small native bar of Continuation 3; the on-node control is 2.0e-8 against 2.3e-8 there).

**Code and use-graph (no cycles).** `cell_green_mod` (bodies and tables moved verbatim from spin_integration_mod) ←
spin_integration_mod, analysis_mod, green_evaluation_mod. `green_evaluation_mod` uses cell_green_mod, spin_workspace_mod
(`reconstruction_basis_at` only), toolkit_mod and para_mod. It is called by spin_integration_mod (save),
rotation_solver_mod (reset) and spin_updates_mod (pole). exporter_mod, perturbation and qnm can call it, since it uses
none of them.
- Interface: `green_evaluate(s(:), mu(:), fields(:,4), status, d_ds)` returns rho, gama, alpha and omega as
  rotation_solver returns them, plus their s-derivatives. Points with equal consecutive s share the radial modes.
  `green_radial_modes(s, modes, slopes)` gives D_n and dD_n/ds; matter and angular outputs will be additions.
- Evaluated quantity on cell c: D = (r_c/r)^p P_c + I_part + (r/r_c+1)^q Q_c+1 + O_part. The parts use the same kernel
  moment body (`cell_kernel_moments`, now taking a sub-interval) and the same matter body (`ray_interval_pieces`,
  `matter_piece_moments`) as the targets, with the reference radius r(s). On a node this is exactly P + Q. From
  s_a > 0 the pieces also double in s, because (r(s_a)/r)^q falls on a scale of s_a/q in the centre cell. Without that
  split, a point at s = 1.2e-4 failed the 128-point tolerance.
- State: saved by move at every `cell_green_targets` (no copy); grid-checked; reset per solve under the selector.

**Pole (E3).** P1 replaced the three polar `interp` calls with the previous iteration's representation value. It
diverged at axis 0.60 for MPA1_SR at every SDIV, and on the SLy_SR sphere at 201 (dif 3.9e-9 at iteration 100, then
a mode growing by 1.07, then 1.55, per 50 iterations). Elsewhere it needed up to 1.49× native's iterations (MPA1_SR
89/111: 70 against 47). So by pre-registration all rows went to P3.
- P3 pole = interp(F)(s_p) + [T(s_p) − interp(T)(s_p)], with F the relaxed fields and T the previous targets' Green
  values on the axis.
- [C] Why P1 fails: it feeds the radius equation an un-relaxed target, while every other input is a relaxed iterate.
  The evidence is that P1 changes the iteration count even with the pole on a node (89/111: 70 against 47), where the
  interpolation defect is zero.
- Iterations under P3 equal the uncorrected rule's on the four rows compared (MPA1 0.80 201: 48, SLy 0.80 401: 45,
  MPA1 0.60 401: 76, sphere 401: 15); the largest ratio to native (Continuation 2 counts) is 0.60, 77 against 67.
- Where nodal interpolation remains, and why:
  - The first radius update of each solve. No representation exists before the first targets.
  - The relaxation increment F − T at s_p. Using T alone (P1) diverged.
  - At convergence F − T is the stop tolerance. The last pole values used differ from the final representation by
    ≤ 9.3e-13 (gama, rho) and 3.3e-13 (r_e) on four 401 rows.

| EOS ratio | rule \|201−401\| M / R_e / J | \|401−801\| | native \|1601−3201\| | before \|201−401\| |
|---|---|---|---|---|
| MPA1 0.80 | 2.3e-8 / 2.9e-8 / 9.4e-8 | 1.6e-9 / 1.9e-9 / 5.7e-9 | 3.5e-9 / 1.1e-6 / 2.7e-7 | 2.3e-7 / 1.8e-7 / 1.3e-6 |
| SLy 0.80 | 2.2e-8 / 2.5e-8 / 7.7e-8 | 1.6e-9 / 1.6e-9 / 5.4e-9 | 1.8e-7 / 1.1e-6 / 3.5e-7 | 1.4e-7 / 1.2e-7 / 7.9e-7 |
| MPA1 0.60, 89/111 | unchanged (s_p on a node: correction at rounding, fields 4e-14) | | | |

The 801 rule moved from the uncorrected 401 by 3.8e-8 / 2.7e-8 / 2.2e-7 (MPA1 0.80). With P3, the off-node 401 is
within 1.7e-9 of 801 in M.

**E1 (sphere against TOV, equator; cell midpoints and 0.3 / 0.7 of a cell either side of the surface).** rho, over the
class maximum of TOV, as green value / green d/ds against interp value / interp_dual d/ds:

| row | interior | surface | exterior |
|---|---|---|---|
| MPA1 401 | 2.8e-8 / 2.3e-8 vs 2.8e-8 / 1.8e-6 | 3.1e-8 / 3.1e-8 vs 7.4e-8 / 2.9e-5 | 3.1e-8 / 3.2e-8 vs 1.5e-7 / 5.1e-6 |
| SLy 401 | 1.3e-8 / 1.4e-8 vs 1.3e-8 / 1.5e-6 | 1.5e-8 / 1.6e-8 vs 6.6e-8 / 2.4e-5 | 1.5e-8 / 1.6e-8 vs 1.0e-7 / 3.9e-6 |
| MPA1 101 | 5.8e-7 / 3.5e-6 vs 8.7e-7 / 5.3e-5 | 1.0e-6 / 5.0e-6 vs 1.1e-5 / 9.4e-4 | 1.0e-6 / 1.3e-6 vs 2.6e-6 / 1.5e-4 |

The green value equals the nodal TOV gap (MPA1 401 rho 2.77e-8, TOV_GAP 2.77e-8). gama behaves the same way; all rows
are in the TSV.

**E2 (201 evaluated at the 401 nodes, against the 401 solution; shared nodes / 401-only nodes).** Green is the same on
and off the nodes: MPA1 0.80 rho 1.7e-8 / 1.6e-8 and omega 7.1e-8 / 7.1e-8. interp is 1.7e-8 / 1.0e-6 and
7.1e-8 / 8.9e-6. The sphere and SLy rows look the same. At 0.80 this is read against the 201 rule's own field error to
801: 9.7e-7 before the pole correction, 1.1e-7 (MPA1 gama) and 9.2e-8 (SLy gama) with it.

**E4 (wrong variant, P and Q only, separate binary):** field gap 1.8–2.0e-2 on and off the nodes; fails as intended.

**Matter at a point (report-only).** The evaluated first integral, and the EOS at it, is a consistent evaluation. It
is not the matter the rule integrated, which is the EOS at each cell's cubic of the nodal first integral.
- At the nodes they differ by ≤ 1.7e-13 in h and ≤ 2.7e-12 in (e+p)/max.
- At the cell midpoints of the fluid run: sphere MPA1 401 h 8.3e-8 and (e+p) 9.6e-7; 0.80 MPA1 401 h 1.0e-7 and
  (e+p) 1.1e-6; 101 up to 3.0e-6 and 4.4e-5.

**Exponential and cost.**
- The evaluator uses intrinsic `exp`. pade_exp/exp − 1 at the nodes is ≤ 6.2e-14 (gama/2) and ≤ 6.7e-13 (−rho), the
  level of the E0 field gaps.
- E5 (1 thread, report-only): 42–61 µs per distinct s; 1000 × 1000 structured 0.36–0.40 s; 1e4 unstructured 0.51–0.58 s.
- Rule wall per iteration over 0300eee: +6.0 % (SLy 0.80 401) and +5.4 % (MPA1 sphere 401), median of 3 interleaved.
  +4.5–4.9 % is the move and the state save; the rest is the pole.
- Native is bitwise (K0, MPA1 0.80 401). The B5 four tests are identical to base apart from a timing line.

**Functions added.** Search: `rg -n 'interp_dual|subroutine interp|reconstruct|recon_.*basis|legendre|plgndr' src` and
the Continuation 1 search.
- New: `green_evaluate`, `green_radial_modes`, `green_state_save/reset/ready`. Nearest bodies: `interp` / `interp_dual`
  (nodal interpolation, which this replaces at the pole) and `reconstruct` / `update_alpha_potential` (node sums only).
- New: `reconstruction_basis_at`, the basis expressions of `allocate_workspace` moved into a point function and called
  per node; native stays bitwise.
- Split in place: `ray_matter_pieces` into `ray_root_pass` and `ray_interval_pieces`.
- Moved out of `cell_green_targets`: `add_matter_products` became `matter_piece_moments`.
- Extended: `cell_kernel_moments` (sub-interval) and `cell_green_column` (P and Q out).

**Not checked.** Matter, velocity and angular-derivative outputs (specified only). The exporter caller. The
SDIV-dependence of E5. Matched-accuracy cost tables recomputed with the pole correction.
Evidence: `equilibrium_green_iterated_c4_evidence.tar.zst` (harness, variants, scripts, run logs, refuted P1 patch).

## Continuation 5 (2026-11-25): SACRA exporter as the evaluator's second caller; iteration overhead

**Result: EXPORT-HOLDS along s; PARTIAL along mu (equal to `interp` within 9 % at the solver's MDIV floor).**
Commits: 57c3c3b (`grid_nodes`; enthalpy moves, reverted in e95923b), c958247 (overhead fix), d6ab0dd (exporter on
`green_matter_mod`). Native is bitwise, including the native 0.80 SACRA file, and B5 is identical to base, including
`test_gr_uniform`. The X1–X5 numbers come from the 45e040b tables, which were re-checked as described under Tests.

**Design.**
- `green_matter_mod` (new, src/theory) provides `green_evaluate_matter(s, mu, fields, matter, status)`. It calls
  `green_evaluate`, then `uniform_background_enthalpy` (left in perturbation_grid_mod), then the EOS at that enthalpy.
- It follows the nodal conventions of `update_eos_and_velocity`: v² > 1 is 0; for s > s_e the enthalpy floor and
  p = e = 0; otherwise h = max(h, h_min); rho_0 only above the floor (exporter_mod.f90:76).
- The matter is consistent with the evaluated fields. It is not the matter the rule integrated, which is the EOS at
  each cell's cubic of the nodal first integral, on the solver rays only. The gap at midpoints is h 1e-7 at 401 and
  3e-6 at 101 (Continuation 4).
- `initial_data_for_sacra_aei` stays a thin caller: grid → `green_evaluate_matter` → write.
  - The export grid follows the solver laws: `grid_nodes` (grid_mod), s uniform with SMAX/(n−1), mu by the
    collocation. The header (SDIV, MDIV, s_pwr; exporter_mod.f90:69) promises these laws at
    `sacra_sdiv` × `sacra_mdiv` (0 means the solver grid).
  - The last node is evaluated at min(s_x, s_gp(SDIV)); the clamp measured 0 on every export here.
  - omg is written as the solver's array value: Omega_e under uniform rotation (`Omg = Omega_e`,
    spin_updates_mod.f90:157), 0 on a sphere. It matched the header Omega_e on all 8241 rows.
  - sphi is 0, since the rule is GR only.
  - Native refuses any export grid other than the solver grid (`error stop`). The run output echoes the export grid.
- Use-graph check: green_matter_mod reaches 24 modules transitively (module- and procedure-level `use`). Among them:
  green_evaluation_mod, cell_green_mod, perturbation_grid_mod, spin_updates_mod, regrid_mod, grid_mod, eos_mod,
  toolkit_mod. It does not reach exporter_mod, analysis_mod, spin_integration_mod or itself, so (G) holds.
- Lines the owner's local `src/para_panel.f90` needs at landing:
  - `integer, parameter :: GREEN_NODAL = 0, GREEN_CELL = 1` and `integer :: green_rule = GREEN_NODAL` (rotation
    block).
  - `integer :: sacra_sdiv = 0` and `integer :: sacra_mdiv = 0` (after `sacra_export`).

**Tests** (2 jobs or fewer, 1 thread; per-column max error over the column's max of the reference; classes: inside,
the surface band of one coarse cell, outside).
- **X0** (d6ab0dd): rule export on the solver grid against the 37ed756 nodal file of the same row (MPA1 sphere, MPA1
  0.80, SLy 0.80, 201). Metric ≤ 9.9e-13, matter ≤ 1.3e-12, omg identical. The native files are byte-identical.
- **X1** (sphere, export at 1601 against exact TOV):

| row | Green metric (max) | Green p / e / rho_0 (surface) | (a) e / rho_0 (surface) | (b) native 1601 metric |
|---|---|---|---|---|
| MPA1 201 | 8.1e-8 | 2.6e-9 / 1.5e-7 / 1.6e-7 | 1.2e-2 / 1.3e-2 | 2.8e-6 |
| SLy 201 | 6.5e-8 | 7.5e-10 / 4.1e-8 / 4.4e-8 | 6.7e-3 / 7.3e-3 | 2.8e-6 |
| MPA1 101 | 1.3e-6 | 3.1e-8 / 5.4e-7 / 5.9e-7 | 3.3e-2 / 3.5e-2 | |

  - Green equals the solver's own error on shared points: gama inside 7.508e-8 against 7.508e-8 for (a), which is
    the nodal error.
  - Green ≤ (a) in every column and class, except gama inside, where the two are equal to ≤ 4e-5 relative (the
    maximum is at a shared node).
- **X2** (axis 0.80, 201 exported on the 801 nodes against the rule's 801 solve).
  - Green: gama 1.13e-7 (the 201 solve's own error), ww 7.5e-8, e 1.9e-7, rho_0 2.0e-7.
  - (a): ww 8.9e-6, e 1.1e-2.
  - In mu (MPA1, MDIV 41 exported at 81, against a MDIV-81 solve): Green metric 1e-10 to 4e-8; (a) the same within
    9 % (alpha inside 3.36e-9 against 3.08e-9). Both sit at the solution's own MDIV dependence, which comes from LMAX
    10 truncation and the 41-point projection. Matter: Green 2e-8, (a) 4e-3.
- **X3** (reported only):
  - The representation's surface root lies inside the table's wet/dry bracket on every ray of every export.
  - A reader's linear extrapolation misses the root by 0.032 export cells at 201, 0.0099 at 801, 0.0051 at 1601 and
    0.0026 at 3201.
  - Rest mass by a reader rule (trapezoid in s, collocation weights in mu), table/M0 − 1:

| table | export | solver nodes |
|---|---|---|
| sphere, 201 solve exported at 1601 | −4.0e-6 (MPA1), −2.9e-6 (SLy) | −4.3e-4 (MPA1), −3.4e-4 (SLy) |
| 0.80, exported on the 801 nodes | −1.3e-7 | −1.3e-5 |

- **X4:** matter by `interp` of the nodal matter is comparator (a)'s matter: 1e-2 at the surface against 1.5e-7. It
  fails, as intended.
- **X5:** 1601 × 41: 0.36 s, 23 MB; 1601 × 81: 0.85 s, 46 MB, RSS 36 MB; 3201 × 161: 2.8 s, 181 MB, RSS 73 MB.
- **Rerun vs carried over:** X0 rerun in full at d6ab0dd; X1 MPA1 201 → 1601 table byte-identical to 45e040b; X2 MPA1
  0.80 Green errors equal to 6 digits (3 of 30 entries differ in the last digit); all other rows carried over.

**Inlining finding (report-only).**
- With `barotropic_enthalpy` called across modules, `update_eos_and_velocity` moves rotating fields at ≤ 9.6e-14 and
  globals at ≤ 1.3e-14.
- `test_gr_uniform` (OneModel, production stop 1e-7):
  - Slow rot. I moved 12.699701982 → 12.699686053 (1.3e-6) and GH M4 spread moved by 6e-7.
  - A variant with the function local restores both exactly.
  - Both binaries take 33 iterations, stop at residual 5.0842e-8 (equal to 3e-8 relative), and give M to 2e-15.
- So the iteration path does not change; the moment-of-inertia and multipole diagnostics amplify field rounding by
  about 1e7 (not localised further). Hence the revert and `green_matter_mod`.

**Iteration overhead** (median of 16 interleaved samples, 7 + 9; the 9-sample spreads were 3–15 % with load average
3–5 from other sessions).

| binary | MPA1 sphere 401 per iteration | SLy 0.80 401 per iteration | cell-target phase (sphere / 0.80) |
|---|---|---|---|
| (a) 920a978 | 10.82 ms | 10.37 | 8.64 / 9.50 |
| (a') 920a978, LTO | 10.69 | 10.52 | 8.63 / 9.32 |
| (b) f0e5611, move | 11.52 (+6.5 %) | 11.70 (+12.8 %) | 9.51 / 10.78 |
| (c) a78da35, + evaluator and state | 11.26 (+4.0 %) | 10.81 (+4.2 %) | 9.21 / 9.82 |
| (d) b89554b, + pole | 11.28 (+4.2 %) | 10.87 (+4.9 %) | 9.21 / 9.70 |
| (e) b89554b, LTO | 11.29 (+4.4 %) | 11.06 (+6.7 %) | 9.21 / 9.82 |
| c958247, the fix (its cell targets, as a variant) | 11.11 (+2.7 %) | 10.48 (+1.1 %) | 8.82 / 9.40 |

- LTO changes nothing and is bitwise to non-LTO for (a) and (d) on both rows: lost inlining is not the cause.
- The overhead was in the cell-target phase. All other phases were equal. The state save measured about 0 (removing
  it changed the phase by −0.7 % / +0.3 %), because it moves rather than copies; only the grid and `last_ray` are
  copied.
- c958247 makes the matter moments (n, route, cell), so `matter_piece_moments` gets a contiguous section with no
  copy-in/copy-out per piece. It also takes the band loop's route powers from a per-call table. Rows are bitwise.
- Remaining: +2.7 % / +1.1 % on medians, +1.0 % / +0.5 % on minima. The phase is +2.1 % / −1.1 %. Not attributed:
  this is within the spread.
- Trampolines (reported, not changed):
  - About 11 % icache invalidation plus 5 % JIT toggles in both (a) and HEAD. `eos_cell_products` (toolkit_mod.f90:936)
    creates `knot_residual` (:986 → `brent_core` :966) in its prologue on every call: 206 of its 302 samples at 3201.
  - `interp_eos` (eos_mod.f90:366) does the same with `interpolation_residual` (:394 → :384).
  - Per ray call: `root_residual` (cell_green_mod.f90:416 → :396), `piece_model`, `piece_local_model` (:543, :555 → :521).
  - Smallest removal: make `knot_residual` and `interpolation_residual` module procedures, with their context (the
    knot, left_h, right_h and a `local_model` procedure pointer; the interpolation target) in module variables, so no
    nested-procedure address is taken per call.

**Functions added** (search `rg -i 'uniform_background_enthalpy|barotropic_enthalpy|pe_at_h|regrid_fields|make_grid'`):
`green_evaluate_matter` (new; nearest the EOS loop of `update_eos_and_velocity`, spin_updates_mod.f90:369-377);
`grid_nodes` (moved out of `make_grid`, bitwise); the exporter rule branch (new; nearest `regrid_fields`, nodal interp).

**Dev, for the later landing:** no hunks overlap with 4767504 (toolkit_mod 146, 382-440), cea95fd (perturbation_grid_mod
from 852) or 6ce5f52 (eos_mod, ad_mod); recheck the `pe_at_h` response keywords in `surface_product_quadrature`.
**Not checked:** a reader that rebuilds the grid from the header instead of the s, mu columns (no reader here).
Evidence: `equilibrium_green_iterated_c5_evidence.tar.zst`. Deleted: 485 MB of export tables (runs/c5/x 421 MB, xs 33 MB,
x0 31 MB); kept: `build-test/hist` (275 MB of historical build trees, for the owner's timing).

## Continuation 7 (2026-11-25): differential rotation (const_j, uryu) under the cell rule

Error figures are labelled ABSOLUTE (against an independent exact reference, with its accuracy), CROSS (rule against
native at high resolution, accurate only to that native row's error, stated) or SELF (successive resolutions of one
rule).

**Result: const_j DIFFERENTIAL-HOLDS; uryu PARTIAL with the nodal λ1 peak, superseded by Continuation 7b (uryu
DIFFERENTIAL-HOLDS with the peak between nodes).** The uryu numbers in this section are those of the nodal peak.
Nothing new is solved for the laws: the rule's nodal first integral gains the rotation-law term, and the cell cubic,
pieces, EOS products, kernel moments and evaluator are the same bodies. The root tolerances stay the production
constants (owner ruling): `TOLERANCE_ROOT = 1e-5` (absolute, Ω) and `TOLERANCE_FMAX = 1e-7` in
`update_angular_velocity`.
- const_j: fields, M and R_e converge at the rule's order. Ω, J and T/W stop at the root-tolerance floor, which
  native shares.
- uryu: the λ1 condition is evaluated at the nodal maximum of the equatorial Ω (spin_updates_mod.f90:241-273). That
  is an O(h²) definition of the law whose error depends on where the peak falls between nodes. It dominates the
  rule's self-differences, and native shares it (cured in 7b).

**Code.**
- rotation_law_mod gains:
  - `law_omega_c`, a context variable like `ctx_exp2re2rho`. The law residuals and `intF` read it, and it is set
    wherever Omega_c is set (const_j, uryu, and the start of `update_eos_and_velocity`).
  - `law_specific_momentum`, which replaces three copies of F (spin_updates_mod.f90:200, :289; rotation_law_mod.f90:69).
  - `rotation_law_enthalpy(h, Ω, F)`, which replaces the const_j and uryu enthalpy terms (:356, :361). It returns h
    plus the term, and is exactly h under uniform rotation because Ω = Ω_c there.
- `ray_first_integral` (cell_green_mod) adds the law term at every node. F is recomputed from nodal Ω on the dry nodes
  of the surface cell too. Nodal Ω exists there: production solves the law up to 2·SDIV/3 (const_j) and 3·SDIV/4
  (uryu), and the surface cell's stencil reaches only last+2. Production instead zeroes F_j beyond s_e (:358).
  `law_scale` is 1 inside the iteration and r_e after it.
- `green_matter_mod` solves the law at each point: `zbrent_rot` at the evaluated (ρ, ω, s, μ), tolerance 1e-13
  relative, guessed from the nearest node; without a bracket it takes that node's value.
  `uniform_background_enthalpy` gains an optional Ω; the matter output gains an Ω column, which the SACRA export
  writes as omg.
- `zbrent_rot` gains an optional `found`. The "uniform rotation only" refusal is removed; "GR without scalar field
  only" stays.
- Native const_j and uryu rows (MPA1_SR at 401; SLy_SR const_j) are byte-identical to 2626e1f, both fields and law
  state, and so are the uniform rule rows.

**D1/D2** (axis 0.70, the test_gr_constj and test_gr_uryu parameters; relative; production tolerances unless marked;
columns 2-5 SELF, the last CROSS against native 3201, whose own error is about |1601−3201|/3 for its second order):

| row | rule \|201−401\| M / R_e / J | rule \|401−801\| | native \|1601−3201\| | fields 401−801 vs native 1601−3201 | rule 401 vs native 3201 (fields) |
|---|---|---|---|---|---|
| const_j MPA1_SR | 4e-10 / 4.4e-8 / 3.9e-7 | 1.0e-9 / 7.5e-9 / 1.7e-7 | 1.4e-8 / 1.1e-6 / 7.5e-7 | rho 4.6e-9 vs 1.2e-6 | 3.9e-7 |
| const_j SLy_SR | 3.5e-9 / 3.3e-8 / 2.3e-7 | 2.4e-10 / 4.9e-9 / 1.1e-7 | 1.4e-7 / 1.1e-6 / 3.8e-7 | rho 3.5e-9 vs 1.2e-6 | 2.9e-7 |
| uryu MPA1_SR | 7.1e-6 / 2.7e-5 / 1.7e-4 | 1.9e-5 / 3.1e-5 / 8.2e-5 | 1.3e-7 / 5.0e-7 / 1.7e-6 | rho 2.9e-5 vs 5.5e-7 | 2.8e-5 |
| uryu SLy_SR | 1.3e-9 / 6.3e-8 / 6.4e-7 | 2.5e-7 / 1.3e-6 / 7.2e-6 | 1.5e-7 / 9.7e-7 / 1.1e-6 | rho 9.3e-7 vs 1.0e-6 | 3.4e-6 |

- const_j: rule 401 against native 3201 (CROSS) sits at native's own error (|1601−3201|/3 ≈ 4e-7). The nodal Ω self-differences
  are 3–5e-6 in both rules, the root-tolerance floor, and J and T/W stop there.
- Scratch, report-only (SELF): the same binary with the two constants tightened (1e-13, 1e-12; not committed) gives const_j
  MPA1_SR fields rho 2.7e-8 → 1.8e-9 and gama 1.6e-7 → 9.9e-9, and J 2.0e-8 → 1.3e-9: ratios 15–16, order 4. uryu
  barely moves (MPA1 J 1.7e-4 → 1.7e-5).
- uryu peak (a definition gap, not an error against a reference), (parabolic through 3 nodes − nodal)/nodal maximum: MPA1_SR 8.7e-4 / 1.1e-4 / 6.9e-5 and SLy_SR
  4.7e-5 / 7.9e-5 / 6.7e-5 at 201/401/801. These exceed the rule's J self-differences, so the uryu label is PARTIAL.

**D0** (CROSS against the uniform law, the A_diff → ∞ limit; how far A_diff 1e3 sits from that limit is not separated
from the root-tolerance floor; MPA1_SR 201; M / R_e / J): A_diff 1e3 gives 1.9e-6 / 3.3e-6 / 3.3e-6 for the rule and
1.9e-6 / 3.3e-6 / 3.3e-6 for native. A_diff 1e4 gives 1.7e-4 / 3.0e-4 / 3.2e-4 and 1.6e-4 / 3.0e-4 / 3.1e-4. The limit
sits at the root-tolerance floor: a 5e-6 error in Ω enters the law term as A²δΩ²/2. The rule reproduces native's
limit to 2 digits.

**D3:** (residuals, not errors) iterations equal native's (52/52 const_j MPA1, 47/47 SLy, 52/52 uryu MPA1). Hamiltonian norm at 401, rule
against native: 2.34e-3 vs 2.41e-3 (const_j MPA1), 1.20e-3 vs 1.24e-3 (const_j SLy), 2.90e-3 vs 2.97e-3 (uryu MPA1).

**D4** (SELF; wrong variant: the production convention, law term zero beyond s_e, in the surface-cell cubic): const_j
MPA1_SR fields 201−401 4e-4 to 1.7e-3 and 401−801 1.4e-4 to 7.6e-4; uryu similar. This is 10⁴ to 10⁵ times worse than
the rule, so it fails as intended.

**D5** (SELF: const_j MPA1_SR 201 exported on the 801 nodes against the rule's 801 table, with reader `interp`
as comparator):
- Green ≤ `interp` in every column and class, apart from a tie in gama inside (1.157e-7 against 1.157e-7).
- omg 7.6e-8 against 8.6e-8, v² 2.0e-7 against 4.6e-7, e 2.2e-7 against 6.4e-3. Outside the star `interp` gives omg
  0.48.

**Point solves:**
- const_j: every point has a root. uryu: 40 points outside the star have no root; irrelevant by owner ruling. They are
  the 40 off-axis points of the last s row (s = SMAX, beyond s_e, enthalpy at the floor) on MPA1_SR 201 and 801
  and SLy_SR 201 (harness print, `brk.txt` in the evidence).
- The law solved at the point (A) against the cell cubic of nodal Ω (B), a consistency figure: const_j 2.7e-6 at both midpoints and nodes
  (the root tolerance of the nodal values); uryu up to 1.1e-4 at midpoints against 4.4e-6 at nodes.

**Tests.** test_green_rule gains one const_j and one uryu row (SELF: rule against native self-convergence, 101 vs 201, MPA1;
bar: below native or within the 1e-5 root tolerance). Suite time +3.9 s (5.9 s for the test). Measured
|101/201 − 1| for M / R_e / J:
- const_j: rule 5.6e-6 / 3.1e-6 / 1.1e-5 against native 8.6e-4 / 9.9e-5 / 1.7e-3.
- uryu: rule 1.2e-5 / 8.7e-5 / 5.0e-4 against native 6.5e-4 / 2.7e-4 / 1.6e-3.

test_gr_constj and test_gr_uryu were not extended: they end in `stop` and are checked against frozen references.

**Functions added:**
- `law_specific_momentum` and `rotation_law_enthalpy`: consolidations of the production statements cited above.
- `law_omega_c`: modelled on `ctx_exp2re2rho`.
- Extended in place: `uniform_background_enthalpy`, `zbrent_rot`, `green_evaluate_matter`, `ray_first_integral`.

**Not checked:**
- Differential laws under the scalar-tensor theory, which stays refused.
- MDIV dependence.

Evidence: `equilibrium_green_iterated_c7_evidence.tar.zst`.

## Continuation 7b (2026-11-25): the uryu λ1 condition at the maximum between nodes

**Result: uryu DIFFERENTIAL-HOLDS at the root-tolerance floor; native improves where its maximum sat between nodes.**
Labels as in Continuation 7 (ABSOLUTE, CROSS, SELF).

**Code.**
- One definition for both rules. `uryu_rotation` takes the equatorial Ω maximum between nodes from
  `cell_cubic_maximum` (toolkit_mod, new). So does `shoot_Fmax`, which has no caller.
- `cell_cubic_maximum` builds the cell Green rule's cubic (centred four-node stencil, `lagrange_monomials`) on the two
  cells beside the nodal maximum, and evaluates it at its turning points (`cubic_turning_points`).
- `cubic_turning_points` moved verbatim from cell_green_mod to toolkit_mod, the common owner. rotation_law_mod cannot
  use cell_green_mod, which uses it.
- The full scan now stops two nodes past the nodal maximum, where it used to stop one past. `reset_uryu_peak_cache`,
  the narrow scan and the Fmax loop are unchanged. The cubic uses only nodes solved in the same pass.
- Move check: the rule rows the peak cannot reach are byte-identical to the first C7 commit. These are uniform 0.80
  and const_j 0.70 (MPA1_SR 401), plus native const_j. The four B5 rows and test_gr_constj are identical to dev.

**Self-convergence**, before → after (SELF; relative; axis 0.70; M / R_e / J; fields as the max of rho):

| row | rule 201−401 | rule 401−801 | native 801−1601 | native 1601−3201 |
|---|---|---|---|---|
| MPA1_SR before | 7.1e-6 / 2.7e-5 / 1.7e-4 | 1.9e-5 / 3.1e-5 / 8.2e-5 | 5.9e-7 / 8.4e-6 / 1.6e-5 | 1.3e-7 / 5.0e-7 / 1.7e-6 |
| MPA1_SR after | 1.9e-8 / 1.4e-6 / 5.5e-6 | 5.3e-8 / 2.3e-7 / 4.1e-7 | 7.8e-7 / 4.6e-6 / 4.1e-7 | 1.3e-7 / 5.1e-7 / 1.7e-6 |
| MPA1_SR rho | 2.0e-5 → 1.0e-6 | 2.9e-5 → 1.7e-7 | 7.0e-6 → 4.9e-6 | 5.5e-7 → 5.6e-7 |
| SLy_SR before | 1.3e-9 / 6.3e-8 / 6.4e-7 | 2.5e-7 / 1.3e-6 / 7.2e-6 | 3.7e-7 / 8.2e-6 / 1.9e-5 | 1.5e-7 / 9.7e-7 / 1.1e-6 |
| SLy_SR after | 1.7e-8 / 7.9e-7 / 3.7e-6 | 1.1e-8 / 1.1e-7 / 5.8e-7 | 2.4e-8 / 4.5e-6 / 2.4e-6 | 1.5e-7 / 9.7e-7 / 1.1e-6 |
| SLy_SR rho | 5.7e-8 → 5.8e-7 | 9.3e-7 → 7.7e-8 | 6.6e-6 → 4.8e-6 | 1.0e-6 → 1.0e-6 |

- Rule:
  - Before, the differences did not fall with resolution (MPA1 rho 2.0e-5 then 2.9e-5; SLy J 6.4e-7 then 7.2e-6).
    The small SLy 201−401 came from similar peak offsets at 201 and 401.
  - After, they fall by 6 to 14 per doubling: J by 13.6 and 6.4, rho by 6.0 and 7.5.
- Native 801−1601:
  - J falls 39× (MPA1) and 8× (SLy); T/W, R_e and the fields fall too.
  - MPA1 M rises from 5.9e-7 to 7.8e-7.
- Native 1601−3201 is unchanged, because the nodal maximum sits at the same s at 1601 and 3201 (0.116875 MPA1,
  0.129375 SLy; `peak_where`).
  - Both rows get the same correction: parabolic gain 2.0e-6 and 2.1e-6 (MPA1), 4.1e-7 and 4.5e-7 (SLy). Both move
    by the same J, +1.6e-7 and +4.4e-8.
  - At 801 the maximum sits 0.42 to 0.46 cells off its node, with a gain of 7e-5.
  - Native J is no longer monotone, 4.1e-7 then 1.7e-6. The 1601−3201 J difference is as large as native's own
    field self-difference (gama 2.3e-6); not attributed further.
- Iterations: rule 52/52/52 and 47/47/47; native 52/52/51 and 47/47/47. Before: rule 50/52/52 (MPA1), native
  51/52/53.
- Scratch, report-only (SELF; law tolerances tightened):
  - Rule 201−401 → 401−801 falls by 11.6 to 12.6, about order 3.6: MPA1 rho 5.9e-7 → 4.7e-8 and
    J 5.7e-6 → 4.6e-7; SLy rho 4.3e-7 → 3.7e-8 and J 3.7e-6 → 3.1e-7.
  - The smaller production ratios come from the root-tolerance floor. The nodal Ω self-difference is 9.3e-6 / 1.0e-5
    for rule 401−801 and 9.2e-6 / 9.6e-6 for native 1601−3201.
- Finding (report-only; CROSS between tolerances):
  - The tight rule 401 differs from the production native 3201 by 1.4e-5 in fields and 3.1e-5 in J for MPA1, and by
    9.8e-6 and 2.4e-5 for SLy. Between production rows the same gaps are 1.2e-7 and 3.3e-7.
  - The production tolerances therefore shift every uryu row by about 1e-5 in the fields. Self-differences and
    same-tolerance CROSS figures do not see this. The same comparison for const_j gives 1.8e-7.
  - The nodal-peak build showed the same shift (uryu-tight, 9.9e-6 in M). The tolerances stay as ruled.

**D2** (CROSS against native 3201, whose own error is about |1601−3201|/3):
- Rule 401 fields rho / gama / ww: MPA1 1.2e-7 / 4.9e-7 / 7.3e-7, SLy 2.4e-7 / 7.2e-7 / 1.0e-6 (before: rho 2.8e-5
  and 3.4e-6).
- M / R_e / J: MPA1 5.6e-8 / 5.6e-9 / 3.3e-7.

**D3** (residuals): iterations at 401 equal native's (52/52 MPA1, 47/47 SLy). The Hamiltonian norm, rule against
native, is 2.905e-3 vs 2.973e-3 (MPA1) and 1.532e-3 vs 1.571e-3 (SLy).

**Tests.**
- test_green_rule uryu row (SELF; 101 vs 201; M / R_e / J): rule 4.6e-6 / 2.1e-5 / 1.4e-4 against native
  6.3e-4 / 2.0e-4 / 1.2e-3. Before: rule 1.2e-5 / 8.7e-5 / 5.0e-4, native 6.5e-4 / 2.7e-4 / 1.6e-3. 20 passed.
- test_interp gains an exact-cubic check of `cell_cubic_maximum`; the nodal maximum is 1.4e-5 below the true one.
- The other rows that solve a uryu star pass: test_gr_near_sphere (uryu gaps −9.93e-4 cold and warm, bar 1e-2) and
  test_neutral_dispatch.
- test_gr_uryu reference regenerated (native 401, MPA1, e_c 0.8e15). Before regeneration it failed on GH S3 and
  GH M4 against the 1e-4 bar. Moves are new/old − 1. The old reference equals the dev output, apart from Slow rot. I,
  which was pinned 1.0e-6 below it:

| quantity | old | new | move |
|---|---|---|---|
| Central / Equator Omega (Hz) | 1744.485056736 / 523.345517021 | 1744.544896706 / 523.363469012 | +3.43e-5 |
| Kepler Omega (Hz) | 1656.962762832 | 1656.948248699 | −8.76e-6 |
| ADM / Baryonic Mass | 1.995805811 / 2.261767255 | 1.995805750 / 2.261764787 | −3.1e-8 / −1.09e-6 |
| Ang. Momentum | 1.968641306 | 1.968712101 | +3.60e-5 |
| Slow rot. I | 9.849997597 | 9.850163141 | +1.68e-5 (+1.58e-5 from dev) |
| GH M2/M^3 | −7.306616727e-1 | −7.307071307e-1 | +6.22e-5 |
| GH S3/M^4 | −2.228362647e-1 | −2.228922919e-1 | +2.51e-4 |
| GH M4/M^5 | −6.751561970e-2 | −6.741459713e-2 | −1.50e-3 |
| T/W | 0.078456327 | 0.078460265 | +5.02e-5 |
| Coord / Areal R (km) | 10.196683835 / 13.459916362 | 10.196765787 / 13.460002445 | +8.0e-6 / +6.4e-6 |

  Central rho, central energy and axial ratio are unchanged.
  - At 401 the λ1 condition moves by about 1e-4: the parabolic gain on the MPA1_SR native 401 row is 1.07e-4, and J
    there moves +9.7e-5.
  - GH S3 and GH M4 move 7 and 42 times as much as J. They are the amplified diagnostics of Continuation 5. The M4
    move is 1.0e-4 absolute, against a printed fit spread of 2.7e-5.

**Functions added.**
- `cell_cubic_maximum` is new. Search: `rg -n -i 'parabol|vertex|turning|peak|maxloc' src`. No existing body finds a
  maximum between nodes. The nearest are `cubic_turning_points`, which it calls, and the cell cubic of
  `ray_root_pass`, whose stencil and evaluation it uses.
- `cubic_turning_points` moved verbatim.

**Not checked:** M4 and S3 self-convergence (only native 401 runs them). MDIV dependence.
Evidence: `equilibrium_green_iterated_c7b_evidence.tar.zst`.
