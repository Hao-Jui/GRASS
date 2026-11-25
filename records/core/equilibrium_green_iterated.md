# Cell Green rule in the iterated equilibrium solver

2026-11-25 · worktree `GRASS.wt/green_rule`, base dev `9be2546` · prototype behind `green_rule = GREEN_CELL`, nothing landed ·
brief `~/.celephais/briefs/brief_green_rule_iterated_opus_20261125.md` · [TSV](equilibrium_green_iterated.tsv)

**Label: ITERATION.** K0 passes. The sphere passes B1 (fields 19 to 42 times closer to TOV than native 1601), B3 and B4.
At axis ratio 0.60 the cold start stops on the first iterate in all six rows, so B4 fails there and B2/B3 cannot be
measured. At 0.80 the rows converge in as many iterations as native. R_e and every field pass B2. M and J fail B2, and
most of that miss is the production mass integral, not the rule (restricted check below).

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
