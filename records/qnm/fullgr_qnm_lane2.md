# Full-GR QNM lane 2 — tensor grid, outgoing factor, band assembly (stage 3a) — 2026-11-16

Opus lane, brief `~/.celephais/briefs/brief_fullgr_qnm_lane2_opus_20261116.md`, scope
`records/qnm/fullgr_solver_plan_2.md:60-96` (row 3a) with plan P1-P5. Worktree /Users/horay/ptmp/GRASS.wt/qnm_lane1,
detached; start HEAD 85afa84 (lane 1), commits 43f27ae (refactor), 61c55e3 (feat), this record.
Labels: [M] measured here, [P] from code or derivation, UNVERIFIED as stated. Acceptance rulings 1-9 (dispatcher,
2026-11-16) are cited as "ruling n".

## What landed

| File | Content |
|---|---|
| `src/neutral/nonaxisymmetric/stationary_f_mode_mod.f90` | angular block of `prepare_stationary_grid` (85afa84 :499-513) moved to public `angular_derivative_matrices(grid, exponent, parity, Dt0, Dtt0, Dt, Dtt)` (:540-577), called at :499 with `(result, m_mode, 0)`; parity 1 adds the mu G(mu^2) base; `stationary_grid` public |
| `src/qnm/qnm_tensor_grid_mod.f90` | `qnm_grid` (extends `stationary_grid`), `prepare_qnm_grid` :31, `helicity_powers` :49, `helicity_frame_jets` :62, `helicity_components` :113, `outgoing_phase` :134, `qnm_node_block` :155, `qnm_unknown_index` :190, `assemble_qnm_metric_band` :206, private `jet_matmul` :311 |
| `tests/qnm/test_qnm_tensor_grid.f90` | CTest row (86 checks); argument `ladder` (127 checks) for 801 points, n_mu 8, the 401 x 8 solve, G-INC |
| `CMakeLists.txt`, `Makefile`, `tests/CMakeLists.txt`, `docs/TESTING.md` | build lists next to lane 1's entries; one test row; component total 705 -> 782 |

Discretisation (plan P3/P4, as built). Ten helicity coefficients tt, tz, zz, C0, t+, t-, z+, z-, ++, -- of
`fullgr_boundary_3.md:17-35`, each `sin^q mu^p G(mu^2)` with q = |m-s|, p = 0 iff sector*(-1)^(n_z) = 1.
Unknowns u = C/chi, chi = (1-s) exp(-lambda phi), phi = r_e s/(1-s) - 2M log(1-s); rows are the reduced metric
rows of `evaluate_qnm_metric_rows` divided by chi (jets of C/chi from jets of u through
dln chi/dr = -(1-s)/r_e - lambda(1+2M(1-s)/r_e)), decomposed into the same ten helicity components. Nodes 2..n_s
on the GRASS grid to SMAX, radial-major, angular inside, coefficients innermost, centre unknowns first.

Centre (q+p = 0 coefficients): one unknown shared by all angular nodes, closed by the regularity row
d_r(chi u) = 0 at r = 0 (C even in r), quadrature mean over the angular nodes; precedent radial_qnm_mod.f90:156-157
(m=0 centre rows d_s = 0). Coefficients with q+p >= 1 drop node 1 (value 0), as stationary_f_mode_mod.f90:889 (:863 at 85afa84).

Outer node (pre-registered branch, ruling 3, triggered): the rows at s = SMAX are the sixth difference of u along
each radial line, u_n - 6u_(n-1) + 15u_(n-2) - 20u_(n-3) + 15u_(n-4) - 6u_(n-5) + u_(n-6) = 0. **This is an
extrapolation row, not a field equation**: it closes the square system at the characteristic outer boundary by
smoothness of u in s. `reduced_outer_rows=.true.` keeps the reduced rows there (diagnostic only).

Real 2N storage: 2x2 blocks [Re, -Im; Im, Re]; complex band b = 10((reach+1) n_mu - 1)+9 with reach 6 (rows at
node n_s use n_s-6..n_s), real band 2b+1, layout and row scale of `solve_band_system` (called unchanged).

## Angular-matrix route as landed (R2) and byte evidence

`volatile` checked against the compiler: gfortran 15.2.0 rejects `class(...), volatile, intent(in)` with
"VOLATILE attribute conflicts with INTENT(IN) attribute". The moved body therefore takes the grid
`volatile, intent(inout)`, like `result` in `prepare_stationary_grid`, keeping the per-statement fused 1-mu**2
evaluation that the a94b6a2 comment protects. The p = 0 statements are the old ones with `m_mode -> exponent`,
`result%mu -> grid%mu`; :506's operands read the copies Dt(j,:), Dtt(j,:) (same values).

Byte rows (ruling 5, reach = every caller of `prepare_stationary_grid`: stationary_f_mode_mod.f90:115, :612,
axisymmetric_neutral_mod.f90:171). Reference: build-qnm1 = 85afa84 code (`ninja -n` no work for its targets);
test_m0_rotating built at unmodified 85afa84 in build-qnm2 and copied aside (md5 fe5fef2e). Runner (disposable,
scratch): each binary with its ctest arguments and environment, stdout+stderr kept, masked only timing values
(`took`, `Elapsed time [s]`, `cpu s`, `STATIC_CPU_SECONDS`) and backtrace addresses, then `cmp`.

| Row | Raw-differing lines | Masked | Mode file md5 (ref = lane) |
|---|---:|---|---|
| physical_f_mode_newtonian | 2 | identical | 82e76304b510ce6acc4405e425d48ef8 |
| physical_f_mode_relativistic | 2 | identical | 566cb19de75ae99c53e3b31e39a0071a |
| physical_f_mode_fixed_mass | 9 | identical | e6f38e799b39c0276ec41cbf4ba56153 |
| physical_f_mode_weighted_normalization | 2 | identical | a973715752eec52d0fa4d18fa4d5142e |
| physical_f_mode_reject_continuity, _point | 16, 17 | identical | none (refused) |
| test_static_tide, _low_compactness | 2, 2 | identical | — |
| test_m0_rotating | 1 (cpu s) | identical | — |
| test_stationary_metric (sentinel outside reach) | 0 | identical | — |

Exit codes identical (reject rows 1 by design). Mode md5s equal lane 1's record (`fullgr_qnm_lane1.md:106-109`).

## Corrected memory table (ruling 1; supersedes plan P3, `fullgr_solver_plan.md:159-175`)

Reach 6 (outer node rows), b = 10(7 n_mu - 1)+9; real 2N: (5(2b+1)+2) 2N 8 bytes; native complex: (5b+2) N 16
bytes; N = 10(n_s-1) n_mu. GiB, 10 GiB single-job cap:

| n_mu | 401, real 2N | 401, native complex | 801, real 2N | 801, native complex |
|---:|---:|---:|---:|---:|
| 6 | 1.50 | 0.75 | 3.00 | 1.50 |
| 8 | 2.67 | 1.33 | 5.34 | 2.67 |
| 10 | 4.17 | 2.08 | 8.34 | 4.17 |
| 12 | 6.01 | 3.00 | 12.01 > cap | 6.00 |
| 16 | 10.68 > cap | 5.34 | 21.36 > cap | 10.68 > cap |
| 40 (CI MDIV-1) | 66.8 > cap | 33.4 > cap | 133.5 > cap | 66.7 > cap |

[M] check: 401 x 8 solve, formula 2.866e9 B, measured peak 2.877e9 B (MallocLargeCache=0). Largest real-2N fit
with margin: 801 x 10 (8.34) or 401 x 12 (6.01); 401 x 16 is over the cap (plan said a marginal pass).
macOS libmalloc caches freed large blocks: the CTest row peaks at 0.58 GB RSS with the default allocator and
0.30 GB with `MallocLargeCache=0` [M]; ladder-class jobs (several GB matrices in sequence) should run with the
cache off or count the cache.

## Gate table (each once; flat background r_e = 1, M = 0, omega r_e = 0.9+0.1i unless stated)

| Gate | Bar (measure) | Measured [M] |
|---|---|---|
| j_2 series vs closed form at \|omega r\| = 2 (harness) | 1e-12 relative | 1.5e-15 |
| G-ANG0 (q,p) matrices on sin^q mu^p G(mu^2), q 0..4, p 0/1, n_mu 4/8 | 1e-11 (max gap / max exact) | 5.2e-15, 3.5e-14; swapped parity misses 1.43, 2.50; (m,0) bitwise equal to the grid's (m 0, 2) |
| G-PAR2 (a) predicted-odd node-block entries at mu = 0, m 0/2/3, nonflat even background | exact zero | 0 nonzero; wrong prediction (tz even) finds 29, 30, 31 |
| G-PAR2 (b) mirror identity mu = +-0.43 | 1e-13 relative | 0.0 (bitwise) |
| G-PAR2 (c) row decomposition inverts the frame | 1e-13 | 5.6e-17 |
| G-FLAT E_out = max_(r>r_e/4) \|Ax\| / (\|lambda\|^2 max_window \|x\|), n_mu 4 | strictly decreasing 201/401/801 | m=0: 4.48e-5, 7.60e-7, 1.22e-8 (slopes 5.88, 5.96); m=1: 4.47e-5, 7.59e-7, 1.26e-8 (5.88, 5.91); m=2: 4.46e-5, 7.58e-7, 1.25e-8 (5.88, 5.92); expected 6 |
| G-FLAT angular independence, 401, n_mu 8 vs 4 | within 10 % | 7.5769e-7 vs 7.5768e-7 |
| WV2 incoming h_2^(1) in the outgoing representation | miss by 1e3 (local measure, below) | local 0.504, 1.086, 1.243 vs 1.74e-5, 4.78e-7, 9.94e-9 (m=2) |
| WV3 q -> q+2 on C_++, m=2 (centre unknown removed) | centre rows miss by 1e3, not decreasing | E_centre 8.45e3, 3.41e4 vs 1.33e-9, 1.04e-9 |
| WV3b q -> q+2 on h_tt, m=2 | far rows miss by 1e3, 201/401 < 2 | local 0.403, 0.503; global 0.355, 0.355 |
| Outer row rho_last = \|(Ax)_ns\| / (row_scale max \|x\|_last 7 nodes) | branch at 401 > 1e-6 | reduced rows 4.53e-2, 2.29e-2, 1.15e-2 (first order); sixth difference 4.72e-10, 6.68e-12, 9.94e-14 |
| G-SOLVE rhs = A x_regular, solve_band_system | status 0, residual 1e-12, error 1e-8 | 201x3: 2.6e-14, error 6.1e-14, rcond 5.5e-6; 201x4: 3.1e-14, 3.8e-14, 4.6e-6; 401x8: 2.3e-13, 9.2e-14, 6.0e-7 |
| G-CENTRE pointwise: C/r^(q+p) at +-r, m 0/1/2 | 1e-13 | 0.0 |
| G-CENTRE E_centre (rows r < r_e/4 and centre rows, regular j_2 vector), as first registered | strictly decreasing 201/401/801 | **failed at 801** (mis-registered, section below): m=0 1.26e-9, 6.16e-10, 1.38e-9; m=1 1.37e-9, 1.16e-9, 3.61e-9; m=2 1.33e-9, 1.04e-9, 4.99e-9 |
| G-CENTRE as re-registered (dispatcher ruling on the STOP) | (1) 201 -> 401 decrease at omega r_e = 0.9+0.1i (m 0, 1, 2) and 2.7+0.3i (m 2); (2) node-2 floor <= 1e-8 relative at 801 (ladder) | (1) 1.26e-9 -> 4.5e-10, 1.37e-9 -> 1.16e-9, 1.33e-9 -> 1.04e-9; fast 4.04e-9 -> 1.42e-10; (2) node-2 local residual at 801: 2.94e-9, 4.34e-9, 6.01e-9 (m 0, 1, 2), fast 5.76e-10; worst 6.0e-9 [M, rerun at 61c55e3 + test edit] |

Measure findings (reported, not re-registered silently):
- The registered E normalises by the window maximum, which sits at the singular inner edge r = r_e/4 for both
  phases: E_in = E_out to 4 digits at 201 and 401 (m=0: 4.4765e-5 both). The wrong-variant bars therefore use the
  local measure (each row over |lambda|^2 max |x| within the radial reach of its node); rows whose stencil
  underflowed to exactly 0 (incoming tail far out) are skipped. Its worst rows for WV2 are the outer nodes.
- WV3 on C_++ is exactly invisible in the far rows [P, M]: in flat space the C_++ row is the Legendre operator
  L_0; the change q -> q+2 adds c P_8(mu) to the interpolant (nodes = positive roots of P_8), and P_8 and
  L_0 P_8 = -72 P_8 vanish at the nodes. Row-9 residuals of the two variants at node 100 agree to 1e-11 [M].
  It is caught at the centre (its centre value is not zero); WV3b covers the far rows.
- `dgbmv` (Accelerate) raises the IEEE overflow, divide-by-zero and invalid flags on finite input with y = 0 and
  beta = 0 [M]; the assembly itself raises none [M]. The test asserts every residual vector finite.

## G-CENTRE three-point failure: diagnosis (STOP item, ruling 8; resolved, centre design accepted)

Worst row is node 2 at every resolution and frequency [M]. Discriminating observations:
1. omega r_e = 2.7+0.3i (node-2 truncation larger than the floor): E_centre 4.04e-9, 1.42e-10, 5.18e-10;
   201 -> 401 slope 4.8 (expected 5, one-sided f'' O(h^5), ope_eq_mod.f90:195), then the floor at 801.
2. At 801 the absolute node-2 residual is the same at both frequencies: 6.0e-9 x |lambda|^2 0.82 = 4.9e-9 and
   5.8e-10 x 7.38 = 4.3e-9 (times max |x|): not truncation.
3. n_mu 8 vs 4 at 401 (omega_main): node 2 3.86e-9 vs 1.25e-9, x3.1; predicted for 1/rho_min^2 of the
   axis-nearest node x3.69 (sin theta_min 0.2790 -> 0.1452).
4. 401 -> 801 growth of the absolute floor x4-5, as 1/r_2^2.
5. The centre regularity rows themselves converge: 9.3e-11, 1.9e-12, 1.8e-13 (m=0).
6. The value moves with compile-level rounding: m=0 at 401 gave 3.59e-10 and 6.16e-10 from two builds whose
   module code was identical (test code changed).
Reading: a rounding floor of the reduced rows at the first node, amplified by the 1/(r sin theta)^2 coordinate
factors at the axis-nearest angular node; relative 1e-9 at 401, about 5e-9 at 801, x4 per doubling. Not a centre
design defect: the centre treatment converges at the truncation rate where truncation dominates.
Dispatcher ruling (2026-11-16): centre design ACCEPTED; the three-point strictly-decreasing bar was mis-registered
for a row whose rounding floor grows like 1/r_2^2; G-CENTRE re-registered as proposed (gate table).
**For lane 3:** the node-2 rows carry a rounding floor of the reduced rows at the first radial node (not
truncation). It grows about x4 per radial doubling (so 1601 points, about 2.4e-8, would exceed the 1e-8 bar) and
scales like 1/rho^2 of the angular node nearest the axis (n_mu 4 -> 8: x3.1 measured, x3.69 predicted). Its
value at a given resolution moves with compile-level rounding (m=0 at 401: 3.6e-10, 6.2e-10, 4.5e-10 across
builds of identical module code).

## ASSUMPTION outcomes

1. Centre evenness of C_s/r^(q+p): holds [P] (Cartesian form, boundary_3:17-35) and pointwise [M] 0.0; used by
   the centre regularity row; the centre rows converge (1.8e-13 at 801). Node-2 rows: rounding floor above.
2. Scaled last-row coefficients at s -> SMAX: finite, but the reduced rows there are dominated by the rounding of
   the lambda^2 g^tt + L^2 g^rr cancellation: row-scaled residual 4.5e-2, 2.3e-2, 1.2e-2 (first order, predicted
   ~10/5/2.5 %). The plan's fallback (leading radiation row) is identically satisfied in factored variables;
   replaced by the sixth-difference extrapolation row (ruling 3).
3. Mass unit in the outgoing phase: M_code = mass G/(C^2 sqrt(KAPPA)) (stationary_f_mode_mod.f90:718 at this
   HEAD, :692 before the move), checked by test_static_tide G1/G3 exterior matching. `outgoing_phase` takes M in
   r_e units; flat gates use M = 0. UNVERIFIED: M against the GRASS asymptotic metric (lane 3).
4. Sector decoupling of the assembled operator: holds; G-PAR2 exact zeros, mirror bitwise, frame inverse 5.6e-17.
   In flat space the node block is diagonal in the helicity components [M].

## G-INC (report only, ruling 4): omega r_e = 0.9+1.0i, m=2, n_mu 4

| Quantity | 201 | 401 |
|---|---:|---:|
| E of the regular j_2 pure-gauge vector, whole grid | 2.58e-9 | 2.22e-10 |
| E_out (far), for scale | 1.63e-5 | 2.77e-7 |
| rcond 201 x 4, omega r_e = 0.9+0.1i | 4.64e-6 | — |
| rcond 201 x 4, omega r_e = 0.9+1.0i | 9.54e-17 (`solve_band_system` status 4, below 64 eps, :965) | — |

Reading: at Im omega r_e = 1 the regular solution, whose incoming part is a tail exp(2i omega r) that is smooth
and flat at s = 1, satisfies the discrete flat operator to truncation level over the whole grid. The metric band
matrix is singular to working precision (rcond down by 11 orders). At Im omega r_e = 0.1 the tail is unresolved
and rejected (WV2 local O(1)). So the factored outgoing phase does not reject incoming branches at w-mode
damping in flat space: plan P4 falsifier (c) observed at the operator level before lane 3. Decision for the
dispatcher: run the w-mode on this device, or design the Chebyshev exterior fallback (P4) first.
UNVERIFIED: the Im omega at which rcond collapses (two points only).

## Resources [M] (MallocLargeCache=0 where stated)

| Job | Wall s | CPU s | Peak |
|---|---:|---:|---|
| reference build (test_m0_rotating, -j 2) | 13.6 | 21.8 | 288 MB |
| lane builds (incremental, -j 2) | 3-5 | 4-6 | 300 MB |
| CTest row test_qnm_tensor_grid (ctest, re-registered) | 6.3 | — | 0.30 GB (cache off), 0.58 GB default |
| ladder (once, cache off) | 24.1 | 22.6 | 2.88 GB (401 x 8 solve) |
| byte rows ref / lane | 107.9 / 106.6 | 106.7 / 104.8 | 852 / 851 MB |
| landing ctest (14 rows incl. fixtures) | 112.7 | 110.8 | 853 MB |

0 swap growth (vm.swapusage used 2498 -> 2490 MB, other sessions). Landing run at 61c55e3, lock
/tmp/GRASS-suite.lock.d: `100% tests passed, 0 tests failed out of 14`, rows test_qnm_tensor_grid,
test_qnm_pointwise, physical_f_mode_* (6), test_static_tide (+low_compactness), test_m0_rotating,
test_stationary_metric.

## Functions added (searches: `rg -i 'helicity|cylindric|spin_weight|e_plus' src`; `rg -i 'outgoing|tortoise|exp\(-|zerilli|hankel|phase' src/qnm src/neutral src/tool`; no frame or phase body)

| Added | Nearest existing body | Why it cannot serve |
|---|---|---|
| `angular_derivative_matrices` | moved body of `prepare_stationary_grid` | not new |
| `helicity_frame_jets`, `helicity_components`, `jet_matmul` | SF basis products in `stationary_response` (stationary_metric_mod.f90:281-340), `potential_variation_metric` (axisymmetric_fluid_rows_mod.f90:93-164) | inline in a byte-pinned body / fixed real background bases, not helicity frames |
| `outgoing_phase` | none | — |
| `qnm_node_block`, `qnm_unknown_index`, `assemble_qnm_metric_band` | `solve_stationary_metric` (stationary_f_mode_mod.f90:810-923) | real, SF coefficients, Dirichlet outer value, nf <= 3; its unit-jet, jet_map, band and row-scale pattern reused |
| `prepare_qnm_grid`, `helicity_powers` | `prepare_stationary_grid` (called) | wrapper and table |
| sixth-difference row | `lagrange3` (contained in axisymmetric_neutral_mod) | quadratic, not callable |

## UNVERIFIED and limits

- Flat background only: no nonflat assembly known answer (the rows' background coupling is lane 1's K2).
- G-CENTRE: node-2 rounding floor documented above; 1601 points would exceed its 1e-8 bar.
- G-INC at two frequencies only; mass unit not checked against a GRASS background; Makefile route not built.
