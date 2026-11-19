# Full-GR QNM lane 4, continued — rotation sequence, R3/R5/R6/R7, stops — 2026-11-16

Continuation of [fullgr_qnm_lane4.md](fullgr_qnm_lane4.md) (same labels and ruling numbers).

## Step 4 — continuation at 401 x 8, n_mu 8, trials (8,1) [M]

One job (`rotating` mode, seeded with lane 3's 401 x 8 root): 11 roots and 10 real projections, 1113 s wall, 1087 s
CPU, peak 2.918e9 B (`MallocLargeCache=0`). R1: the Omega = 0 root 1.6615020570817 + 8.2010807761e-4 i is 1.1e-11
from lane 3's 1.6615020571 + 8.2010808e-4 i (<= 1e-10): PASS (with the byte-identical 201 x 6 CI row, ruling 4).

| axis | Omega_e (code) | Omega_e/Omega_K | T/abs(W) | m = +2 (retrograde) | margin | m = -2 (prograde) | margin |
|---|---:|---:|---:|---|---:|---|---:|
| 1 | 0 | 0 | 0 | 1.6615020571 + 8.2010808e-4 i | 0.3075 | (same root) | 0.3075 |
| 0.998 | 0.07393804 | 0.0541 | 4.32e-4 | 1.5588593339 + 5.7773619e-4 i | 0.2992 | 1.7587754957 + 1.12864026e-3 i | 0.3170 |
| 0.995 | 0.11983907 | 0.0879 | 1.14e-3 | 1.4927310241 + 4.5666416e-4 i | 0.2946 | 1.8168241275 + 1.35861671e-3 i | 0.3236 |
| 0.99 | 0.17059133 | 0.1256 | 2.31e-3 | 1.4172829050 + 3.4566968e-4 i | 0.2899 | 1.8787915008 + 1.65102618e-3 i | 0.3316 |
| 0.98 | 0.24193137 | 0.1794 | 4.67e-3 | 1.3069552997 + 2.2488045e-4 i | 0.2841 | 1.9619243453 + 2.13698795e-3 i | 0.3442 |
| 0.96 | 0.34192541 | 0.2566 | 9.43e-3 | 1.1433556259 + 1.1175878e-4 i | 0.2773 | 2.0703598931 + 2.98534395e-3 i | 0.3655 |

Measured Omega_e/Omega_K at the five steps: 0.054, 0.088, 0.126, 0.179, 0.257 (read-only estimate 0.05-0.23).
Admission: the real projection of every root was admitted with the root's margin (4 digits); no step enters the
excluded band (no refusal). Every root: reduced residual <= 1.4e-14, band residual <= 1.1e-12, rcond 5.81e-7 to
6.20e-7, isolation |mu2/mu1| 1.9e10 to 5.4e11, 2-4 Muller iterations from the predictor; interior Delta p/H 0.133-0.191.
P-b: the complex overlap was not needed (no Muller failure, no isolation below 10, no step halving).

Directions (six points each, monotone): Re omega of m = +2 falls 1.6615 -> 1.1434 (toward zero frequency, the neutral
solver's side) and Im falls 8.20e-4 -> 1.12e-4; m = -2 rises to 2.0704 and Im to 2.99e-3. d ln Im/d ln Re from
Omega = 0 to axis 0.96: 5.33 (m = +2), 5.87 (m = -2), report only. Re(omega(+2) - omega(-2))/Omega_e = -2.7038,
-2.7044, -2.7053, -2.7073, -2.7111: linear in Omega_e with a 0.27 % change over the range.

## R5 (once, the five steps) [M]

| Omega_e | Re(E - omega0) | Re(omega(+2) - omega(-2)) | Im(E - omega0) | Im(omega(+2) - omega(-2)) |
|---:|---:|---:|---:|---:|
| 0.07393804 | -2.684642e-3 | -0.1999162 | 3.308e-5 | -5.509e-4 |
| 0.11983907 | -6.724481e-3 | -0.3240931 | 8.753e-5 | -9.020e-4 |
| 0.17059133 | -1.346485e-2 | -0.4615086 | 1.782e-4 | -1.305e-3 |
| 0.24193137 | -2.706223e-2 | -0.6549690 | 3.608e-4 | -1.912e-3 |
| 0.34192541 | -5.464430e-2 | -0.9270043 | 7.284e-4 | -2.874e-3 |

E = (omega(+2) + omega(-2))/2, omega0 the Omega = 0 root. Least-squares log-log exponents (cheb degree 1): mean shift
1.9685 (bar 2 +- 0.4: PASS), difference 1.0017 (bar 1 +- 0.2: PASS).

## R3 (once) — MISS, then the three discriminators (ruling 1) [M]

E extrapolated in Omega_e^2 through the three smallest steps: 1.6612901298 + 8.1982637e-4 i, relative distance to
lane 3's 401 x 8 root 1.276e-4 > 1.0e-4 (28 % over): **MISS**. Per-branch quadratic in Omega_e: m = +2 1.6611695668 +
8.1407750e-4 i (2.00e-4), m = -2 1.6612665403 + 8.2706073e-4 i (1.42e-4). E/Omega_e^2 at the five steps -0.491,
-0.468, -0.463, -0.462, -0.467: E carries a constant offset of about -2.1e-4 (absolute) as Omega_e -> 0.
(a) Route switch: the same extrapolation of the rotating backgrounds' M and areal R gives M = 6.5381879e-2 and R =
    3.2606142e-1 against the spherical background's 6.5360735e-2 and 3.2602882e-1: +3.24e-4 and +1.00e-4 relative.
    M(axis 0.99) - M(spherical) is 2.5040e-4 at 201 and 2.5008e-4 at 401 (code units): the offset does not shrink
    with SDIV (MDIV 21 throughout). The background is discontinuous at Omega = 0 by more than the R3 bar.
(b) Truncation: the per-branch extrapolants are farther (2.0e-4, 1.4e-4) and on the same side; the even part removes
    the odd terms but keeps the common offset. Truncation in Omega is not the cause.
(c) Added (once, `limitcell`, 401 x 8 spherical): the surface rule's jump at Omega -> 0+ (every ray leaves the aligned
    node for t -> 1 below it, emulated by dropping node k and weighting (1/2, sigma+3/2) at (k-2, k-1)) moves the root
    by -4.7e-6 (Re) and -3.1e-8 (Im) relative: 3.6 % of the gap. 177 s, 2.91 GB.
Reading: the offset is the equilibrium's Omega -> 0 discontinuity (r_ratio = 1 takes `impose_rigid_rotation`,
otherwise `update_alpha_potential`, rotation_solver_mod.f90:106-110; or the rotating route's fixed angular resolution
MDIV = 21), not the QNM solver or its surface rule. Which of the two background causes: UNVERIFIED.

## R6 and the trial check (report) [M]

- n_mu 10 vs 8 (401, axis 0.96, m = +2, once): 1.1433550974 + 1.11749071e-4 i; Re -4.6e-7 relative, Im -8.7e-5 of
  Im. Largest job: 188 s, peak 4.536e9 B = 4.22 GiB (lane 2 formula 4.48e9 B), under the 6 GiB cap by 30 %.
- Trials: the registered trigger fired (coefficient ratio 0.041 at 401, 1.14 at 201 x 8 for the same model; 0.355 at
  201 x 8 axis 0.99). (8,2) vs (8,1) at 201 x 8, axis 0.96: Re -1.2e-7 relative, Im +2.6e-6 of Im: trial space
  converged at the largest step. The coefficient ratio does not measure trial adequacy (near-dependent monomials).
  52 s and 57 s, 1.46 and 1.47 GB.
- Outgoing device at J != 0 (no bar): from Omega = 0 to axis 0.96 the Lorenz ratio rises 6.24e-4 -> 7.15e-4 (m = +2)
  and 7.96e-4 (m = -2); TT ratio flat at 0.732-0.735; rcond flat; n_mu 10 moves the 0.96 root by 4.6e-7. Nothing here
  indicates an outgoing-condition defect at these J; these are not a test of it.

## R7 and the CI row (once) [M]

`rotating_ci` (201 x 6, axis 0.99, 25 checks): m = +2 from the measured 201 x 6 Omega = 0 root converged in 5
iterations to 1.4167773414 + 3.4579449e-4 i; margin 0.290, real projection admitted; gaps to the 401 x 8 root 3.57e-4
(Re) and 3.61e-4 (Im), bars pinned at twice: 7.2e-4, 7.3e-4. R7: real omega = -1.9 Omega_e (m = +2) refused (status 6,
NaN value, NaN real-projection margin) and lambda = 0 refused (status 6): PASS. 37.6 s, 0.83 GB. CTest row
`test_potential_qnm_rotating` (TIMEOUT 240, RUN_SERIAL, `MallocLargeCache=0`), TESTING row added (85b323c).

## Merge and landing run [M]

`dev` moved to 01b6586 (stage 3b: `displacement_qnm_mod`, `axisymmetric_fluid_rows_mod`, `axisymmetric_neutral_mod`,
`radial_qnm_mod`, build lists). None is imported by `potential_qnm_mod` or `test_potential_qnm` (their imports are
unchanged since 0f1463d), so R8 stands; merged anyway for the shared build lists (32a312f; conflicts in
tests/CMakeLists.txt and docs/TESTING.md, both rows kept, assertion total 828 -> 853). Incremental build 10 s, 0.29 GB.
Landing, once, under /tmp/GRASS-suite.lock.d: `ctest --test-dir build-qnm4 -R '^(test_potential_qnm|`
`test_potential_qnm_rotating|test_qnm_tensor_grid)$'` (fixtures pulled in): `100% tests passed, 0 tests failed out
of 5`, 97.7 s, 0.83 GB.

## STOP — two registered conditions (ruling-independent work finished)

1. R2: observed order 0.86 at fixed axis ratio (registered: order <= 1.5 is a STOP).
   Candidates: (A) the cut-cell surface rule on rotating rays; (B) the equilibrium's map axis ratio -> Omega_e.
   Discriminating observation (run): roots at the 401 Omega_e. Omega_e at fixed axis ratio converges at order 1.0
   (ratio 2.015) and its drift times d omega/d Omega_e = -1.49 exceeds the whole root change (134 %, 127 %); at matched
   Omega_e the root converges at order 1.55 with a 201 -> 401 change of 1.19e-4, the nonrotating size (1.27e-4), and
   the background mass at matched Omega_e converges at order ~1.65. R1b (rule second order against the reference at
   t = 1/2) and the limit-cell jump (4.7e-6) also clear (A). Attribution: (B).
   Proposed ruling: R2 is measured at fixed (e_c, Omega_e): 201 -> 401 change 1.19e-4 <= 5e-4 PASS, order 1.55
   (marginal pass, 3 % above 1.5). The first-order Omega_e(axis ratio) of the equilibrium solver goes to the owner as an
   adjacent finding (spin_updates_mod.f90:39-46, :112-117; cause UNVERIFIED); not changed here.
2. R3: E(Omega -> 0) is 1.276e-4 from the Omega = 0 root (bar 1.0e-4).
   Candidates: (A) the surface rule's jump at Omega -> 0+; (B) the background's Omega -> 0 discontinuity (route switch
   at r_ratio = 1, rotation_solver_mod.f90:106-110, or MDIV = 21 in the rotating route); (C) Omega-truncation.
   Discriminating observations (run): (A) measured -4.7e-6 (3.6 % of the gap); (C) excluded (per-branch extrapolants
   farther, same side); (B) the rotating backgrounds' M extrapolates 3.24e-4 above the spherical one, independent of
   SDIV between 201 and 401. Attribution: (B).
   Proposed ruling: accept R3 as a background-limited miss (QNM continuity holds to the 4.7e-6 rule jump; the
   remaining offset is the equilibrium's). Optional discriminator inside (B), not run: the three smallest equilibria and
   the spherical one at MDIV = 41 (equilibrium only; splits route switch from angular resolution), only if the owner
   wants the equilibrium offset attributed.

## Functions added (search run, nearest existing body)

- `surface_cell_weights` (potential_qnm_mod.f90): search `rg -n -i "density_response_weight|surface_weight|`
  `source_weight|cut.cell|dual.cell" src`; nearest: static-tide aligned weight (stationary_f_mode_mod.f90:471-473 via
  stationary_metric_mod.f90:443) and lane 3's copy (aligned-only, now its exact special case). One component
  `density_weight` in `potential_qnm_setup`; `grid_point`'s alignment test replaced by it.
- Test procedures (test_potential_qnm.f90): `equilibrium` (nearest: the re-solve loop physical_f_mode_driver.f90:57-69),
  `last_fluid`, `surface_cells`, `cut_cell_check`, `cut_cell_roots`, `limit_cell` (pattern of lane 3's `surface_node`),
  `extrapolate`, `fitted_slope` (both call `cheb_std_base`/`cheb_get_val_point`/`cheb_get_deriv_point`, precedent
  analysis_mod.f90:256-258, :275), `step_report`, `rotating_sequence`, `single_model`, `conjugate_symmetry` (pattern of
  `mirror`), `rotating_ci` (pattern of `refusals`). No new numerical body besides the cut-cell weights.

## Peaks [M]

Builds 0.29-0.30 GB (35-36 s); CI rows 0.83 GB; 201 x 8 1.46-1.47 GB; 301 x 8 2.19 GB; 401 x 8 2.92 GB (continuation
1113 s; limit cell 177 s); 401 x 10 4.536e9 B (largest, 188 s); landing 0.83 GB. No swap.

## UNVERIFIED and proposals

- Why the equilibrium's Omega_e(axis ratio) converges at first order, and whether its Omega -> 0 offset is the route
  switch or MDIV.
- The outgoing device at J != 0 (Lorenz ratio +15-27 % at axis 0.96, TT and rcond flat: no defect seen, not a test).
- R2's order 1.55 at matched Omega_e is a marginal pass; a 4th resolution was not run.
- PROPOSAL for the owner (not started): independent slow-rotation splitting by a Wolfram O(Omega) extension of the 1-D
  reference (polar l = 2 with axial l = 1, 3, frame dragging, outgoing matching); measured here: Re(omega(+2) -
  omega(-2)) = -2.704 Omega_e as Omega_e -> 0 (401 x 8).
- Literature values: none quoted.
