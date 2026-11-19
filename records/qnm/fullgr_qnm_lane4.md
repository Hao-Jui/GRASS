# Full-GR QNM lane 4 — slow rotation, m = +-2 f-mode branches (stage 4) — 2026-11-16

Opus lane, brief `~/.celephais/briefs/brief_fullgr_qnm_lane4_opus_20261116.md`; plan `records/qnm/fullgr_solver_plan_2.md`
(stage 4, P6, P8) as amended by HANDOFF 2026-11-16 (no w-modes; zero frequency owned by the neutral solver). Worktree
/Users/horay/ptmp/GRASS.wt/qnm_lane4, detached. Start HEAD 6ed06bf at the read-only turn; `dev` moved to 0f1463d
before any edit (5dc3b80 adds a `loadEos` stdout line, `src/core/eos_mod.f90`), so the lane was re-based there before
the base build: base = 0f1463d. Labels: [M] measured here, [P] from code or derivation, ASSUMPTION / UNVERIFIED.
Dispatcher acceptance rulings 1-6 are cited as "ruling n".

## Accepted design (read-only turn, rulings 1-6)

- Equilibria: the test's nonrotating route (test_potential_qnm.f90:51-63: uniform rotation, SHOOT_2D + FIX2 'neutral'
  so `rotation_solver` converges to `neutral_equilibrium_tol` 1e-12, rotation_solver_mod.f90:48-50), then
  `r_ratio = 1 - eps` and `rotation_solver` warm-started from the previous fields; Omega_e follows from the axis ratio
  (spin_updates_mod.f90:112-117, uniform :126-127). eps = 2e-3, 5e-3, 1e-2, 2e-2, 4e-2 (|1 - r_ratio| < 1e-3 is the
  solver's spherical switch, spin_updates_mod.f90:99, :107-110). Omega_e/Omega_K printed (Kepler, analysis_mod.f90:141).
- Branches: m = +2 and m = -2, both with Re omega > 0, from the 401 x 8 Omega = 0 root. With exp(i(omega t + m phi))
  and s = u^t (omega + m Omega) (potential_closure_mod.f90:13-14, :58), m = +2 is retrograde (pattern speed -omega/2)
  and must move toward zero frequency; m = -2 is prograde. Muller from a quadratic predictor in Omega_e of the last
  three roots (cheb_mod fit). Complex overlap (P-b) only if Muller fails or |mu2/mu1| < 10 after one step halving.
- Sector and trials: even reflection sector (helicity_powers sector +1: polar l-m even and axial l-m odd, so the
  O(Omega) polar l <-> axial l+-1 coupling stays inside); V even; trials (8,1), l = 2, 4; (8,2) once only if
  max|c(l=4)|/max|c(l=2)| > 1e-2 at the largest step.
- Admission: margin per root (min over grid and quadrature fluid nodes); each step also evaluates the real projection
  omega -> Re omega; a refused projection refuses the step and stops the branch.
- Surface rule (ruling 6): two-node cut cell, next section.

## Surface rule (P-a) [P]

On each ray j: k = last fluid grid node (fluid contiguous from i = 2, else refused), s_* = x(n_s+1, j), the per-ray
surface of `surface_fitted_quadrature` already held in the setup (perturbation_grid_mod.f90:55-59), h = s(k+1)-s(k),
t = (s_* - s(k))/h, sigma = `surface_weight` (default 1/2, the static-tide aligned weight). Weights on the density
response (e+p)/c_s^2 at grid nodes, everything else 1:
- |s_* - s(k)| < 1e-4 (s(2)-s(1)) (the static-tide tolerance): w(k) = sigma exactly, w(k-1) = 1 (lane 3 unchanged).
- 0 < t < 1: w(k) = sigma + t + t^2/2, w(k-1) = 1 - t^2/2; t outside [0, 1) is refused.

What the weights integrate: the density perturbation delta rho = ((e+p)/c_s^2) V of the metric source (8 pi
delta(T - g T/2), `trace_reversed_stress` via `evaluate_potential_closure`), collocated at the grid nodes of one ray
(fixed mu_j), against ds, the uniform compactified radial coordinate of the finite differences. The collocated band
operator integrates a node source like a trapezoid sum h sum_i w_i f_i (lane 3's bracket: full and zero weight at the
aligned node bracket the reference symmetrically, fullgr_qnm_lane3.md:181-184). The rule is that trapezoid's end weight
sigma at s(k) plus the exact integral over [s(k), s_*] of the source extrapolated linearly from s(k-1), s(k):
int = h (t f_k + (t^2/2)(f_k - f_{k-1})). At t -> 1 the weights differ from the aligned rule at s(k+1) by
-(1, -2, 1)/2 on (k-1, k, k+1): zero sum and zero first moment, so a surface crossing a node moves the root at O(h^3);
the one-node weight sigma + t would leave an O(h^2) first-moment step, and at Omega -> 0+ every ray leaves the s = 0.5
node at once (no equatorial Gauss ray). Sharing: the static tide (`density_response_weight` on delta rho in
`stationary_response`, stationary_metric_mod.f90:443) and the m >= 2 neutral solver (delta rho collocated at full weight
at the aligned node, stationary_f_mode_mod.f90:125-131) collocate the same quantity against the same measure; either could
call the rule if it moved to perturbation_grid_mod. Neither path is changed here.

Code: `surface_cell_weights` (potential_qnm_mod.f90, public for the test check), filled per ray into
`setup%density_weight` in `prepare_potential_qnm`; `grid_point` multiplies `density_response` by it (weight 1 and the
aligned sigma give the same products as before: Omega = 0 is bitwise unchanged, R1, R8). Only the right-hand side is
affected (the matter block is built with V = 0). Search run: `rg -n -i "density_response_weight|surface_weight|source_
weight|cut.cell|dual.cell" src` -> only the static-tide aligned weight and lane 3's copy (both aligned-only);
analysis_mod.f90:236-277 adds the surface as an integration node (integrals, not a collocated source).

## Step 1 — surface rule, R8 byte rows (once) [M], commit fb6b4f6

Base `build-qnm4-base` (0f1463d, built before any edit; 35.1 s, 0.29 GB; it overlapped another session's base build
for its whole wall, a procedural slip, no effect on bytes) vs lane `build-qnm4` (35.9 s, 0.30 GB), Release, `-j 2`.
Disposable runner (scratchpad `rows.sh`), serial under /tmp/GRASS-suite.lock.d, CTest environment, merged
stdout+stderr and exit code. Reach: only `potential_qnm_mod` (sole consumer `test_potential_qnm`) and test files change.

| Row | Raw-differing lines | Masked (`cpu s`) |
|---|---:|---|
| test_potential_qnm CI (12 passed, both) | 2 (`PQNM_COST cpu s` 57.2 vs 52.9) | identical |
| test_qnm_tensor_grid (sentinel, 86 passed) | 0 | identical |
| physical_f_mode_relativistic (sentinel, lane only) | mode md5 566cb19de75ae99c53e3b31e39a0071a = stored | — |

Exit codes 0. CI row 53.3 s, 0.83 GB. So the aligned branch is byte-identical at 201 x 6 (R1, ruling 4).

## Step 2 — cut-cell check and R1b (once each) [M]

Exact check (`cutcell` and `rotating_ci` modes, `cut_cell_check`): linear source on a uniform grid (h = 0.1, k = 8),
trapezoid from s(1) plus the cut-cell weights, against its integral up to s_*: largest gap 2.1e-17 over t = 0, 1/4,
1/2, 3/4, 1-1e-6 and an aligned surface 5e-6 h off the node (weights exactly (1, 1/2)); t = 1-1e-6 minus the aligned
rule at k+1 on (k-1, k, k+1): (-0.4999990, 0.9999980, -0.5000000), sum and first moment 1e-6 = 1-t; refusals of a
surface 1e-3 h below s(k), at s(k+1), NaN, and k = last grid node: all refused.

R1b, 200 x 6 nonrotating (0.5 lies mid-cell, so every ray is cut at t = 1/2: weights (0.875003, 1.124992); s_* =
0.4999999716, last fluid node s = 0.4974874), seeded with the 201 x 6 root. Equilibrium at even SDIV ran cleanly
(dM/M -8.4e-5, dR/R -7.8e-5, allowance 7.5e-5):

| Variant | omega | Re gap | Im gap | Lorenz ratio | iterations |
|---|---|---:|---:|---:|---:|
| cut-cell rule | 1.6616317845 + 8.1953912e-4 i | 1.11e-4 | 2.41e-4 | 1.35e-3 | 2 |
| naive one-node (sigma at s(k), no cut term) | 1.6726088417 + 6.2923701e-4 i | 6.72e-3 | 0.232 | 1.40e-2 | 3 |

Bars: rule Re 1.11e-4 <= 5.75e-4 (5e-4 + allowance): PASS; naive 6.72e-3 >= 2e-3: misses as required, PASS. For scale
(not a bar): lane 3's aligned 201 x 6 gaps were 1.60e-4 (Re) and 3.50e-3 (Im). Reduced residual 1.8e-16, isolation
2.6e12, margin 0.307. 20 checks passed, 40.5 s, 0.83 GB.

## Step 3 — R4 and R2 at axis ratio 0.99, m = +2 [M]

R4 (201 x 8, Muller tolerance 1e-12 with the rounding-floor stop): m = +2 from the 201 x 8 Omega = 0 root converged in 8
iterations to 1.4167770033540 + 3.4579125186e-4 i; m = -2 from -conj of it to -1.4167770033509 + 3.4579125167e-4 i
(4 iterations). |omega(-2) + conj(omega(+2))|/|omega| = 2.2e-12 <= 1e-9: PASS (stagnation spreads 3.7e-12, 2.2e-12).
Identical classifier outputs on both. 118 s, 1.46 GB.

R2 as registered (fixed e_c and axis ratio 0.99, n_mu 8, trials (8,1)):

| SDIV | Omega_e | Re omega | Im omega | M (code) | areal R (code) | Lorenz ratio | peak, wall |
|---|---:|---:|---:|---:|---:|---:|---|
| 201 | 0.171038405 | 1.4167770034 | 3.4579125e-4 | 6.560819180e-2 | 3.274399412e-1 | 1.614e-3 | 1.46 GB, 118 s (R4 run) |
| 301 | 0.170739618 | 1.4171085472 | 3.4560499e-4 | 6.561013971e-2 | 3.274546112e-1 | 7.354e-4 | 2.19 GB, 79 s |
| 401 | 0.170591328 | 1.4172829050 | 3.4566968e-4 | 6.561081645e-2 | 3.274596648e-1 | 6.458e-4 | continuation |

201 -> 401 change of Re omega 3.57e-4 relative <= 5e-4: bar PASS. Observed order from the three resolutions (successive
changes 3.315e-4, 1.744e-4, ratio 1.90; h ratios 1.5, 1.33 give 2.00 at order 1 and 2.86 at order 2): 0.86.
**Registered STOP condition met (order <= 1.5).** M and areal R converge with ratios 2.88 and 2.90 (order ~2); Omega_e
at fixed axis ratio changes by -2.988e-4, -1.483e-4, ratio 2.015: order 1.0. With d Re omega/d Omega_e = -1.49 (401
sequence, axis 0.995 -> 0.99) that drift alone predicts +4.45e-4 and +2.21e-4, 134 % and 127 % of the observed changes.

Discriminating observation (once each, `single` mode): 201 and 301 at the axis ratio that reproduces the 401 Omega_e
(one secant step with dOmega/deps = 8.63 from the 401 sequence: 0.99005179, 0.99001718; residual Omega_e offsets
3.8e-7 and 1.9e-7, removed with the slope -1.49):

| SDIV | Omega_e | Re omega (at Omega_e = 0.170591328) | Im omega | M (code) | Lorenz ratio | peak, wall |
|---|---:|---:|---:|---:|---:|---|
| 201 | 0.170591708 | 1.4174514877 | 3.4667278e-4 | 6.560698135e-2 | 1.613e-3 | 1.46 GB, 41 s |
| 301 | 0.170591516 | 1.4173320833 | 3.4589670e-4 | 6.560973726e-2 | 7.353e-4 | 2.19 GB, 65 s |
| 401 | 0.170591328 | 1.4172829050 | 3.4566968e-4 | 6.561081645e-2 | 6.458e-4 | — |

At matched Omega_e: Re changes -1.194e-4, -4.92e-5 (ratio 2.43, observed order 1.55: 3 % above the 1.5 STOP line, a
marginal pass); 201 -> 401 change 1.19e-4 relative (the nonrotating 201 -> 401 change after lane 3's half weight was
1.27e-4). Im changes -7.8e-7, -2.3e-7 (ratio 3.4, order ~2.4). The background mass at matched Omega_e converges with
ratio 2.55 (order ~1.65), the same sub-second-order behaviour as Re omega. Node-level evidence: the cut cells differ
irregularly between resolutions (ray 8 t = 0.508 at 201, 0.262 at 301; PQNM_CELL lines), and R1b found the rule second
order against the reference at t = 1/2. Reading: the first order at fixed axis ratio comes from the equilibrium's map
axis ratio -> Omega_e (landed solver: pole values interpolated at s_p, spin_updates_mod.f90:39-46, Omega_e from the
pole-equator difference at :112-117; why it is first order is UNVERIFIED), not from the QNM surface rule. Stop handling
is at the end of this record.

Continuation: [fullgr_qnm_lane4_2.md](fullgr_qnm_lane4_2.md).
