# Full-GR QNM lane 3 — IL potential solver and complex root driver; nonrotating l=2 f-mode (stage 3b) — 2026-11-16

Opus lane, brief `~/.celephais/briefs/brief_fullgr_qnm_lane3_opus_20261116.md`, scope
`records/qnm/fullgr_solver_plan_2.md` (P5-P8, row 3b) and `fullgr_solver_plan.md` (P1-P4) as amended by the owner
rulings of 2026-11-16 (w-modes out; zero frequency owned by the neutral solver) and the architecture review F6/C5.
Worktree /Users/horay/ptmp/GRASS.wt/qnm_lane3, detached. Start HEAD a413aeb (dev tip at acceptance; 1a5929a at the
read-only turn, the two differ only in records and wolfram). Labels: [M] measured here, [P] from code or
derivation, ASSUMPTION / UNVERIFIED as stated. Dispatcher acceptance rulings 1-6 are cited as "ruling n".

## Accepted design (first turn, rulings 1-6)

- Unknowns: ten helicity coefficients u = C/chi on nodes 2..n_s plus the q+p=0 centre unknown
  (`qnm_unknown_index`, qnm_tensor_grid_mod.f90:190); V = sum_j c_j psi_j on `make_trial_functions(|m|, j, k)`.
- Rows: centre, reduced rows minus 8 pi delta(T - g T/2) at nodes 2..n_s-1, sixth-difference outer row, and nt
  weak-form R30 rows <psi_i, R30>.
- Matter split (linear): stress[h, V=0] is the per-node matter block (helicity rows x unit jets of u), passed to
  `assemble_qnm_metric_band` as the optional `matter_block`; stress[0, psi_j]/chi is the j-th right-hand side.
- Schur on u: U = -(B+M_h)^-1 D by one real-2N `solve_band_system`, nt complex columns. Projection on the trials:
  S_ij = <psi_i, R30[psi_j, chi U_j]> on `surface_fitted_quadrature`; G_ij = <psi_i, psi_j>.
- Root scalar: mu_sel(omega), the smallest-modulus eigenvalue of (S, G) (zggev). Muller loop shared in
  `qnm_mode_mod` with a procedure dummy (ruling 5, `brent_core` precedent); start points omega0, omega0(1+-1e-3);
  stop |d omega|/|omega| <= 1e-10, at most 30 iterations.
- Start (reference never used): Newtonian Kelvin estimate from the GRASS M, R -> Cowling root (D = 0, M_h = 0;
  scan of |mu_sel| on real omega, then Muller) -> 9-point real scan of the full problem, 0.60..1.00 omega_C, at
  201 x 8 (extended once by 4 points if the minimum sits at an end) -> Muller; 401 starts from the 201 root.
- Classifier (ruling 1): C ratio 201 -> 401, interior Delta p/H, TT amplitude at the outer node; report only. Plan
  P5 step 2 (vector-resonance operator L1) DEFERRED; reopening: a root whose C ratio does not fall, whose interior
  Delta p/H or TT amplitude vanishes, or which lies within 1e-6 of a detected metric pole.
- Refusals (ruling 2): lambda = 0, non-finite omega, admission failure (device: Omega_e > 0 on the static fields,
  real omega with |s| < kappa at a fluid node), n_PT > 0, non-GR theory; Gamma > 2 is the existing `loadEos` stop
  (src/core/eos_mod.f90:116).
- Shared edits, additive optional only (ruling 4): `qnm_node_block` unit_jets/unit_gradient; `matter_block` on the
  assembler; `incoming_phase` on both (wrong variant only); public `outgoing_factor`; `zggev` interface.
- Trials (8,1); one (10,1) check at 201 x 8. n_mu = 8 for F1-F6; CI row 201 x 6 with `MallocLargeCache=0`.

## Plan (each step committed)

1. Base build `build-qnm3-base` at a413aeb (done: 31.9 s wall, 0.30 GB [M]).
2. Shared edits in qnm_tensor_grid_mod and lapack_interfaces_mod; lane build; F7 byte rows; commit.
3. `src/qnm/qnm_mode_mod.f90`; commit.
4. `src/qnm/potential/potential_qnm_mod.f90`; commit.
5. Test `tests/qnm/test_potential_qnm.f90` + `tests/qnm/potential_qnm.nml`, build lists, CTest row, TESTING row;
   CI run under `/usr/bin/time -l`; commit.
6. Ladder (argument modes of the same program, `MallocLargeCache=0`): 201 x 8 root and (10,1) check, 401 x 8 root
   (F1, F2), F3 at 201 x 8, F4 at 401 x 8, F6 at 401 x 8; 801 x 8 only if the 401 Re gap misses the bar or passes
   within 10 % of it, or the 201-401 change exceeds the Re bar (sole heavy job).
7. Record, landing run (rows once under /tmp/GRASS-suite.lock.d), end report.

Pre-registered branches: scan minimum at a window end -> extend once; Muller non-convergence at 401 from the 201
root -> one restart from the 201 root with 1e-2 offsets, then the F1 STOP procedure (two candidate causes, one
discriminating observation). Background allowance (ASSUMPTION, Newtonian scaling): expected relative shift
1/2 dM/M - 3/2 dR/R of GRASS (M, areal R) against the reference (M_code 0.06535976, R_code 0.32603380), its modulus
added to the Re bar; Im allowance 0 unless that shift exceeds 1e-3.

## Step 2 — shared edits and F7 byte rows (once)

Additive optional arguments only (ruling 4), `src/qnm/qnm_tensor_grid_mod.f90`: public `outgoing_factor` (chi
itself); `qnm_node_block(..., unit_jets, unit_gradient, incoming_phase)` copies `jets` and `metric_gradient` per unit
jet; `assemble_qnm_metric_band(..., matter_block, incoming_phase)` adds `matter_block(:,:,:,i,j)` to the node block
after `qnm_node_block` and before the jet map, and refuses a wrongly shaped block. `incoming_phase` (wrong variant
only) replaces lambda by -lambda in the phase alone (`phase_lambda`, equal to lambda otherwise).
`src/tool/lapack_interfaces_mod.f90`: `zggev` interface. No existing call changes: callers of the assembler
(test_qnm_tensor_grid.f90:126,152,154,175,198,226) and of the node block (qnm_tensor_grid_mod.f90 assembler,
test_qnm_tensor_grid.f90:551,565,568) pass no new argument.

F7 [M]: base `build-qnm3-base` (a413aeb) vs lane `build-qnm3` (same flags, Release, `-j 2`), disposable runner
(scratchpad `rows.sh`), serial under /tmp/GRASS-suite.lock.d, merged stdout+stderr and exit code, thread variables
as in the CTest rows. Rows: test_qnm_tensor_grid (reach), test_qnm_pointwise, physical_f_mode_relativistic (+ mode
file md5), test_m0_radial (sentinel for the `lapack_interfaces_mod` recompilation), and the EOS-table fixture.

| Row | Raw-differing lines | Masked |
|---|---:|---|
| test_qnm_tensor_grid (86 passed), test_qnm_pointwise (183 passed) | 0, 0 | identical |
| physical_f_mode_relativistic; mode md5 566cb19de75ae99c53e3b31e39a0071a both | 0 | identical |
| test_m0_radial (22 passed) | 1 (`cpu s per R_d` 2.80 vs 2.99) | identical |
| EOS table fixture | 0 | identical |

Exit codes 0 both. Builds [M]: base 31.9 s wall, 0.30 GB; lane 33.3 s, 0.29 GB. Rows: 41.9 / 41.7 s, 0.80 GB.

## Steps 3-5 — modules and test as built

`src/qnm/qnm_mode_mod.f90` (shared, ruling 5): `smallest_qnm_eigenvalue` (zggev; eigenvector scaled to a unit
largest component; isolation |mu_2|/|mu_1|), `muller_qnm_step` (pure), `muller_qnm_root` (procedure dummy with an
explicit interface block, `brent_core` precedent; optional stop at the rounding floor), `helicity_field_jets` (jets of
the ten u_k on the grid from a solution vector), `metric_jets_from_units`, `classify_qnm_root` (Lorenz and TT ratios).
`src/qnm/potential/potential_qnm_mod.f90`: `prepare_potential_qnm` (omega-independent: grid, grid fluid state, trial
jets, surface-fitted quadrature, Gram), `evaluate_potential_qnm` (admission sweep, matter block and right-hand sides,
assembly, band solve, R30 projection, pencil; optional diagnostics), `solve_potential_qnm` (Muller with an internal
procedure, diagnostics at the root). `tests/qnm/test_potential_qnm.f90` + `potential_qnm.nml`: CI mode and the ladder
modes root, mirror, variants, damping, surface (arguments SDIV, n_mu, j_max, seed).

## Step 6 — measurements [M]

Background (GRASS, tailed `neutral_N1_K100` table, e_c = 2.0e15, MDIV 21): M, areal R (code) = 0.0653578, 0.3260084 at
201 (dM/M -3.0e-5, dR/R -7.8e-5 against the reference; expected shift 1/2 dM/M - 3/2 dR/R = 1.0e-4) and 0.0653607,
0.3260288 at 401 (+1.5e-5, -1.5e-5; expected shift 3.0e-5). r_e = 0.2565 (code). Surface at s = 0.5 on every ray.

Start (no reference used): Kelvin sqrt(0.8 M/R^3) = 1.2284; Cowling root 1.88339 (real to 1e-16, 3 Muller
iterations from the first dip of a 31-point scan on [0.5, 2] Kelvin); full scan 0.60..1.00 omega_C, minimum at 1.6951
(|mu| 0.44; 1.6009 gives 0.51), Muller from it.

| Run (trials) | omega | Re gap | Im gap | iterations | rcond | Lorenz ratio | Delta p/H | TT | peak, wall |
|---|---|---:|---:|---:|---:|---:|---:|---:|---|
| 201 x 6 (8,1), CI | 1.65077723024 + 1.01021893e-3 i | 6.42e-3 | 0.233 | 4 | 2.93e-6 | 1.39e-2 | 0.145 | 0.761 | 0.83 GB, 56 s |
| 201 x 8 (8,1) | 1.65077723016 + 1.01021894e-3 i | 6.42e-3 | 0.233 | 4 | 2.42e-6 | 1.40e-2 | 0.145 | 0.766 | 1.47 GB, 110 s |
| 201 x 8 (10,1) | 1.65076846070 + 1.00944013e-3 i | 6.43e-3 | 0.232 | 9 | 2.42e-6 | 1.39e-2 | 0.364 | 0.766 | 1.47 GB, 105 s |
| 401 x 8 (8,1) | 1.65603106756 + 9.14623919e-4 i | 3.26e-3 | 0.116 | 3 | 5.82e-7 | 7.04e-3 | 0.146 | 0.749 | 2.92 GB, 132 s |

Gaps: |Re d omega|/|omega_ref| and |Im d omega|/|Im omega_ref| against 1.66144677455 + 8.1934163e-4 i. Reduced
residual 2.5e-14 to 1.5e-13, band residual <= 9.3e-13, isolation 1.1e7 to 2.3e10, admission margin 0.309 (201) and
0.3085 (401) = 1/max|s| (kappa = 0). rcond at omega(1 +- 1e-3) equals the root's to 4 digits (no metric pole).
Angular: n_mu 6 vs 8 agree to 5e-11. Trials: (10,1) moves Re by 5.3e-6 and Im by 7.7e-4 relative (below 0.1 x the
F1 bars), so (8,1) is kept; |c| of the l = 4 trials <= 1.3e-5.

**F1 Re bar missed at 401 (3.26e-3 > 1.03e-3); first-order convergence.** 201 -> 401 gap ratios 1.97 (Re) and 2.00
(Im); the Lorenz ratio falls by 1.98. Richardson at order 1, 2 omega_401 - omega_201 = 1.661285 + 8.190e-4 i: Re
9.8e-5 and Im 4e-4 relative from the reference.

## Use by the m = 0 displacement closure (from the code as landed; text only, not implemented or tested)

(a) Called unchanged. Grid and layout: `prepare_qnm_grid`, `helicity_powers` (m = 0 gives three centre unknowns,
tt, zz, C0; flat gates at m = 0 by lane 2), `qnm_unknown_index` (qnm_tensor_grid_mod.f90:31, :49, :210). Rows:
`evaluate_qnm_metric_rows` (any m, qnm_metric_rows_mod.f90:20). Outgoing device: `outgoing_phase`, `outgoing_factor`
(:134, :154). Unit jets and grad h per unit jet: `qnm_node_block(..., unit_jets, unit_gradient)` (:164). Assembly
with the closure's own block: `assemble_qnm_metric_band(..., matter_block)` (:227; block layout (helicity row,
coefficient, unit jet, i, j), divided by chi like the rows). Band solve with its own columns: `solve_band_system`
(perturbation_grid_mod.f90:210). Root and pencil: `smallest_qnm_eigenvalue` (qnm_mode_mod.f90:23; real Gram),
`muller_qnm_root` with its own callback (:89; omega in, complex value out, status). Fields and diagnostics:
`helicity_field_jets`, `metric_jets_from_units`, `classify_qnm_root` (:153, :183, :200).
(b) Supplied by that closure. Its matter block (the h part of its stress per unit jet at fluid nodes, the analogue
of potential_qnm_mod.f90:205); its right-hand-side columns (the displacement-trial part of the stress divided by chi,
the analogue of :214); its projection rows and Gram on its trial space (the analogue of the R30 weak form); its
setup/driver, including the zero-frequency refusal (the analogue of :159).
(c) Possible blockers. Ten-helicity layout: none found (m enters only through q = |m - s| and i m). Trials:
`make_trial_functions` refuses m = 0 without `polar` (trial_functions_mod.f90:28-34, NEUTRAL_M0_DEFERRED) and m = 1
(:36), and builds only l - m even (:51); the m = 0 closure must use the displacement trials (`polar` present, :28,
:71), which are even-parity only, so no odd (axial) m = 0 sector. Outgoing device: weakly damped only (owner ruling;
lane 2 G-INC and F6 below): an unstable radial mode (purely imaginary omega, real lambda) with |lambda| r_e = O(1)
lies where the device stops rejecting the other branch. Surface: if that closure's density source jumps at the N = 1
surface as the IL one does, it inherits the surface-node finding below (the treatment ruled for this lane would sit in
the closure, not in the shared assembler).

F3 [M] (201 x 8, (8,1), same three starting points, tolerance 1e-12 with the rounding-floor stop): m = +2
1.6507772302183 + 1.0102189356e-3 i (6 iterations, last step 6.4e-13, spread 1.0e-12); m = -2 1.6507772302211 +
1.0102189403e-3 i (8 iterations, last step 1.7e-12, spread 3.1e-12). |omega(-2) - omega(+2)|/|omega| = 3.35e-12
<= 1e-10: PASS. 1.47 GB, 116 s.

801 x 8 [M] (pre-registered: the 401 Re gap missed the bar; sole heavy job, `MallocLargeCache=0`): background M, R =
0.0653615, 0.3260339 (expected shift 1.2e-5); omega = 1.65871421389 + 8.66937710e-4 i, 3 iterations from the 401
root; Re gap 1.64e-3 (bar 1.01e-3: MISS), Im gap 0.058 (bar 0.1: pass); reduced residual 7.5e-15, band 3.3e-12,
rcond 1.50e-7, Lorenz ratio 3.53e-3, Delta p/H 0.146, TT 0.741, margin 0.308. Peak 5.824e9 B (5.42 GiB, 9.7 % under
the 6 GiB cap: marginal), 317 s wall, 311 s CPU.

| Quantity | 201 | 401 | 801 | ratios |
|---|---:|---:|---:|---|
| Re gap | 6.42e-3 | 3.26e-3 | 1.64e-3 | 1.97, 1.98 |
| Im gap | 0.233 | 0.116 | 0.0581 | 2.00, 2.00 |
| Lorenz ratio | 1.40e-2 | 7.04e-3 | 3.53e-3 | 1.98, 1.99 |

Monotone first order over three points in all three. Richardson at order 1 from 401/801: 1.6613974 + 8.1925e-4 i,
Re 3.0e-5 and Im 1.1e-4 relative from the reference (from 201/401: 9.8e-5, 4e-4), so the remainder after the first
order falls about x3.3 per doubling.

F4 [M] (401 x 8, from the 401 root): incoming phase converges to 1.65603106755 - 9.1462392e-4 i, the time-reversed
root (Re equal to 1e-11, Im sign flipped to 1e-9): Im gap 2.12 = 21 x the bar, FAILS to reproduce: PASS. Matter
off (Cowling): 1.88316042 (Im 4e-16), Re gap 0.133 = 133 x the bar: PASS. 2.92 GB, 80 s.

## STOP — F1 Re bar missed at 401 (and 801) after the 201/401 comparison

Candidate causes and the discriminating observation (run once, test-side only, `surface` mode, 201 x 6):
- A. Surface node: on every ray the outermost fluid grid node sits on the surface (s = 0.5 SMAX = 0.5 - 5e-10;
  e+p = 1.6e-9) but carries the full interior N = 1 density response (e+p)/c_s^2 = 3.09: the right-hand side
  delta rho = (H/c_s^2) V jumps there and that node takes the one-sided interior value, an O(h) error of the source.
  Code: the fluid flag `potential_qnm_mod.f90:84` (grid fluid state, pattern of stationary_f_mode_mod.f90:125-131)
  feeding the V columns at :214-217; the matter block at that node is ~ (e+p) and negligible.
- B. Outer extrapolation row / outgoing device (an O(h) error in the far field). Its residual converges at order
  6 (lane 2: 4.7e-10, 6.7e-12, 9.9e-14), and the Re error (6e-3) is 10 x larger than any radiative scale
  (Im/Re = 5e-4); F6 measures the outer-node sensitivity directly.
- C. Background discretization: GRASS M, R within 3e-5 of the analytic star; the allowance (1.0e-4, 3.0e-5,
  1.2e-5) is 30-130 x below the gaps. Not the cause.
Observation: removing the surface node from the matter rows moves the 201 x 6 root from 1.65077723 + 1.01022e-3 i
(Re gap -6.42e-3, Im +23 %) to 1.67265164 + 6.3060e-4 i (Re +6.74e-3, Im -23 %): the two bracket the reference
symmetrically; their mean 1.6617144 + 8.2040e-4 i is 1.6e-4 (Re) and 1.3e-3 (Im) from it. Cause A accounts for the
first-order error; B is not needed to explain it (F6 below quantifies it).
Proposed ruling: weight 1/2 on the matter rows (right-hand side and matter block) at a grid node lying on the
surface (the mean of the one-sided limits of the discontinuous density response), detected when the node's
background enthalpy margin vanishes to rounding; this is every node at s = 0.5 SMAX of a nonrotating GRASS star and
the CI/F1 target. Then re-run F1 (201, 401 at n_mu 8) and the CI row and re-pin the CI bars; F3, F4, F6 verdicts do
not depend on it and are not re-run. Rotating backgrounds (surface between nodes off the equator) need a sub-cell
rule (dual-cell volume fraction along each ray, surface position from `surface_fitted_quadrature`): deferred to
stage 4, reopening on its first rotating order check. Alternative ruling: accept first order and compare the
Richardson value (401/801 above) with the reference. Adjacent, not fixed: the neutral SF solver collocates its
density response the same way (stationary_f_mode_mod.f90:125-131).

F6 [M] (report only; 401 x 8, Re omega = 1.656031, metric band B + M_h):

| Im omega r_e | rcond | |mu_sel| | |mu_2|/|mu_1| |
|---:|---:|---:|---:|
| 1e-3 | 5.81e-7 | 3.0e-2 | 302 |
| 1e-2 | 5.66e-7 | 0.382 | 23.7 |
| 1e-1 | 7.51e-8 | 3.82 | 2.56 |
| 1 | 7.30e-11 | 22.0 | 1.06 |

rcond is flat up to Im omega r_e = 1e-2, falls 8x by 1e-1 and 8000x by 1 (lane 2 flat 201 x 4: 9.5e-17 at 1); the
smallest eigenvalue loses its isolation (ratio -> 1) at Im omega r_e = O(1). The f-mode sits at Im omega r_e = 2.3e-4.
Outer node one inward (grid ending at s_gp(SDIV-1), extrapolation row there): the 401 root moves by 3.1e-10 (Re)
and 5.3e-10 (Im) relative, so cause B of the STOP is excluded quantitatively. 2.92 GB, 190 s.

CI row [M]: `ctest -R test_potential_qnm` (with its two fixtures), 12 checks passed, 50.8 s, 0.83 GB. Bars pinned by
the accepted rule at twice the measured 201 x 6 gaps (Re 1.3e-2, Im 0.47; F1 bars stay in the ladder modes);
re-pinned if the STOP ruling changes the surface treatment.

Reference re-read before the comparison (dev f82fdbb): R3 independent unfactored real-radius route PASS and R4
incoming condition PASS (fullgr_reference1d_4.md:37-50, :74-90); canonical root unchanged, 1.661446775 +
8.193416327e-4 i (:100). Its R4 conjugate-root finding agrees with F4 here.

## Status at the STOP, functions added, unverified

Gates: F1 Re MISS (STOP above; Im passes at 801 only), F2 PASS (401: reduced 8.6e-15, band 9.3e-13; Lorenz ratio
falls 1.40e-2 -> 7.04e-3 -> 3.53e-3; admission margin 0.3085), F3 PASS (3.4e-12), F4 PASS (both), F5 PASS (six
refusals, statuses 6, 1, 1, 6, 1, 1), F6 reported, F7 PASS. Pending the ruling: the fix (if ruled), F1 re-run, CI
re-pin, landing run. Peaks: 0.83 GB (201 x 6), 1.47 GB (201 x 8), 2.92 GB (401 x 8), 5.42 GiB (801 x 8).
Functions added (searches `rg -i 'muller|secant' src`, `rg -i 'kelvin|cowling' src tests`, complex LAPACK in
`lapack_interfaces_mod`, call sites of the shared bodies): `outgoing_factor` (nearest `outgoing_phase`, log-derivative
jets only); `smallest_qnm_eigenvalue` (`real_generalized_eigenpairs` f_mode_continuation_mod.f90:148, real, drops
complex pairs); `muller_qnm_step`, `muller_qnm_root` (`brent_core`, real bracketing); `helicity_field_jets`
(`field_jets` called per coefficient); `metric_jets_from_units` (contraction, no body); `classify_qnm_root` (none);
`prepare_potential_qnm`, `evaluate_potential_qnm`, `solve_potential_qnm` (`solve_stationary_f_mode`,
`solve_stationary_metric`, `project_stationary_trials`: real SF basis); grid fluid state inline (sixth copy of the EOS
lines, review F7 cosmetic). Plan P5 step 2 deferred (ruling 1).
UNVERIFIED: second-order convergence after the proposed half weight (predicted from the bracket mean only); rotating
surfaces; Makefile route not built; wall times on another machine or BLAS.

Continuation after the STOP ruling: [fullgr_qnm_lane3_2.md](fullgr_qnm_lane3_2.md).
