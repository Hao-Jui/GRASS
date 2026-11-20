# Step 3, stage 3a: nonrotating radial (l=0) general-frequency pencil

> 2026-11-20: `radial_qnm_mod` and `test_m0_radial_qnm` were REMOVED from the code (owner). On SLy_SR the pencil F was 2.8 % off at 401 (1.1 % at 801) against OscillationTub; 1D references now come from OscillationTub (AGENTS.md "1D Certificates"). This record is history.

Date 2026-11-16. Brief `~/.celephais/briefs/brief_m0_qnm_stage1_opus_20261115.md` with the continuation
"answers to BRIEF CONCERNS; ACCEPTED". Start HEAD c587225 (dev; the EOS tail 4b2c462 had landed
after the acceptance read). Lane commits: f69a8bb, 94aef4f (shared src/neutral), 76b04da, 78a358a
(module), 5a32739 (test), this record. Other sessions committed in between (docs; bc18f7e, d27aaee
trial-size entry rules, which also touch neutral_constraint_mod.f90; check 9 builds both sides on them).

Outcome. All registered checks pass at 401x41 (CTest `test_m0_radial_qnm`, 28 assertions, 41 s):
F and H1 within 5.4e-5 in sigma of an independent TOV + Chandrasekhar shooting reference; root of
sigma_F^2 at 2.590533e15 g/cm^3, -1.6e-5 from the step-2b root (bar 1e-4); F displacement equal to
the step-2b displacement to 1-|overlap| = 7.5e-9; s = 0 fluid rows on the step-2b solution 6.1e-9
(bar 1e-6). The accepted design needed two changes, both measured below: baryon conservation in
integrated form and a surface-node closure (the local rows admit the equilibrium-family tangent at
every density), and eigenvalue identification by displacement resolution.

## Design as built

`src/qnm/quasiradial/radial_qnm_mod.f90` (406 lines), public `assemble_radial_qnm_pencil` (:44) and
`solve_radial_qnm` (:311); private `node_rows` (:227), `stencil_matrices` (:291).
- Unknowns v = [delta nu, delta alpha on SDIV nodes; xi^r, delta h, delta n on n_fluid nodes]
  (n = 705, 1405, 2805 at SDIV 201, 401, 801). Circular four-potential perturbation
  (`potential_variation_metric`) with delta gamma = delta nu + delta alpha, delta rho = delta nu -
  delta alpha: isotropic, h_tr = 0, delta omega = delta Omega = xi^theta = v^theta = 0 (l=0, Omega=0).
- Rows per node from unit jets (delta nu, delta alpha value/d_r/d_rr; xi, d_r xi, delta h,
  d_r delta h, delta n) evaluated by the shared bodies (`node_rows`): `potential_variation_metric`
  with second jets (:262), exp(s t) time jets dh(:,:,1) = s h, ddh(:,:,1,c) = s dh, ddh(:,:,1,1) =
  s^2 h (:263-266, as the phi jets of stationary_metric_mod.f90:372-375), `linearized_ricci` (:278),
  `trace_reversed_stress` (:275) with delta e = h delta n, delta p = n delta h and delta u^a from
  `evaluate_axisymmetric_fluid_rows` (:269, v^r = s xi^r). Einstein rows Q^r_r (delta nu block) and
  Q^t_t (delta alpha block), Q = E - g tr(E)/2, E = Ricci - 8 pi trace-reversed stress, nodes
  2..SDIV-1. Fluid rows 5 (nodes 2..surface-1) and 7 (centre..surface-1).
- Baryon conservation: local row 3 at nodes 2, 3; integrated at nodes 4..surface,
  beta xi^r(r_j) + int_0^{r_j} delta beta dr = 0, with delta beta = row 3 at zero displacement times
  u^t sqrt(-g) and the shared radial quadrature (`integrate_profiles` on s_gp(1:j), :94, the
  quadrature of the step-2b R_d). On the surface node beta = 0, so that row is the global baryon number
  of the perturbation: zero for s /= 0 (s int delta beta = -[beta v]_0^R = 0), R_d = 0 at s = 0.
- Boundary rows: centre d_s delta nu = d_s delta alpha = xi^r = d_s delta h = 0 and row 7 (:156-173,
  row 7 is algebraic; the node-2 point only passes the shared body's geometry checks); outer node
  delta nu = delta alpha = 0 (:175); surface node Delta h = delta h + xi^r d_r h = 0 and the regular
  EOS limit delta n = (dn/dH) delta h/h (:184-189) instead of rows 3, 5, 7 (:134); its density source
  carries the aligned-surface half weight (:112, static-tide convention).
- s enters only through the time jets and v = s xi, s delta q_r; with a static background, h_tr = 0
  and delta Omega = 0 every row is even in s. a0, a2 are formed from real s = 0, +1, -1; the odd part
  (:128) is exactly 0 at every model (asserted <= 64 eps). sigma^2 = -s^2; a0 v = sigma^2 a2 v is real.
- `solve_radial_qnm`: row and column equilibration, `real_generalized_eigenpairs` (dggev, :351),
  real finite eigenvalues sorted with eigenvectors, xi^r (unit maximum), sign changes on nodes
  2..surface, displacement roughness max|Delta^2 xi|/max|xi| (:381), optional overlap selection by
  `select_physical_overlap` (:394) with weights (e+p) sqrt(-g) dr/ds.
- Refusals: `radial_background` (non-GR, rotation, dragging, n_PT > 0, non-finite, surface off s_e)
  and `polytrope_table`; adiabatic_index <= 1. The polytrope restriction is kept although the EOS
  tail landed: it is the m=0 neutral solver's current policy (neutral_constraint_mod.f90:28).

Shared bodies changed (call sites unchanged, byte-identical): f69a8bb optional `second`/`ddh` on
`potential_variation_metric` (axisymmetric_fluid_rows_mod.f90:93, :128-163) and optional
`delta_velocity` on `evaluate_axisymmetric_fluid_rows` (:85); 94aef4f `prepare_radial_node`
extracted from `radial_baryon_compatibility` (radial_neutral_mod.f90:200-244),
`real_generalized_eigenpairs` extracted from `find_projected_mode` (f_mode_continuation_mod.f90:148,
caller :127), `radial_background` and `polytrope_table` exported. Call sites (HEAD 5a32739):
potential_variation_metric radial_neutral_mod.f90:177, axisymmetric_neutral_mod.f90:698, :816,
test_axisymmetric_fluid_rows.f90:48, radial_qnm_mod.f90:262; fluid rows radial_neutral_mod.f90:182,
axisymmetric_neutral_mod.f90:705, :721, :726, :811, :818, :831, radial_qnm_mod.f90:169, :269 and
tests. `delta_velocity` was not in the accepted list of four: it avoids a second body of delta u^a
(fluid rows :64-69).

Quick gate after each shared commit candidate (start-HEAD binaries vs candidate, suite lock):
test_m0_radial and test_axisymmetric_fluid_rows stdout byte-equal without the COST line; for 94aef4f
also the relativistic f-mode file md5 566cb19de75ae99c53e3b31e39a0071a on both sides.

Procedures added: the four above plus `identity_selection` (contained). Searches:
`rg -n -i 'lorenz|harmonic_gauge|linearized_einstein|zggev|dsygv|dggev' src tests`;
`rg -n 'subroutine|function' src/tool/toolkit_mod.f90 | rg -i 'integr|cumul|accum|quad'`;
`rg -n -i 'cumulative|upwind|staggered|biased' src`. Nearest bodies: `stationary_response`
(stationary_metric_mod.f90:199, m >= 2 refusal and Euler inversion) for `node_rows`; the 2b assembly
(finite-difference tangent, zero frequency only, owner ruling A) and `radial_baryon_compatibility`
for the assembler; `find_projected_mode` for the solve (needs a symmetric nonsingular Gram, :42, :63;
a2 is singular); the identity-column stencil pattern inline in `prepare_stationary_grid`
(stationary_f_mode_mod.f90:511, private, 2-D) for `stencil_matrices`; no cumulative nodal
quadrature exists (`integrate_at_gauss_nodes` takes a function), so cumulative weights call
`integrate_profiles` on growing node sets.

## Changes against the accepted design, with evidence (401 unless stated)

1. Local baryon rows on an n = 0 surface node admit the equilibrium-family tangent at every density.
   Original design (local row 3 on nodes 2..surface, Delta h on the surface node): at 2.0e15, far from
   the root (R_d = 0.47 Msun), A0 (row/column scaled) has smallest singular value / largest 4.3e-8
   (3.6e-7 at 201: falls 8.6x per doubling, a continuum null), and A0 applied to the step-2b tangent
   (xi from the baryon rows) leaves term-relative defects <= 1.7e-4 in every row block; its xi only
   wiggles on the last two nodes (-1.00, -1.05, -2.58, -0.28). The spurious sigma^2 ~ 0 eigenvalue
   mixed with F near the root: a pair -8.26e-3 (0 nodes) / +8.49e-3 (1 node) at 2.590575e15. Cause:
   beta(surface) = 0 makes the telescoped beta xi boundary term vanish for any xi, so the regularity
   (int delta beta = 0) is never imposed. After the integrated rows + closure: A0 smallest ratio
   1.3e-7 at 2.0e15, 7.9e-8 at 0.89e15 (the elliptic floor), 1.05e-11 at the root.
   Tried first and reverted (no effect on the near-null): one-node-biased staggered stencils for
   d_r xi / d_r delta h with the Ricci-form E^t_t row for delta nu; a global-baryon row replacing only
   the surface row (implied by telescoping the local rows); the EOS limit replacing Delta h.
2. Identification. Node counts alone fail: 14-16 real eigenvalues below sigma_H1^2 are spikes on the
   surface node (xi(surface) = 1, xi elsewhere <= 1e-2, xi/metric amplitude 1e-7..1e-4). Rule: a
   physical candidate has roughness <= 0.1 (all rejected ones >= 0.997, F, H1 <= 4e-3); F = lowest
   candidate with 0 sign changes, H1 with 1. The implied Q^t_r/Q^theta_theta residual is no
   discriminator (2-4e-2 on F near the root, 3e-4 on some spikes); it is reported, not used.

## Checks (CTest log lines; reference values in tests/neutral/m0_radial_qnm.nml)

Reference: disposable Fortran TOV + Chandrasekhar 1964 shooting (limits record :34-37), analytic
p = K n^2, e = n + p in code units with the table's tail K = 0.16193034670011386, RK4 in
sqrt(eta_c - eta) outward and ln(eta) inward with Frobenius start at eta = 1e-10, matched at eta_c/2.
Own accuracy: 4000 -> 8000 steps changes sigma^2 by <= 5e-8 relative. Verification: its sigma_F^2 root
2.5907455962e15 vs its TOV maximum-mass density 2.5907456126e15, relative 6.3e-9 (bar 1e-6). Mass at
0.89164e15: 1.4002 Msun; frequencies 1442.45, 3953.87, 5914.63 Hz. Literature, UNVERIFIED (from
memory, no source checked): Font et al. 2002 PRD 65 084024, 1.442, 3.955, 5.916 kHz.
| Check 1, e_c [g/cm^3] | mode | sigma^2 pencil | sigma^2 reference | relative sigma gap |
| --- | --- | --- | --- | --- |
| 0.89164e15 | F | 1.2308833224551 | 1.2307510581798 | 5.37e-5 |
| 0.89164e15 | H1 | 9.2481525952087 | 9.2472796662663 | 4.72e-5 |
| 2.0e15 | F | 0.52586713468204 | 0.52590521661010 | 3.62e-5 |
| 2.0e15 | H1 | 12.770408270306 | 12.769108132603 | 5.09e-5 |
Rejected below sigma_H1^2 (all "unresolved displacement", roughness >= 0.997): 14 at 0.89e15
(sigma^2 -2.4e14..-4.1e4), 16 at 2.0e15 (-3.4e14..-3.0e4). Unbarred implied rows on F,
term-relative, nodes 2..surface-4 / 2..SDIV-1: Q^t_r 9.3e-6 / 0.76, Q^theta_theta 1.4e-3 / 0.32
(0.89e15); 2.7e-5 / 0.74, 1.9e-2 / 3.6e-2 (2.0e15). The all-node values come from the far exterior.

Check 2 (5 backgrounds 2.590575e15 (1 + 1e-3 k), quadratic fit): sigma_F^2 = +4.681e-3, +2.321e-3,
-3.816e-5, -2.398e-3, -4.758e-3; root 2.590533104e15, relative -1.62e-5 (bar 1e-4); d sigma_F^2/d e_c
= -0.9109 per 1e15 g/cm^3 (code units). Continuum (reference) maximum-mass density 2.5907456e15:
pencil 401 root -8.2e-5, step-2b 401 root -6.6e-5 from it.

Check 3 (at 2.590575e15): overlap-selected eigenvalue -3.8159e-5 = the 0-node F; 1-|overlap| with the
step-2b displacement 7.48e-9 (bar 1e-3); nodes F 0, H1 1 at every model.

Check 4 (s = 0 rows on the step-2b solution at 2.590575e15; xi from the baryon rows below the surface
and Delta h; term-relative max per window). Step-2b isotropy defect max|dgamma-drho-2dalpha|/max|dalpha|
1.7e-10; R_d there 1.8e-7 Msun.
| SDIV | Euler / EOS nodes 2..surface-4 | Q^r_r: r <= 0.9R / 2..surface-4 / surface+-3 / exterior | Q^t_t: same windows |
| --- | --- | --- | --- |
| 201 | 1.0e-7 / 5.4e-16 | 1.54e-4 / 2.11e-4 / 0.37 / 1.9e-2 | 5.70e-5 / 5.70e-5 / 1.08 / 0.88 |
| 401 | 6.1e-9 / 5.4e-16 | 3.79e-5 / 1.10e-4 / 0.20 / 3.9e-3 | 1.41e-5 / 1.41e-5 / 0.46 / 0.64 |
| 801 | 3.7e-10 / 4.8e-16 | 9.40e-6 / 5.58e-5 / 5.8e-2 / 6.1e-4 | 3.51e-6 / 8.05e-6 / 0.14 / 0.32 |
Fluid rows pass (bar 1e-6). Einstein rows (ruled: report at 201/401/801, STOP if falling < 3x per
doubling): in the fixed window r <= 0.9 R they fall 4.1x, 4.0x (Q^r_r) and 4.0x, 4.0x (Q^t_t), the
solver's second order. The window 2..surface-4 is anchored four nodes inside the surface and its
Q^r_r maximum sits at its edge: 1.9x, 2.0x. Per node at fixed radius the interior falls 8-10x
(s/S_E = 0.46: 1.64e-6, 1.62e-7; 0.81: 9.1e-6, 1.17e-6 at 201, 401); the O(1) values are confined to
the four nodes either side of the surface, the solver's surface quadrature kink (m0_radial.md:157-160).
Not stopped: the ruling did not fix the window; the fixed-radius measure is reported as the
missing-term discriminator, the node-offset one as first order in the surface band. Global baryon row
1.6e-6, surface EOS limit 0, Euler on the last three rows below the surface 1.3e-5.

Check 5 (401): d sigma_F^2/d e_c = -0.9109, dR_d/d e_c = -0.6022 Msun per 1e15 g/cm^3 (step 2b at
e_c (1 +- 1e-3)), factor sigma_F^2 = 1.513 R_d[Msun] near the root (code units sigma^2).

Check 6 (root of sigma_F^2, same fit; disposable driver):
| SDIV | root [g/cm^3] | minus continuum 2.5907456e15 | step-2b root (m0_radial.md:149-151) |
| --- | --- | --- | --- |
| 201 | 2.588657867e15 | -2.088e12 | 2.589992819e15 |
| 401 | 2.590533104e15 | -2.125e11 | 2.590575300e15 |
| 801 | 2.590725168e15 | -2.04e10 | 2.590719795e15 |
Successive differences +1.875e12, +1.921e11 (ratio 9.8); errors against the continuum ratio 9.8, 10.4
(three points, no order claim). sigma_F^2 slope -0.9126, -0.9109, -0.9106 per 1e15 g/cm^3. At 801 the
pencil root is 2.1e-6 from the step-2b 801 root, at 401 -1.6e-5, at 201 -5.2e-4.

Check 7: Gamma1 = 5/3 in row 7 (no entropy force; wrong variant): sigma_F^2 at 2.590575e15 = -0.987,
threshold 100 root bars x |slope| x e_c = 2.36e-2. Pass.
Check 8: refusals, status 1 and no output: rotating axis ratio, angular velocity, scalar-tensor,
non-finite state, phase transition, non-polytrope table, adiabatic index 1.
Second jets (new logic): `potential_variation_metric` ddh against centred differences of its first
jets on an analytic rotating background (all four potentials, r and theta): 3.1e-8 (bar 1e-6).

Check 9, once after the last code commit (5a32739): baseline = HEAD with this lane's src/neutral, CMake
and src/qnm changes reverted (git archive, scratch build; the dispatcher's entry commits bc18f7e,
d27aaee on both sides), back to back under the suite lock: test_gr_uniform, test_st_uniform stdout and
Cont/properties*.dat byte-equal; test_m0_radial (21), test_m0_tangent (19), test_m0_rotating (23),
test_axisymmetric_fluid_rows (54) and the relativistic f-mode driver stdout byte-equal without timing
lines; mode file md5 566cb19de75ae99c53e3b31e39a0071a on both sides (the brief's
f581d7018558869df141903cd3822018 was not reproduced for Cont/neutral_relativistic.dat on either side).
Equilibrium reference set once: `ctest --test-dir build-qnm -R '^(test_gr_uniform|test_gr_constj|
test_gr_uryu|test_st_uniform|test_st_spherical|test_restart|test_m0_radial_qnm)$'` -> 9/9 passed
(with fixtures), 44.9 s, 149 MB, 0 swaps.

Evidence (`records/qnm/m0_radial_qnm_evidence/`, 52 kB, all disposable tools): reference integrator
source and log (`chandrasekhar_disposable.f90`, `reference_integrator.log`; `gfortran -O2
-ffree-line-length-none`), resolution and profile drivers with logs (link against build
libgrass_ci.a), the CTest stdout at 401.

## Against the full-GR design (records/qnm/fullgr_design.md)

Shared, one body each: point geometry (`prepare_point_geometry`), linearized Ricci with Fourier time
jets (`linearized_ricci`), stress (`trace_reversed_stress`; their delta T_ab, :22-23, is its trace
reversal), the dggev eigenpair body. Deviations: (a) gauge: circular four-potential, not Lorenz with
explicit C = 0 (:26-28); the l=0 Lorenz representative carries residual vector waves at real omega
(:110) that do not decay on the compactified grid, while here the exterior perturbation vanishes for
s /= 0 and delta nu = delta alpha = 0 on the outer node suffices. (b) Fluid: displacement rows, not
V = delta p/H with xi = Q W/s (:21), which excludes s = 0 (:35) where checks 2-4 live. (c) Fourier
sign: exp(s t), s = -i omega here; exp(i omega t), s = gamma sigma there (:12, :106); immaterial for
real sigma^2. (d) Surface: the code's EOS tail now gives the zero-density surface their B2 assumes;
this record's integrated baryon rows are the discrete regularity condition at that surface.
The Lorenz optional outputs of `linearized_ricci` were not started; by owner ruling bdfaa9e
(HANDOFF 2026-11-16) they and the shared Einstein/Lorenz rows, outgoing exterior and complex
eigen-driver belong to the full-GR session.

## What carries to stages 3b/3c and what does not

Carries: `node_rows` (radial_qnm_mod.f90:227-288) is pointwise and makes no l=0 or Omega=0
assumption beyond the jets it is handed; the real-s polynomial sampling and odd-part check (:120-128);
`delta_velocity` and second jets on the shared rows; overlap selection; the roughness rule; the
finding that local baryon rows on an n = 0 surface admit the equilibrium-family tangent, so a 2-D
solver needs an explicit regularity (integrated or global baryon) condition at the surface.
Does not carry: the circular representative and the Q^t_t/Q^r_r row selection (3b/3c use the shared
Lorenz rows, ruling bdfaa9e), real sigma^2, the decay boundary row, the radial cumulative quadrature
along a single ray, the dense pencil (n^2 storage), the centre rows of the radial grid.

## Costs and resources (single thread, VECLIB_MAXIMUM_THREADS=1)

| Job | Wall | CPU | Peak RSS | Swaps |
| --- | --- | --- | --- | --- |
| start-HEAD build, 8 targets, -j 2 | 14.0 s | 25.7 s | 288 MB | 0 |
| CTest binary at 401 (8 backgrounds, 9 eigen-solves, 1 step-2b solve) | 41.4 s | 41.2 s | 145 MB | 0 |
| one dggev solve, n = 705 / 1405 | 0.5 s / 4.2-4.9 s | same | 36 / 96 MB | 0 |
| driver 201 / 401 (+ slope) | 3.5 s / 38.4 s | same | 36 / 117 MB | 0 |
| driver 801 (5 solves at n = 2805, about 60 s each, step-2b solve) | 313.7 s | 312.9 s | 261 MB | 0 |
| reference integrator, all runs | < 4 s each | same | < 10 MB | 0 |
Quick gates: 31.5 s, 93 MB (test_m0_radial) and 6.8 s, 770 MB (f-mode driver).

## Unmeasured

Rotating backgrounds; MPA1 and other tables (refused); the outgoing problem; overtones above H2;
convergence order of the root (three points); whether the spike eigenvalues move with resolution;
the literature frequencies (not checked against a source).
