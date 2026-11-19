# Step 3, stage 3c: rotating m = 0 quasi-radial F mode on the displacement closure — 2026-11-19

Opus lane, brief `~/.celephais/briefs/brief_m0_qnm_stage3c_opus_20261116.md` with the continuation "answers to
BRIEF CONCERNS; ACCEPTED, execute" (rulings 1-8 cited as "ruling n"). Branch `dev`, main checkout. Acceptance read
at 01b6586; execution start HEAD e6f7f7e (docs only in between). Labels: [M] measured here, [P] from code,
ASSUMPTION / UNVERIFIED as stated. No shared QNM body and no neutral-solver body was edited.

## Design as built (src/qnm/quasiradial/displacement_qnm_mod.f90, commit 830f9ea) [P]

- Refusals (:79-93) replace the Omega = 0 refusal: non-GR, n_PT > 0, `solver_type /= 'uniform'`; Omega_e
  non-finite or negative, r_ratio outside (0, 1]; the pair Omega_e > 0 vs r_ratio < 1 must agree (so the 3b row's
  "Omega_e = 0.1 on a spherical background" is still refused); non-finite background fields (the neutral
  solver's test, axisymmetric_neutral_mod.f90:136-139); `exclude_monopole` with rotation.
- No new fluid-row term: delta j d_A Omega = 0 (background_of sets only (3,1), axisymmetric_fluid_rows_mod.f90:182);
  j d_A delta Omega is already in the weak form by parts (b (delta E + j delta Omega) + dj delta Omega); frame
  dragging enters through the background point and h_tphi (t+-, even sector). Rows 3, 4, 7 contain no s and rows
  5:6 carry s only as s(delta h u_A + h delta u_A) with u_A = 0, so S(lambda) = lambda^2 T + K + M(lambda); the
  pencil stays (S(lambda), T) with Muller in omega (acceptance (i)).
- Surface (ruling 2, as first built): one-node dual-cell weight `surface_source_weight`, w = 1/2 + (s_* - s_i)/h at
  a non-aligned last fluid node. Replaced on 2026-11-19 by the shared cut-cell body (owner ruling 2; last section).
- Diagnostics: strong-form Euler rows with j d_A delta Omega when Omega > 0 (:457-460, field jets of delta Omega
  set to zero outside the fluid); term-scaled rows 3 and 4 after the local solve (`row_defects`, :543; the
  neutral solver's measure, axisymmetric_neutral_mod.f90:695-698, with displacement and metric parts summed before
  the modulus) as `local_rows`; node count on every ray (`ray_nodes`, :389; `radial_nodes` unchanged).
- Wrong variant (check 6): `fixed_rotation` keeps delta Omega = 0 and solves rows 3, 7 with `maps%inverse_fixed`
  (:532; axisymmetric_fluid_rows_mod.f90:276-283).
- Procedures added: `surface_source_weight` (removed 2026-11-19; replaced by `surface_density_weights`, last
  section). Arguments added in place: `fixed_rotation`, `row_defects`, `local_rows`, `ray_nodes`.
  Test side: `mode_overlap` in tests/qnm/test_m0_rotating_qnm.f90, a copy of the neutral solver's selector
  samples (axisymmetric_neutral_mod.f90:285-286, :294; contained there, not callable).
- Shared bodies called unchanged, with their other call sites: `evaluate_axisymmetric_fluid_rows`,
  `prepare_local_maps`, `background_of`, `surface_fitted_quadrature`, `make_trial_functions`,
  `uniform_background_enthalpy` (call sites listed at acceptance), the QNM grid, rows, band, Muller and classifier.

## Check 1: nonrotating limit [M] (ruling 1; CI binary, scratch namelist at 401)

GRASS `neutral_N1_K100`, e_c = 2.0e15, neutral_equilibrium_tol 1e-12, trials (5,3) = 45, fixed central enthalpy.
Each axis ratio from the axis-1 state, root started at the previous root, (b, Omega-hat) overlap 1.0000 each step.

| Grid | axis 1 Re(omega)^2 | delta 2e-3 | 5e-3 | 1e-2 | extrapolant | gap | bar | middle point off line |
|---|---|---|---|---|---|---:|---:|---:|
| 201 x 6, MDIV 21 (CI) | 0.52649773614 | 0.52484587871 | 0.52209017351 | 0.51752608840 | 0.52668301551 | 3.52e-4 | 2.3e-3 | -2.0e-5 |
| 401 x 8, MDIV 41 | 0.52606203668 | 0.52424289645 | 0.52150555799 | 0.51696953127 | 0.52606778876 | 1.09e-5 | 2.71e-4 | -1.9e-5 |

PASS at both. The delta -> 0 offset falls 32x from 201 to 401 (two points). Backgrounds (401): Omega_e 0.07674,
0.12157, 0.17180 and T/|W| 4.65e-4, 1.17e-3, 2.34e-3 at delta 2e-3, 5e-3, 1e-2. Trial size (ruling 1): axis-1
(5,3) 0.526062037 against 3b's (8,0) 0.52604797477 (401 x 8, MDIV 21): 2.7e-5 relative; against the
Chandrasekhar sigma^2 0.52590521661 the (5,3) gap is 2.99e-4 (3b: 2.71e-4). Axis-1 roots: 0.72560163736 -
3.70e-6 i (201), 0.72530134198 - 8.76e-7 i (401).

| Im omega / Re omega | axis 1 | delta 2e-3 | 5e-3 | 1e-2 |
|---|---:|---:|---:|---:|
| 201 x 6 | -5.1e-6 | +2.36e-5 | +1.98e-5 | +1.44e-5 |
| 401 x 8 | -1.2e-6 | +6.4e-6 | +4.7e-6 | +2.9e-6 |

Im omega is positive (decay) with rotation, falls with rotation at fixed grid and falls 3.7-5x per doubling: it
behaves like a discretisation effect of the 3b floor's size, not like radiation from an O(eps) l = 2 content
(which would grow with delta); not attributed. Incoming phase at delta 1e-2 flips it exactly (201: -1.44e-5, 401: -2.89e-6). At 401 |Im|/Re = 2.9e-6 < 6e-6 = 3x the 3b floor, so the decay
sign is not barred (ruling 4); same at 201 (1.44e-5 < 1.68e-5). Rows 3, 4 after the local solve (delta 1e-2):
5.1e-15, 3.0e-16 (201), 4.2e-15, 4.0e-16 (401), bar 1e-8: PASS. Reduced residual <= 1.3e-14. Global baryon ratio
9.4e-7 (201), 1.2e-7 (401). Euler rows interior 6.5e-2 at every axis ratio including 1 (3b (8,0): 5.1e-3), so
not from rotation; the (5,3) radial content (j <= 5) is suspected (UNVERIFIED, no trial run).
TT ratio 6.7e-4 / 2.1e-3 (201 / 401) at delta 1e-2, 6e-12 at axis 1.
Costs: CI binary 97.6 s, 0.85 GB; 401 run 414 s, 2.97 GB peak (4 backgrounds, 5 roots, 6 refusals).

## Neutral solver recomputed (ruling 7, trials (5,3), MDIV 41; existing binaries, scratch namelists) [M]

`test_m0_radial` (2b roots) and `test_m0_rotating` (deltas 1e-2, 5e-3, 2e-3; variants on, refusals off), built
from this tree (neither depends on the closure). 401: 2b root 2.590574999988e15; rotating roots 2.583345068606e15
(axis 0.99), 2.587073907225e15, 2.589338224766e15; delta -> 0 extrapolant 2.590847769793e15, offset +1.053e-4 from
its 2b root; axis 0.80 root 2.458308971187e15; at the 0.99 root lambda 6.2e-10, rows 3, 4 4.0e-16, 4.5e-16, lowest
three eigenvalues 6.2e-10, 0.5092, 0.6692; 20/20 passed, 208 s, 0.37 GB. 201: 2b root 2.589990515056e15; rotating
2.582286698336e15 (0.99), offset -6.84e-5; axis 0.80 root 2.457534184574e15; 93 s, 0.20 GB. The pre-EOS-tail
401 values (2.583345149e15, 2.458308956e15) moved by -3.1e-8 and +6.2e-9. Nonrotating-limit offsets side by side
(different measures): neutral, delta -> 0 extrapolant of the root e_c minus the 2b root, +1.05e-4 (401), -6.8e-5
(201); QNM, delta -> 0 extrapolant of Re(omega)^2 at e_c 2.0e15 minus the axis-1 root, +1.09e-5 (401), +3.52e-4 (201).

## Axis 0.99: continuation, inertial band, zero of Re(omega_F)^2 (checks 2, 3, 4, 5, 7) [M]

Continuation 1 -> 0.99 at e_c 2.0e15 (201 x 8): overlap 0.999999. Cowling census at that model (60 values of
omega^2 in (0, omega_F^2], nearest Cowling eigenvalue k = omega^2 + mu each; driver `census`): k = 8.75e-3,
1.48e-2, 2.35e-2, 3.26e-2, 4.46e-2, 5.14e-2, 6.06e-2, 7.76e-2, 9.01e-2 (overlap with F <= 1e-5; all below 4
Omega_e^2 = 0.119: the inertial band), then 0.171 and 0.235 (overlap <= 3e-7), then nothing up to omega_F^2 =
0.517. k_min = 8.75e-3, so the window lies below k_min/2 = 4.4e-3 (ruling 3).
Approach (201): e_c 2.0e15 in steps of at most 3 % toward the secant zero (11 roots, no halving needed; the
first driver version stepped 2.1 -> 2.35e15 in one 12 % step and landed on a 6-node root, overlap 0.027, at
Re(omega)^2 = 0.215, next to the k = 0.235 level; acceptance (iii) allows halving). Window: e* = 2.58386e15,
delta = 3.77e-4, d Re(omega)^2 / d ln e_c = 2.32; five models; overlap with the previous root 1.000000 at each.

| Grid | Re(omega)^2 at e_c 2.57898 / 2.57996 / 2.58093 / 2.58191 / 2.58288 (1e15) | zero (quadratic fit) | fit rms / max | drop nearest |
|---|---|---|---:|---:|
| 201 x 8 | 4.3609e-3 / 3.4791e-3 / 2.5972e-3 / 1.7151e-3 / 8.330e-4 | 2.583801667e15 | 1.3e-6 | -2.6e-8 |
| 401 x 8 | 4.0087e-3 / 3.1269e-3 / 2.2451e-3 / 1.3632e-3 / 4.811e-4 | 2.583413115e15 | 1.5e-6 | -2.0e-8 |

Check 2 (401): (2.583413115 - 2.583345069)/2.583345069 = +2.63e-5, bar 5e-4: PASS. At 201 the gap is +5.87e-4
(QNM 2.583801667e15 against neutral 2.582286698e15).
Check 7 (ruling 2): QNM zero 201 -> 401 moves -1.50e-4; the neutral root moves +4.10e-4; their gap falls from
5.87e-4 to 2.63e-5 (22x, order 4.5 from two points, both solvers moving). A first-order surface error of the
lane-3 size (6.4e-3 in Re omega at 201 for the l = 2 mode, about 3e-3 in ln e_c here; estimate) would leave
about 1.4e-3 at 401; the measured 2.6e-5 excludes it. With check 1's delta -> 0 offset (3.5e-4 -> 1.1e-5, 32x), order >= 1.8: PASS; no 801 run.
Check 3 (401, model 2.58288e15): neutral solver at that background (reference = the QNM coefficients, real part)
lambda 3.08e-5; overlap on (sqrt(E c_s^2) b, sqrt(kappa-tilde) Omega-hat_0), weight beta: 1 - |overlap| =
1.12e-4, bar 1e-2: PASS. xi^r sign changes 0 on all eight rays at every window model, both grids: PASS.
Check 4 (401, same root): rows 3, 4 after the local solve 6.6e-15, 1.4e-14 (bar 1e-8: PASS); reduced residual
2.6e-16; band residual 5.1e-12, rcond 7.9e-7, isolation 1.9e11; global baryon ratio 9.3e-8; Lorenz ratio 7.4e-3;
TT ratio 0.109. Euler rows 5:6 interior 0.996, band 0.989: near the root all three terms (lambda delta q_A, d_A
delta E, j d_A delta Omega) tend to zero together, so the term-relative measure tends to 1 (0.067 at 2.0e15,
0.095 at 2.1e15 on the same branch); reported, not interpreted further.
Check 5 (401): Im omega / Re omega along the window 7.7e-8, 6.3e-8, 4.7e-8, 2.4e-8, -1.8e-8 (201: 1.08e-6 to
5.9e-7); incoming phase at the nearest model +1.8e-8 (flipped). Below 3x the 3b floor: sign not barred.
Background: Omega_e 0.1901-0.1902, T/|W| 2.3124e-3 - 2.3126e-3 (401 window).
Costs: 201 scan 18 roots plus census (716 s, 1.49 GB); 401 refine 573 s, 2.99 GB, 5 roots (3-4 Muller
iterations each) plus the neutral solve and the incoming root.

## Axis 0.80: continuation, inertial band, guard trip (pre-registered STOP condition) [M]

Continuation at e_c 2.0e15 (201 x 8): overlaps 0.999999 (0.99), 0.999994 (0.97), 0.999987 (0.94), 0.99989
(0.90, 13 Muller iterations), 0.9905 (0.85, 9), 0.9341 (0.80, 21); Omega_e 0.172, 0.297, 0.418, 0.536, 0.649,
0.738; T/|W| 2.35e-3, 7.08e-3, 1.43e-2, 2.40e-2, 3.62e-2, 4.83e-2. At 0.80: omega = 0.60484430 - 1.27e-5 i,
Re(omega)^2 0.36584. Cowling census there: k = 0.0999, 0.152, 0.175, 0.213, 0.243, 0.298, 0.324, 0.363 with
overlaps with F 1.6e-3, 9.8e-3, 4.6e-3, 2.2e-2, 2.2e-2, 3.5e-2, 0.147, 0.274; no k in (-0.08, 0.0999); 4
Omega_e^2 = 2.18 (inertial band covers the whole F range); k_min = 0.0999.
Approach from 2.0e15 (first step 3 %, halved up to three times, acceptance (iii)): overlap with the 2.0e15 root
0.647 (2.06e15, Re(omega)^2 0.3599), 0.528 (2.03e15, 0.3689), 0.706 (2.015e15, 0.3670), 0.875 (2.0075e15,
0.3661); 11-17 Muller iterations each. The guard tripped after three halvings: the F eigenvector mixes with the
k = 0.324 and 0.363 approximants (F overlaps 0.15 and 0.27) within 0.4 % in e_c. The first driver version
(single 5 % step) gave overlap 0.496 at 2.1e15. Ruling 3 makes this a STOP (see the end of the record).

## Check 6: delta Omega = 0 variant (ruling 6 as briefed; 201 x 8) [M]

`fixed_rotation` (rows 3, 7 only; row-4 residual 1.000 at every root, the production value 3e-16). The variant F
root continues from axis 1 at e_c 2.0e15 with overlaps >= 0.9996 (no inertial approximants without the delta
Omega restoring term): Re(omega)^2 0.4951 (0.99), 0.4307 (0.97), 0.3302 (0.94), 0.1907 (0.90), 0.01282 (0.85),
and at 0.80 the root is omega = 0.4019 i (Re(omega)^2 3e-28, Lorenz ratio 1.42: an unstable-side root, outside
the outgoing device's validity, used only for its sign). Production at the same models: 0.5173, 0.4993, 0.4727,
0.4385, 0.4029, 0.3658. So the variant's zero at axis 0.80 lies below 2.0e15 (its zero at 0.85 near 2.01e15, linear estimate),
against the production zero near 2.46e15 (neutral 2.4583e15): a shift of more than 0.18 relative, bar 1e-3:
PASS (bound; the scan was stopped there, the exact variant zero changes no decision).

## Check 9: byte identity [M] (once, after the last code commit fa9e16c; closure 830f9ea)

Start-HEAD tree (git archive of e6f7f7e, scratch build, same flags: Release, -O3 -march=native) against
build-qnm3c, each binary run as its CTest row (arguments, repo-root working directory, thread variables,
MallocLargeCache=0) back to back under /tmp/GRASS-suite.lock.d. test_displacement_qnm, test_potential_qnm,
test_m0_radial_qnm, test_m0_rotating, test_m0_radial, test_axisymmetric_fluid_rows, test_gr_uniform,
test_st_uniform: all exit 0; every differing stdout line is a timing field (`cpu s`); Cont/properties.dat and
properties_st.dat byte-equal: PASS. The Omega = 0 path of the closure (aligned half weight checked first, j term
skipped at Omega = 0, refusal pair) leaves the 3b row byte-identical. Wall: 127/134 s (displacement), 58/55 s,
47/46 s, 74 s, 37/38 s, under 1 s each for the rest; peaks <= 0.83 GB.

## Near-neutral path to axis 0.80 (diagnostic outside the accepted plan, for the STOP ruling) [M]

Driver mode `path` (disposable): from the farthest 0.99 window model of the 201 scan (Re(omega)^2 4.4e-3), the
axis ratio steps 0.988, 0.985, 0.98, then 0.97 ... 0.80 by 0.01; at each axis ratio one root at e_c predicted on
the line of models with Re(omega)^2 = 4e-3 and one correction root (secant in ln e_c), so the F root stays below
k_min/2 of every axis ratio (k_min grows with Omega_e^2: 8.75e-3 at 0.99, 0.0999 at 0.80). No neutral-solver
input. 201 x 8: 21 axis ratios, 42 roots, overlap with the previous root >= 0.9999987 at all 48 guards, 2-5
Muller iterations; Re(omega)^2 held at 4.000e-3 +- 1.5e-6; line of target models e_c 2.57785e15 (0.988),
2.51438e15 (0.90), 2.45325e15 (0.80); d Re(omega)^2 / d ln e_c from -2.33 (0.988) to -1.96 (0.80); T/|W| 2.79e-3,
2.36e-2, 4.76e-2. 1845 s, 1.49 GB. Window at 0.80 (delta 2e-3, top Re(omega)^2 0.0197 < k_min/2 = 0.050), then
the 401 window from the 201 roots (refine mode, overlap with the 201 root 1.000000 at each):

| Grid | Re(omega)^2 at e_c 2.43367 / 2.43858 / 2.44350 / 2.44842 / 2.45333 (1e15) | zero | fit rms / max | drop nearest |
|---|---|---|---:|---:|
| 201 x 8 | 1.9671e-2 / 1.5738e-2 / 1.1803e-2 / 7.868e-3 / 3.932e-3 | 2.458242430e15 | 2.6e-7 | -2.6e-8 |
| 401 x 8 | 1.9434e-2 / 1.5502e-2 / 1.1569e-2 / 7.635e-3 / 3.700e-3 | 2.457952763e15 | 7.6e-7 | -8.6e-8 |

Check 2 at 0.80 under this path (401): (2.457952763 - 2.458308971)/2.458308971 = -1.45e-4, bar 1e-3: would PASS;
201: +2.88e-4 against the 201 neutral root 2.457534185e15. Check 3 (401, model 2.45333e15): neutral lambda
3.39e-4; 1 - |overlap| = 1.19e-4 (bar 1e-2); xi^r sign changes 0 on all rays at every window model. Check 4 (same
root): rows 3, 4 8.7e-14, 4.0e-16 (bar 1e-8); reduced residual 2.9e-16; band residual 6.2e-12, rcond 7.0e-7;
global baryon ratio 1.8e-7; Lorenz ratio 8.2e-3; TT ratio 1.2e-3; Euler interior 0.668, band 0.817 (term-relative,
see check 4 at 0.99). Check 5: Im omega / Re omega -5.2e-8 ... -2.8e-8 at 401 (201: +1.27e-6 ... +5.4e-7), incoming
+2.8e-8; below 3x the floor, sign not barred; it changes sign between grids. Omega_e 0.7977-0.8001, T/|W| 4.755e-2 -
4.759e-2. 401 refine 617 s, 2.98 GB.
Angular resolution (ruling 8, once, axis 0.80, 201, model 2.45333e15): n_mu 12 changes Re(omega)^2 by +3.19e-6, i.e.
1.6e-6 in ln e_c (slope 1.96), below 1e-4: n_mu 8 kept, the 401 x 12 job not run. 104 s, 3.30 GB.

## Costs and resources [M] (single thread, VECLIB_MAXIMUM_THREADS=1, MallocLargeCache=0; 0 swaps throughout)

Wall and peak RSS: builds 17 s, 0.29 GB; CI binary / CTest row 98 / 102 s, 0.85 GB; check 1 at 401 414 s, 2.97 GB;
201 x 8 scans 716 s (0.99, 18 roots + census), 529 and 800 s (0.80, to the guard trip), 342 s (variant), 1.49 GB;
401 refines 573 / 617 s, 2.99 / 2.98 GB; near-neutral path 1845 s (47 roots), 1.49 GB; n_mu 12 at 201 104 s, 3.30 GB;
neutral recompute 208 / 93 s (401 / 201), 0.37 / 0.20 GB; 2b roots 9 / 33 s; byte identity about 12 min, 0.83 GB.

Per 401 x 8 root with 45 trials: about 100-120 s including the background, 3-5 Muller iterations. The suite lock
was held by another session's full ctest at the start; rows waited. Evidence (driver, namelists, logs) stayed in
the lane scratchpad; the numbers above are their key lines. build-qnm3c/ and the start-HEAD tree deleted.

## What is unmeasured

- The exact delta Omega = 0 variant zero (bound only); Im omega attribution (below 3x the floor everywhere: the
  radiative part of the rotating F mode is not resolved on these grids); orders beyond two points; trial sizes
  other than (5,3) for the QNM side; the Makefile route (CMake row only, as stage 3b); other EOS.

## Adjacent observations (not acted on)

- Two surface rules for one operation (this closure's dual-cell weight and lane 4's cut-cell weights): resolved by
  the owner on 2026-11-19 in favour of `surface_cell_weights` (last section).
- The term-relative Euler defect (stage 3b's measure) tends to 1 near the neutral point because all its terms
  vanish there; a measure scaled by the background terms (as the neutral solver's E d f, E d H/2, E dOm d F)
  would be needed to bar it near lambda = 0.
- The neutral solver's uniform-delta-Omega variant at 201 x 41 (5,3) converged to 2.5499e15 at axis 0.80, 3.8e-2
  above its production root (at 401: -8.4e-5): a different branch at 201 (its CTest runs at 401, (3,1)).
- At axis 0.80 and e_c 2.0e15 the F eigenvector already carries 0.15-0.27 overlaps with two Cowling
  approximants; "the F mode" inside the inertial band is a hybrid at (5,3) trials.

## STOP (pre-registered, ruling 3): overlap guard tripped at axis 0.80

Overlap history in the axis-0.80 section; competing approximants k = 0.324, 0.363 next to Re(omega_F)^2 = 0.366,
inside the band. All other checks were complete. Proposed: accept the near-neutral path (no code change) and its
axis-0.80 results; alternative: an overlap-selected eigenpair in `smallest_qnm_eigenvalue` (qnm_mode_mod.f90:53).

## Owner ruling 2026-11-19

The near-neutral path is accepted as the start procedure for rotating axis ratios. The axis-0.80 results on that
path (check 2: -1.45e-4, bar 1e-3; check 3: 1.19e-4) are registered passes; the STOP is closed.

## Shared cut-cell surface rule (owner ruling 2, 2026-11-19; code df4f05d) [M]

`surface_density_weights(s, fluid, s_surface, sigma, weights, status)` (potential_qnm_mod.f90:410-433) is the
per-ray loop moved verbatim from `prepare_potential_qnm` (refusals kept: last fluid node >= 3, fluid contiguous
from 2); it calls `surface_cell_weights` (:389-408) and `prepare_potential_qnm` (:110) and
`prepare_displacement_qnm` (displacement_qnm_mod.f90:130) call it; `grid_point` reads `setup%density_weight`
(:350); `surface_source_weight` removed. Search `rg -n 'surface_cell_weights|density_weight' src tests`; nearest body: the loop it replaces (:109-122 at 8cd302e, the start HEAD).
(a) Byte identity against the 8cd302e build, rows run as CTest rows under the suite lock: test_displacement_qnm
(25/25), test_m0_radial_qnm (27/27), test_potential_qnm (12/12), test_potential_qnm_rotating (25/25, the
non-aligned branch): only `cpu s` fields differ (4, 4, 2, 0 lines): PASS.

| Quantity (bar) | dual-cell (830f9ea) | cut-cell (df4f05d) |
|---|---|---|
| (b) check 1, 401: extrapolant gap (2.71e-4) | 1.09e-5 | 3.14e-7 |
| Re(omega)^2 at delta 2e-3 / 5e-3 / 1e-2, 401 | 0.524242896 / 0.521505558 / 0.516969531 | 0.524238175 / 0.521502631 / 0.516967713 |
| (c) axis 0.99 zero, 401 (gap to 2.583345069e15; 5e-4) | 2.583413115e15 (+2.63e-5) | 2.583400080e15 (+2.13e-5) |
| axis 0.99 zero, 201 (gap to 2.582286698e15) | 2.583801667e15 (+5.87e-4) | 2.583643227e15 (+5.25e-4) |
| (d) axis 0.80 zero, 401 (gap to 2.458308971e15; 1e-3) | 2.457952763e15 (-1.45e-4) | 2.457950503e15 (-1.46e-4) |
| axis 0.80 zero, 201 (gap to 2.457534185e15) | 2.458242430e15 (+2.88e-4) | 2.458173121e15 (+2.60e-4) |
| (d) check 3, 1 - overlap, 0.99 / 0.80 at 401 (1e-2) | 1.12e-4 / 1.19e-4 | 1.12e-4 / 1.19e-4 (0.99 at 201: 1.20e-4) |
| (e) rows 3, 4 max over windows, 401, 0.99 / 0.80 (1e-8) | 1.4e-14 / 8.7e-14 | 1.7e-14 / 1.9e-13 (rows 4 <= 4.1e-16) |

All bars pass. Fits: rms 1.5e-6 / 7.6e-7 of max Re(omega)^2 (401), dropping the nearest point moves the zeros by
-1.9e-8 / -8.6e-8. Reported: QNM-neutral gap 201 -> 401 falls 24.7x at 0.99 (old 22x) and 1.8x at 0.80 (old 2.0x;
the neutral root itself moves +3.2e-4 there); the QNM zero moves -9.4e-5 (0.99) and -9.1e-5 (0.80) between grids.
Im omega / Re omega with the cut cell: check 1 at 401 -2.27e-6, -2.30e-6, -2.28e-6 for delta 2e-3, 5e-3, 1e-2
(dual-cell +6.4e-6, +4.7e-6, +2.9e-6; axis 1 -1.21e-6 in both), so the positive values of the first build came
with the dual-cell weight; windows -9.1e-8 ... +7.4e-8 (0.99) and -2.2e-7 ... -8.5e-8 (0.80) at 401; all below 3x
the floor. 201 windows refined from the stored 201 roots (no path rerun).
(f) CI row: 24/24, 100 s, 0.85 GB; bars only, nothing re-pinned; check-1 gap 3.52e-4 -> 5.76e-5 (bar 2.3e-3); Im/Re
at delta 1e-2 +1.44e-5 -> -1.30e-5 (77 % of 3x the floor). Costs: identity rows <= 118 s, 0.83 GB; check 1 at 401
398 s, 2.97 GB; refines 224 / 600 s (0.99) and 336 / 638 s (0.80) at 201 / 401, 1.50 / 2.98 GB; 0 swaps.

## Speed: duplicate final evaluation and discarded jets

2026-11-19, `fc13847` (reference) vs `c20d9f0`. The displacement callback retains diagnostics from the last
evaluation (`src/qnm/quasiradial/displacement_qnm_mod.f90:590–616`), which supplies the returned root
(`src/qnm/qnm_mode_mod.f90:130–144`). An Euler diagnostic failure at that root still supplies the returned status
(`displacement_qnm_mod.f90:337–340,598–602`). Trial metric values come directly from `qnm_unknown_index`, with
dropped centre values zero (`displacement_qnm_mod.f90:288–297`, `src/qnm/qnm_tensor_grid_mod.f90:210–219`).

Release (`-O3 -march=native`), `cmake --build … -j 2`, Accelerate, one thread. Each executable ran once per
build under `/tmp/GRASS-suite.lock.d`, using its CTest command, environment, timeout and working directory from
`ctest --show-only=json-v1`. The CTest EOS and output-directory fixtures ran before the timed rows.

| CTest row | Wall old/new (s) | User CPU old/new (s) | Peak RSS old/new (MiB) |
|---|---:|---:|---:|
| `test_displacement_qnm` | 121.03 / 116.92 | 115.65 / 112.49 | 796.03 / 795.41 |
| `test_m0_rotating_qnm` | 100.82 / 82.19 | 97.72 / 79.81 | 814.05 / 813.92 |

`/usr/bin/time -l` measured each row. `diff -u` matched all 78 displacement and 51 rotating stdout lines after
masking the numeric fields in two `DQNM_COST cpu s` lines and one `RQNM_COST cpu s` line. Both rows had empty
stderr. `diff -qr` matched every row output file in each pair (`Cont/checkTOV.dat`, `Cont/moment_tail.dat`).
Assertions passed in both builds (25 displacement, 24 rotating).

One full-metric scratch call per build with a one-iteration limit returned
`MULLER_LIMIT status 5 iterations 1 failure defaults  T T T T T` (`NEUTRAL_BRANCH_LOST`, nonfinite root and
value, default isolation, unallocated coefficients and metric). The initial scratch setup was refused before
Muller (`displacement_qnm_mod.f90:94`). The measured call used the displacement row's `k_max=1`.

Coverage was the two rows and the iteration-limit check. Other grids, separate per-edit timings, and a forced
Euler diagnostic failure were outside the measurements.
