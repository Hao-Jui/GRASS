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
- Surface (ruling 2): `surface_source_weight` (:608-619), called by `grid_point` (:345): the aligned 3b test first
  (weight 1/2 at s = 1/2), else at the last fluid node w = 1/2 + (s_* - s_i)/(s_{i+1} - s_i) in [1/2, 3/2] with s_*
  the quadrature's surface node `setup%x(n_s+1,j)`; 1 elsewhere. Public, self-contained (s, i, last, s_*, aligned
  weight) so that the IL closure can call it. Proposal for the full-GR session: their deferred sub-cell rule
  (fullgr_qnm_lane3_2.md:48-49) is this function; potential_qnm_mod.f90:310-321 would call it with its own fluid
  flag and the surface of its `surface_fitted_quadrature` (:103), and the function would then move to the common
  owner (qnm_tensor_grid_mod or perturbation_grid_mod).
- Diagnostics: strong-form Euler rows with j d_A delta Omega when Omega > 0 (:457-460, field jets of delta Omega
  set to zero outside the fluid); term-scaled rows 3 and 4 after the local solve (`row_defects`, :543; the
  neutral solver's measure, axisymmetric_neutral_mod.f90:695-698, with displacement and metric parts summed before
  the modulus) as `local_rows`; node count on every ray (`ray_nodes`, :389; `radial_nodes` unchanged).
- Wrong variant (check 6): `fixed_rotation` keeps delta Omega = 0 and solves rows 3, 7 with `maps%inverse_fixed`
  (:532; axisymmetric_fluid_rows_mod.f90:276-283).
- Procedures added: `surface_source_weight` (search `rg -n 'surface_weight|density_response_weight|aligned'
  src`; nearest bodies: the aligned test of potential_qnm_mod.f90:315-319 and stationary_f_mode_mod.f90:413-419,
  both node-aligned only). Arguments added in place: `fixed_rotation`, `row_defects`, `local_rows`, `ray_nodes`.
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
is a discretisation effect of the same size as the 3b floor, not resolved radiation. Incoming phase at delta 1e-2
flips it exactly (201: -1.44e-5, 401: -2.89e-6). At 401 |Im|/Re = 2.9e-6 < 6e-6 = 3x the 3b floor, so the decay
sign is not barred (ruling 4); same at 201 (1.44e-5 < 1.68e-5). Rows 3, 4 after the local solve (delta 1e-2):
5.1e-15, 3.0e-16 (201), 4.2e-15, 4.0e-16 (401), bar 1e-8: PASS. Reduced residual <= 1.3e-14. Global baryon ratio
9.4e-7 (201), 1.2e-7 (401). Euler rows interior 6.5e-2 at every axis ratio including 1 (3b (8,0): 5.1e-3): the
(5,3) radial content (j <= 5), not rotation. TT ratio 6.7e-4 / 2.1e-3 (201 / 401) at delta 1e-2, 6e-12 at axis 1.
Costs: CI binary 97.6 s, 0.85 GB; 401 run 414 s, 2.97 GB peak (4 backgrounds, 5 roots, 6 refusals).

## Neutral solver recomputed (ruling 7, trials (5,3), MDIV 41; existing binaries, scratch namelists) [M]

`test_m0_radial` (2b roots) and `test_m0_rotating` (deltas 1e-2, 5e-3, 2e-3; variants on, refusals off), built
from this tree (neither depends on the closure). 401: 2b root 2.590574999988e15; rotating roots 2.583345068606e15
(axis 0.99), 2.587073907225e15, 2.589338224766e15; delta -> 0 extrapolant 2.590847769793e15, offset +1.053e-4 from
its 2b root; axis 0.80 root 2.458308971187e15; at the 0.99 root lambda 6.2e-10, rows 3, 4 4.0e-16, 4.5e-16, lowest
three eigenvalues 6.2e-10, 0.5092, 0.6692; 20/20 passed, 208 s, 0.37 GB. 201: 2b root 2.589990515056e15; rotating
2.582286698336e15 (0.99), offset -6.84e-5; axis 0.80 root 2.457534184574e15; 93 s, 0.20 GB. The pre-EOS-tail
401 values (2.583345149e15, 2.458308956e15) moved by -3.1e-8 and +6.2e-9.

## Axis 0.99: continuation, inertial band, zero of Re(omega_F)^2 (checks 2, 3, 4, 5, 7) [M]

Continuation 1 -> 0.99 at e_c 2.0e15 (201 x 8): overlap 0.999999. Cowling census at that model (60 values of
omega^2 in (0, omega_F^2], nearest Cowling eigenvalue k = omega^2 + mu each; driver `census`): k = 8.75e-3,
1.48e-2, 2.35e-2, 3.26e-2, 4.46e-2, 5.14e-2, 6.06e-2, 7.76e-2, 9.01e-2 (overlap with F <= 1e-5; all below 4
Omega_e^2 = 0.119: the inertial band), then 0.171 and 0.235 (overlap <= 3e-7), then nothing up to omega_F^2 =
0.517. k_min = 8.75e-3, so the window lies below k_min/2 = 4.4e-3 (ruling 3).
Approach (201): e_c 2.0e15 in steps of at most 3 % toward the secant zero (13 roots, no halving needed; the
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
lane-3 size (6.4e-3 in Re omega at 201, i.e. about 5e-3 in e_c) would leave a 401 gap above 2.9e-4; the measured
2.6e-5 excludes it. With check 1's delta -> 0 offset (3.5e-4 -> 1.1e-5, 32x), order >= 1.8: PASS; no 801 run.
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
Costs: 201 scan 13 + 5 roots plus census; 401 refine 573 s, 2.99 GB, 5 roots (3-4 Muller iterations each) plus
the neutral solve and the incoming root.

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
0.4385, 0.4029, 0.3658. So the variant's zero at axis 0.80 lies below 2.0e15 (its zero at 0.85 is near 2.01e15),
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
