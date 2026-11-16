# Step 3, stage 3b: m = 0 displacement closure on the shared QNM bodies (nonrotating) — 2026-11-16

Opus lane, brief `~/.celephais/briefs/brief_m0_qnm_stage3b_opus_20261116.md` with the continuation "answers to
BRIEF CONCERNS; ACCEPTED, execute" (rulings 1-6 cited as "ruling n"). Branch `dev`, main checkout. Acceptance read
at 45a3e57; execution start HEAD 0f1463d (the commits in between touch records and eos/SR_Lindblom only).
Commits: 425b36a (refactor, byte-identical), 1c7a138 (closure), 678cef8 (CTest row), this record. Labels: [M]
measured here, [P] from code, ASSUMPTION / UNVERIFIED as stated. No shared body was edited.

Outcome. Every barred check passes. l=2 f-mode at 401 x 8: Re 3.28e-5, Im 9.31e-4 relative to the 1-D reference
(bars 1.03e-3, 0.1); the IL closure on the same grid differs by 4.6e-7 (Re) and 4.8e-6 of Im (bar: the sum of
both gaps, 6.6e-5 and 1.9e-3). Radial F at 401 x 8: sigma^2 gap 2.71e-4 (bar 1e-3), |Im omega|/Re omega 2.0e-6
(bar 5e-4, 5.6e-6 at 201), no sign change of xi^r, TT ratio 5e-12. Both converge at about second order from two
points. Byte identity of nine rows against 0f1463d: see check 7.

## Design as built (src/qnm/quasiradial/displacement_qnm_mod.f90, 539 lines)

- Unknowns: the ten helicity coefficients u of the shared layout (`qnm_unknown_index`; m = 0 has three centre
  unknowns) and the coefficients c of the polar displacement trials `make_trial_functions(0, j_max, k_max, polar=)`.
  The closure reads xi^r = r_e zeta^r, xi^theta, d_r xi^r, d_theta xi^theta, the jets fluid row 3 uses (:59-156).
- Pointwise, at every fluid grid and quadrature node (`displacement_point`, :459-500): v^A = lambda xi^A (:475);
  (delta n, delta h, delta Omega) = -maps%inverse (rows 3, 4, 7 at zero fluid unknowns) (:478) with the local maps
  of the rotating neutral solver, moved verbatim to axisymmetric_fluid_rows_mod (ruling 1). Rows 3, 4, 7 contain
  no s, so the s = 0 maps hold at any lambda. Outputs: delta(T - g T/2) by two `trace_reversed_stress` calls
  (real and imaginary delta e, delta p), delta E (`delta_energy`) and lambda delta q_A = rows 5:6 at s = lambda
  minus s = 0 (:488; rows linear in s, the sampling of radial_qnm_mod.f90:118-124), delta Omega.
- The metric enters all of these through values only, so the matter block is built from the unit jets of u with a
  nonzero value (t = 1; :229): -8 pi helicity components of the stress per unit jet. Right-hand side of trial j:
  +8 pi delta(T - g T/2)[psi_j, h = 0]/chi with v^A = lambda psi^A. `assemble_qnm_metric_band(matter_block=)` and
  one `solve_band_system` for all trial columns (:253-262), as potential_qnm_mod.f90:196-238.
- Projection (:274-298): weak form of the meridional Euler rows 5:6 against psi_i^A with weight beta d^3x =
  volume n u^t (axisymmetric_neutral_mod.f90:221 before the move), d_A delta E and j d_A delta Omega integrated by
  parts (boundary term proportional to beta = 0 at the surface): S_ij = sum w [psi_i^A (lambda delta q_A)_j +
  b_i (delta E_j + j delta Omega_j) + dj_i delta Omega_j], b = -(row-3 displacement part)/n, dj = -(row-4
  displacement part) (:279-280; the neutral energy form plus the lambda delta q term). At Omega = 0, j = dj = 0.
  Metric values at the quadrature node: toolkit `interp` on the real and imaginary parts of u along s (ruling 2a),
  h = chi sum_k u_k frame_k with `helicity_frame_jets`.
- Gram matrix: the kinetic matrix T_ij = sum w h u^t g_AB psi_i^A psi_j^B, the lambda^2 coefficient of S
  (:136). mu = smallest-modulus eigenvalue of (S, T) by `smallest_qnm_eigenvalue` (:301). Relabeling
  displacements (b = 0) give mu = lambda^2, never zero at lambda /= 0: no whitening.
- Surface: half weight of delta e at the surface-aligned grid node (:329; the test and weight of
  potential_qnm_mod.f90:315-319, radial_qnm_mod.f90:110-111), from the start (ruling 6). Quadrature nodes are
  interior Gauss nodes. The trial space is smooth, so the stage-3a surface-node near-null (m0_radial_qnm.md:84-96)
  has no counterpart; row 3 only defines delta n, and the perturbation's baryon number is a diagnostic.
- Sectors (valid at Omega = 0 only): l = 2 content = trials (8,1) with the k = 0 (l = 0) family dropped
  (`exclude_monopole`, 19 trials); l = 0 content = trials (8,0) (9 trials).
- Refusals: lambda = 0 before any assembly (:203, NEUTRAL_DEGENERATE); non-finite omega; at prepare: non-GR,
  n_PT > 0, Omega_e /= 0 or r_ratio /= 1, max(j_max, k_max) > 16, n_s and n_mu limits of the IL closure, a fluid
  node whose local maps fail; non-finite S or T returns BAD_INPUT and a NaN value.
- Diagnostics at the root (`solve_displacement_qnm`, :504): eigenvector, metric solution, reduced residual
  |S v|/(|S|_F |v|), band residual and rcond, baryon number |sum beta b c|/sum |beta b c|, the strong-form Euler
  rows 5:6 on the fluid grid nodes (Omega = 0: lambda delta q_A + d_A delta E, d_A delta E from `field_jets` of
  delta E set to zero outside the fluid; RMS of the defect over the RMS of its two terms, interior = stencil
  inside nodes 2..surface, band = the rest), sign changes of Re xi^r on the ray nearest the equator
  (`sign_changes`, extracted from radial_qnm_mod.f90), and `classify_qnm_root` (Lorenz and TT ratios).

## Conventions at the seam

Shared bodies exp(lambda t + i m phi), d_t -> lambda (qnm_tensor_grid_mod.f90:14); fluid rows exp(s t)
(axisymmetric_fluid_rows_mod.f90:12): s = lambda. 1-D reference exp(+i omega t), Im omega > 0 decay
(fullgr_reference1d_4.md:108-109): lambda = i omega; Muller runs in omega. Radial pencil sigma^2 = -s^2 = omega^2
(radial_qnm_mod.f90:25). m0_general_omega.md:85 writes s = -i omega_gen, so omega_gen = -omega. Both references
are in the same code units (M, R = 0.0653598, 0.326034; t0 = 1.2241e-4 s; 0.725193/(2 pi t0) = 942.9 Hz).

## Reuse (called unchanged unless noted)

| Operation | Body |
|---|---|
| grid, helicity layout | `prepare_qnm_grid`, `helicity_powers(0, +1)`, `qnm_unknown_index` (qnm_tensor_grid_mod.f90:31, :49, :210) |
| point geometry, u | `prepare_point_geometry`, `circular_velocity` (stationary_metric_mod.f90:130, :118) |
| EOS state, local 3x3 solve | `prepare_local_maps`, `local_maps`, `background_of`: MOVED from axisymmetric_neutral_mod to axisymmetric_fluid_rows_mod (425b36a), + optional `adiabatic_index` (row-7 dp/de only), + background e, p |
| fluid rows, delta u, delta E | `evaluate_axisymmetric_fluid_rows` (`delta_velocity`, `delta_energy`) |
| stress | `trace_reversed_stress` (two calls, as potential_closure_mod.f90:160-162; ruling 2 d) |
| trials | `make_trial_functions(0, ..., polar=)` at grid nodes and per angular column at the quadrature nodes |
| quadrature | `surface_fitted_quadrature(..., log_enthalpy)`; `uniform_background_enthalpy` at grid nodes |
| unit jets, assembly, solve | `qnm_node_block(unit_jets)`, `assemble_qnm_metric_band(matter_block)`, `solve_band_system` |
| frame, components, chi | `helicity_frame_jets`, `helicity_components`, `outgoing_factor` |
| interpolation | toolkit `interp` on real and imaginary parts (ruling 2a) |
| pencil, root, classifier | `smallest_qnm_eigenvalue`, `muller_qnm_root`, `helicity_field_jets`, `classify_qnm_root` |
| Euler defects | `field_jets`, `angular_derivative_matrices` |
| node count | `sign_changes` (radial_qnm_mod.f90, extracted from `solve_radial_qnm`, 425b36a) |

Procedures added (searches: `rg -n -i 'displacement|local_maps|delta_energy|delta_velocity|interpolate_complex|
muller|smallest_qnm' src tests`, `rg -n 'subroutine|function' src/qnm src/neutral/axisymmetric`):
`prepare_displacement_qnm` (nearest `prepare_potential_qnm`: calls the trials without `polar`, which refuses
m = 0, and builds V jets); `evaluate_displacement_qnm` with contained `grid_point`, `quadrature_point`,
`baryon_number`, `count_radial_nodes`, `euler_defects`, `complex_displacement_point` (nearest
`evaluate_potential_qnm`: V closure through Q^-1 with admission and R30); `displacement_point` (nearest
`evaluate_potential_closure`, `local_response`/`quadrature_response` of the neutral solver: real, s = 0,
four-potential metric; `node_rows` of radial_qnm_mod: circular potentials, nodal unknowns); `solve_displacement_qnm`
(glue around the shared Muller and classifier); `sign_changes` (extracted, not new). Test side: the reference-free
start `start_from_kelvin`/`scan` is a second copy of the harness of tests/qnm/test_potential_qnm.f90:108-162
(ruling 2b). Proposal for the full-GR session: host one real-axis scan beside `muller_qnm_root` when a production
driver needs it. `start_radial`, `first_dip`, `cowling_self_check`, `adiabatic_variant` are test-only.

## Background [M]

GRASS, tailed `neutral_N1_K100`, e_c = 2.0e15, MDIV 21, neutral_equilibrium_tol 1e-12. 201: M, areal R =
0.0653578, 0.3260084 (dM/M -3.0e-5, dR/R -7.8e-5; expected shift 1/2 dM/M - 3/2 dR/R 1.02e-4, added to the Re bar);
401: 0.0653607, 0.3260288 (shift 3.0e-5). r_e = 0.2565. Identical to lane 3's background.

## Check 1 and check 3 [M]

| Row | omega | Re gap | Im gap | iter. | reduced | rcond | Lorenz | TT | Euler int./band | peak, wall |
|---|---|---:|---:|---:|---:|---:|---:|---:|---|---|
| l=2, 201 x 6 (CI) | 1.6617029782 + 8.2227963e-4 i | 1.54e-4 | 3.59e-3 | 3 | 5.3e-13 | 1.35e-6 | 5.46e-4 | 0.561 | 1.7e-4 / 0.94 | 0.83 GB, 128 s (CI row) |
| l=2, 401 x 8 | 1.6615012892 + 8.2010412e-4 i | 3.28e-5 | 9.31e-4 | 2 | 3.0e-14 | 3.67e-7 | 2.37e-4 | 0.560 | 5.8e-5 / 0.98 | 2.93 GB, 68 s |

Gaps |Re d omega|/|omega_ref| and |Im d omega|/Im omega_ref against 1.66144677455 + 8.1934163e-4 i; bars Re
1.10e-3 (201) and 1.03e-3 (401) with the background allowance, Im 0.1: PASS at both. 201 -> 401 ratios 4.70 (Re)
and 3.85 (Im), observed orders 2.23 and 1.95 from two points (no order claim beyond them). Isolation 4.7e11 and
1.7e13; band residual 7.3e-13 and 3.2e-12. Start (no reference used): Kelvin 1.22843 -> Cowling root
1.8833838107 (2 iterations; lane 3's m = 2 Cowling root 1.88339: m-degenerate) -> scan minimum 1.6950 -> Muller.

| Row | omega | sigma^2 | gap to 0.52590521661 | |Im omega|/Re omega | xi^r nodes | Lorenz | TT | Euler int./band | peak, wall |
|---|---|---|---:|---:|---:|---:|---:|---|---|
| l=0, 201 x 6 (CI) | 0.72560166970 - 4.0746e-6 i | 0.52649778305 | 1.13e-3 | 5.6e-6 | 0 | 1.07e-2 | 1.2e-12 | 5.3e-3 / 1.00 | in the CI row |
| l=0, 401 x 8 | 0.72529164808 - 1.4546e-6 i | 0.52604797477 | 2.71e-4 | 2.0e-6 | 0 | 5.28e-3 | 5.4e-12 | 5.1e-3 / 1.00 | 2.90 GB, 70 s |

Check 3 at 401: sigma^2 gap 2.71e-4 <= 1e-3 PASS; |Im omega|/Re omega 2.0e-6 <= 5e-4 and smaller than at 201
(ratio 2.8): PASS (ruling 3). Gap ratio 4.15 (order 2.05, two points). Against the stage-3a pencil at 401x41
(0.52586713468, m0_radial_qnm.md:116): 3.44e-4. Im omega is negative (a growth rate of 2e-6 relative), falls with
resolution. Start: scan of |mu| on 12 real omega in [0.2, 2.0] Kelvin, first dip at 0.648 -> Muller (4
iterations). With G = T, |mu| tracks |omega^2 - sigma_n^2| (0.33 at 0.25, 0.074 at 0.65, 3.2 at 2.46).
Reported, unbarred (continuation): the radial TT ratio 1e-12 shows the exterior l = 0 Lorenz field is pure
gauge (no TT part at the outer node); its Lorenz ratio is 20x the l = 2 one and halves per doubling.
Gram condition numbers (singular values): (8,1) without l = 0: 1.855e14 (201), 1.854e14 (401); (8,0): 8.645e11.
CI bars (lane-3 rule, fullgr_qnm_lane3.md:209-211): l = 2 twice the 201 x 6 gaps (3.1e-4, 7.2e-3) is below the F1
bars, so the CI asserts the F1 bars; radial twice the 201 x 6 gap is 2.25e-3 > 1e-3, so the CI asserts
`sigma_ci_bar` = 2.3e-3 (the first CI run asserted 1e-3 at 201 and failed that one assertion, 24/25; the bar
belongs to 401 by the brief). Radial Im bar 5e-4 asserted at 201 (twice the gap is below it).

## Check 2 [M]

Ruling 5: start-HEAD (0f1463d) `test_potential_qnm` prints 1.6617129003120 + 8.2220572871e-4 i at 201 x 6, the
recorded root (fullgr_qnm_lane3_2.md:31) to its digits, so the recorded IL 401 x 8 root 1.6615020571 +
8.2010808e-4 i (:33) is used, not re-run. Difference to this closure at 401 x 8: Re 7.68e-7 (4.6e-7 relative),
Im 3.96e-9 (4.8e-6 of Im). Bar, the sum of both gaps: Re 6.61e-5, Im 1.87e-3: PASS. At 201 x 6 the two differ by
6.0e-6 (Re) and 9e-5 of Im, so the closure difference falls ~13x per doubling while each closure's gap to the
reference falls ~4.7x: their common error is shared (grid, metric band, background), not the closure.

## Check 4 [M] (401 x 8, l = 2 root, once)

Rows 1:2 (v = lambda xi) and 3, 4, 7 are imposed pointwise by construction. Rows 5:6, the only rows imposed
weakly: strong-form RMS term-relative 5.8e-5 interior (1.7e-4 at 201), 0.98 in the band; the band value stays
~1 at both grids and both sectors; it is not separated from the stencil crossing the zero extension of delta E
outside the star (not attributed). Baryon number of the perturbation 6.3e-15 (l = 2; l = 0: 1.6e-6 at 201,
1.9e-7 at 401). Lorenz ratio 2.37e-4 (5.46e-4 at 201). Reduced residual 3.0e-14 (bar 1e-8).

## Check 5 [M] (CI grid, once each)

Matter off: Cowling root 1.8833838107 (real), Re gap 0.134 = 121x the bar: PASS. Incoming phase from the l = 2
root: 1.6617029782407 - 8.2227963e-4 i, Re equal to 9e-13, Im sign flipped (Im gap 2.0 = 20x the bar): PASS.
Gamma1 = 5/3 in row 7 (grad n unchanged, no entropy force): Muller from omega_F converges in 5 iterations to
omega = -0.58884 i (unstable, real lambda, |lambda| r_e = 0.151); sigma^2 = -0.3467, shift 1.66 = 1660x the
check-3 bar: PASS (the pre-registered one-evaluation fallback was not needed). Cowling self-check (new logic):
(mu + omega^2) changes by 2.4e-15 of omega^2 between omega_C and omega_C(1 + 1e-3), so S = lambda^2 T + const
holds for the Cowling pencil.

## Check 6 [M] (CI)

Statuses: lambda = 0 -> 6 (degenerate); non-finite omega, non-finite start, no finite output (omega = 1e160,
overflowing lambda^2), rotating background (Omega_e = 0.1), scalar-tensor theory, phase transition, j_max = 17 ->
1 (bad input); every value NaN. PASS (8).

## Check 7 [M] (byte identity, once after 678cef8)

Start-HEAD build (git archive of 0f1463d, scratch tree) against `build-qnm3b` at 678cef8, same flags (Release,
-O3 -march=native), each binary run as its CTest row (arguments, working directory, thread variables,
MallocLargeCache=0 for the IL row) under /tmp/GRASS-suite.lock.d, stdout and exit code compared. Rows:
test_potential_qnm (12), test_m0_radial_qnm (27), test_m0_rotating (22), test_m0_radial (22),
test_axisymmetric_fluid_rows (54, ruling 1), test_qnm_pointwise (183), test_qnm_tensor_grid (86), test_gr_uniform
and test_st_uniform (plus Cont/properties*.dat). Result: all exit 0; every differing stdout line is a timing
field (cpu s, "took ... [s]", "Elapsed time"); the two properties files are byte-equal: PASS. The same four
rows of ruling 1 were the quick gate on the refactor candidate before 425b36a (same result). Lane-side cost:
208 s wall in all, peak 0.83 GB (IL row).

## Costs and resources [M] (single thread, VECLIB_MAXIMUM_THREADS=1, 0 swaps everywhere)

| Job | Wall | CPU | Peak RSS |
|---|---|---|---|
| start-HEAD base build, 10 targets, -j 2 | 23.3 s | 36 s | 0.30 GB |
| lane build of the gate targets, -j 2 | 17.1 s | 30 s | 0.29 GB |
| quick gate rows (4), each side | ~140 s | same | 0.20 GB |
| CTest binary `test_displacement_qnm` (201 x 6) | 128 s | 125 s | 0.83 GB |
| driver 401 x 8, l = 0 / l = 2 (one root each, from the 201 root) | 70 s / 68 s | 69 s / 68 s | 2.90 / 2.93 GB |

The suite lock was held by another session's rows (cutcell lane) for part of the lane; rows waited.
Evidence: the disposable driver (`driver_401.f90`, runner) and the row logs stayed in the lane scratchpad; the
numbers above are their key lines. Builds `build-qnm3b/` and the base scratch tree deleted at the end.

## What does not carry to stage 3c

The l-sector trial subsets (`exclude_monopole`) and the Omega = 0 refusal; the strong-form Euler diagnostic
(rows 5:6 = lambda delta q_A + d_A delta E holds only at Omega = 0); the aligned-node half weight (rotating
surfaces cross polar rays between nodes; sub-cell rule deferred, fullgr_qnm_lane3_2.md:48-49); the node count on
the equatorial ray. Carries: the local 3x3 solve, the projection with its j delta Omega b and delta Omega dj terms
(zero here), the kinetic Gram matrix, the seam. Nothing the shared bodies lacked was found.

## Adjacent observations (not acted on)

- Monomial trials: Gram condition 1.9e14 at (8,1) and coefficients that do not decay (|c| of the highest j 0.03-0.17);
  the radial interior Euler defect is flat with resolution (5.3e-3, 5.1e-3), consistent with trial truncation
  (UNVERIFIED: no trial-size run, none registered).
- The l = 0 Lorenz ratio falls at first order (1.07e-2 -> 5.28e-3), the same pattern as lane 3's open item
  (HANDOFF 2026-11-16, 66a3b6f entry).
- UNVERIFIED: Makefile route not built; orders beyond two points; rotating backgrounds.
