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
