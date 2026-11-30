# One-route landing: GREEN_NODAL retired, stop 1e-9 (2026-11-29)
Base 25481d9. Commits c037c55 (retire), 9ba0376 (static tide refusal), 2443679 (test backgrounds), 6699239 (stop 1e-9),
a1f4f6c (re-pins). Evidence `one_route_landing_evidence.tar.zst` (+ md5): ctest/time logs, census diff, scripts.
- Removed: `green_rho`, `green_multipole`, `green_bessel`, `is_massive_scalar`, `transformed_scalar` (-> `has_scalar`)
  in spin_integration_mod; `bessel_even_tables` (toolkit_mod); workspace `mr_cache`, `besseli_cache`, `besselk_cache`,
  `wfac_cache`, `rad_left_rho`, `rad_right_gama`, `rad_ratio_s`, `rad_ratio_g`, `proj_work`, `mphi_tran`; nodal SACRA
  export, nodal analysis columns 1-5, PCHIP surface enthalpy, regridded perturbation background, GR sphi Green integral
  (sphi = 0, target 0); arguments `potentials` (surface_fitted_quadrature, surface_product_points,
  prepare_stationary_surface), `structural` (prepare_eos_product_rule). Search `rg -n "green_rule|GREEN_CELL|
  GREEN_NODAL" src tests`: only the test name test_green_rule; `rg` of every removed name in src, tests: 0 hits.
- Added: `save_vacuum_green_state` (tests/unit/test_utils.f90; all-zero state via `green_state_save`,
  green_evaluation_mod.f90:49); test-local `solve_sphere`, `green_profile`, `place_zero`. Local panel: drop
  `src/para_panel.f90:29-30`.
- [M] Result-neutral: the 12 census-failing tests after 6699239 print every census line identically (wall fields aside).
- Static tide: grid without its Green state -> NEUTRAL_BAD_INPUT, 'No Green representation of the equilibrium on the
  current grid' (test check 'density moments' -> 'Green representation'). Surface moments: N1 sphere 241 x 41, e_c
  2e15, nodes s_gp(1:241:10), crossing node 30 -> 52 of 61 (outside the star); no tolerance changed. test_green_rule:
  nodal comparisons, export-refused row removed. check_nonradial_block.sh skips `#` reference lines.
- [M] Adjacent, not fixed: green_evaluate error-stops (cell_green_mod.f90:735, 'EOS knot crossing lost its bracket')
  at a point one ulp below a solver node inside the fluid (test node s_gp(26) - 1.4e-17 on an N1 201 x 41 sphere).
## Pins old -> new
- static_tide_refined k2 0.07389064602903268 -> 0.07389074330735244.
- potential_qnm_survey Re 1.661767117567208, 2.486394228881641, 3.573723491445544, 4.858008543547576 -> 1.661449353383398,
  2.485943273920654, 3.573146213101641, 4.857194473043513 (Im in the nml); _rational within 6e-8 of these.
- Dirac F 0.72532678322077315 -> 0.72519354888621101, H1 3.5735433373131706 -> 3.5733895708711212, unstable growth
  0.15252344541140481 -> 0.15311684314626034 (+0.39 %, no known-answer check); loose drift vs new F 2.6e-7 (bar 1e-6).
- nonradial_block 22/22 lines (l=2 f 2160.657857 -> 2160.244681 Hz); _rotating 31/39 (l=2 1839.791106 -> 1840.337102).
- quasiradial_block_rotating Equator Omega 347.659 -> 347.494472599 Hz.
- GH gr_uniform M2 -1.177375396 -> -1.177215333, S3 -1.324182758 -> -1.323843580, M4 3.075674685 -> 3.075081814;
  gr_constj S3 -5.353149296e-2 -> -5.345708066e-2, M4 -3.170574375e-1 -> -3.171006548e-1; gr_uryu S3 -2.228922919e-1
  -> -2.228659578e-1, M4 -6.741459713e-2 -> -6.676358897e-2 (about 1 %, no known-answer check).
- [M]-from-record OscillationTub N1 2e15 (records/qnm/background_error_split.md:23, il_surface_package_d1.md:6): F
  0.7251934, H1 3.5733890 code: cell +2.1e-7, +1.7e-7 (native +1.84e-4, +4.3e-5); l=2 f 2160.241528 Hz: cell
  +1.46e-6 (native +1.93e-4).
## Cost (ctest --preset release, 6 workers, suite lock)
- [M] Before 25481d9: 75/75, 114.5 s wall, 515.9 s CPU, RSS 2.05 GiB. After a1f4f6c: 74/74, 430.2 s (3.76x),
  1121.2 s CPU, RSS 1.94 GiB. Wall set by test_m0_rotating 87.3 -> 424.9 s; test_m0_radial 32.0 -> 153.6 s.
- Top 10 after (s; before in the evidence): m0_rotating 424.9, m0_radial 153.6, displacement_qnm 54.1,
  nonradial_block_rotating 51.2, qnm_sampled_roots 46.8, m0_rotating_qnm 32.5, neutral_dispatch 32.4,
  quasiradial_block_rotating 31.1, physical_f_mode_fixed_mass 25.9, m0_rotating_nan_baryon 24.7.
