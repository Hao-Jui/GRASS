# Testing & Quality Harnesses

GRASS is a single-binary Fortran research solver with no network surface,
no database, no UI, and no deployment pipeline. The harness inventory
below reflects that scope: web-service-flavoured categories (E2E, canary,
migration, SAST) are explicitly **not applicable by design** and are
listed at the bottom so future readers know they are omitted on
purpose, not by oversight.

## Quick reference

```bash
# Full suite (unit + integration + regression)
ctest --test-dir build --output-on-failure

# Single test
ctest --test-dir build -R test_eos --output-on-failure
```

CI runs the full suite on every push to `dev` / `main` in three
configurations (release, debug, sanitizer); see
[`.github/workflows/ci.yml`](../.github/workflows/ci.yml).

---

## Test harnesses

### Unit (`tests/unit/`)

Isolated correctness checks for individual modules. Each test is a
standalone Fortran program that calls a fixed API and reports
pass/fail per assertion via `tests/unit/test_utils.f90`.

| Test | Target | Notable assertions |
|---|---|---|
| `test_ad` | `ad_mod` (dual-number AD) | derivative chain rule, log/exp consistency |
| `test_brent` | `brent_mod` (1D root find) | bracketing, convergence, edge cases |
| `test_eos` | `eos_mod` (PCHIP EOS) | round-trips at 1e-10, `pe_at_h` consistency at 1e-12, dual derivative vs FD at 1e-4, table-edge stability |
| `test_spectral` | `spectral_hub_mod` | basis orthogonality, derivative recovery |
| `test_spline` | `spline_mod` | knot-by-knot interpolation, end-condition handling |
| `test_interp` | `toolkit_mod` `interp` | TOV-like non-uniform nodes, offset uniform grid, uniform grid from zero |
| `test_gh_moments` | `gh_moments_mod` | Kerr/Schwarzschild, GH signs and units, nonzero B2, QR fit sensitivity, invalid inputs and rank failure |
| `test_assertions` | `test_utils` | the near helpers and `max_or_nan` fail on NaN and infinity; judge a maximum of errors through `max_or_nan([ ... ])`, because `max` and `maxval` drop a NaN |
| `test_regression_gate`, `test_physical_f_mode_gate` | the two shell gates | NaN, infinity and overflow in their fields, three-digit exponents, refusal paths |
| `test_gh_binding` | GH parameter wrapper | scalar-field refusal and clearing stale outputs; retained test name after the pure Fortran port |

Run individually: `./build/tests/test_<name>`.

### Neutral components (`tests/neutral/`)

Run `ctest --test-dir build -R 'test_neutral_|test_stationary_metric|test_axisymmetric_fluid_rows|test_m0_tangent|test_m0_radial|test_m0_rotating' --output-on-failure` or
`make test-neutral`. These programs link the same CI library as existing tests;
the standard unit target and CI include them.

| Test | Coverage |
|---|---|
| `test_neutral_trial_functions` | 265 checks. For the m=2..5 shifted Jacobi scalar trials: closed-form q_0 and q_1 values, centre/axis/parity, both directions of span equivalence with the SF Eq. 94 monomials and flat radial orthonormality at (16,3) (1e-12), finiteness at r=4 with orders (16,16), invalid input. For m=0, the same span and orthonormality checks, centred differences of both slopes and finiteness at r=4 with orders (16,16). Reports, unbarred, the largest degree finite in each basis at the last stationary grid node r/r_e = SMAX/(1-SMAX) (`FINITE_RANGE`). |
| `test_neutral_energy_projection` | C33 against direct azimuthal integration, nonsymmetry, basis changes, vacuum and zero-frequency refusal |
| `test_neutral_continuation` | Signed generalized eigenvalue, physical weighted normalization/overlap, untracked null rejection, dependent trials, complex pairs and branch loss |
| `test_neutral_derivatives` | Existing stencil on spherical nonradial data for uniform, Legendre and Chebyshev grids, including the small-grid path; repeated initialization, resized sound-speed storage and repeated cleanup |
| `test_stationary_metric` | 69 checks: Newtonian harmonics m=2..5, flat/curved conformal Ricci identity, canonical Euler inversion, analytic velocity gradients, normalization and invalid/resonant inputs |
| `test_axisymmetric_fluid_rows` | 54 checks: m=0 fluid rows (record m0_general_omega.md:124-131) against the Wolfram reference `tests/reference/axisymmetric_fluid_rows.ref` (`wolfram/egal_m0_fluid_rows.wl`) at complex s; s=0 reduction to the scaled paper rows with h from potential variations; flipped-dragging and dropped-flux discriminators; nonrotating and near-zero-density points; NaN/Inf refusal |
| `test_neutral_dispatch` | Active 2D requests and refusals; RP neutrality unavailable; complete HC shooting ignores inactive neutral settings and matches ordinary HC output exactly; malformed, wrong-EOS, wrong-m, zero and nonfinite continuation references; untagged and m=0-tagged m>=2 references |
| `test_m0_tangent` | 19 checks (`tests/neutral/m0_tangent.nml`, record `records/neutral/m0_tangent.md`): MPA1 nonrotating and uniformly rotating backgrounds converged to `neutral_equilibrium_tol`; frozen-state residual at the fixed point in the solver norm; central-difference tangent J annihilates the equilibrium-family tangents (central enthalpy, axis ratio) with the parameter derivative at fixed state exactly zero; frozen-angular-velocity discriminator; zero, NaN and too-small steps; spherical refusal of rotation; residual leaves the solver state unchanged |
| `test_m0_radial` | 21 checks (`tests/neutral/m0_radial.nml`, record `records/neutral/m0_radial.md`): N=1 K=100 polytrope, 401x41, nonrotating backgrounds below, near and above the maximum mass; the metric + Euler rows of the radial system have a one-dimensional kernel equal to the equilibrium-family tangent, and none without the r_e unknown; R_d against centred h_center differences of the surface-truncated solver baryon integral (the full-grid `mass_radius` gap is printed); fixed-s discriminator; R_d root at the baryon-mass maximum of the solver sequence; refusals of rotation, non-GR, non-finite, off-surface, phase-transition and zero or singular normalisation inputs |
| `test_m0_rotating` | 22 checks (`tests/neutral/m0_rotating.nml`, record `records/neutral/m0_rotating.md`), about 60 s: N=1 K=100 polytrope, 401x41, displacement trials (3,1); branch continued from the 2b radial solution c_s^2 delta beta/beta to the root of lambda at axis ratio 0.99 (root and gap to the 2b root printed; the delta->0 extrapolant bar runs once with three deltas); every row defect at that root (pointwise baryon and Delta j, GMRES true and implicit residuals, projected Euler rows, projected null); Delta j dropped leaves a kernel away from the neutral point; uniform delta Omega root at axis ratio 0.8 (separation printed); angular-momentum guard on a rigid and a manufactured j-constant point; refusals of non-GR, differential rotation, realistic tables, phase transitions, non-finite input, a lost branch, non-converging metric response and a nonrotating background; the m=0 entry returns the direct residual bitwise |
| `test_qnm_pointwise` | 175 checks, under 1 s, pointwise only: full-GR reduced metric rows (`src/qnm/qnm_metric_rows_mod.f90`) and IL potential closure (`src/qnm/potential/potential_closure_mod.f90`), record `records/qnm/fullgr_qnm_lane1.md`; conformal identity h = 2fg at complex lambda, m = 0, 2, 3 (dR, Lorenz C, its gradient, grad h; bar 2e-11); 9 cases against `tests/reference/qnm_pointwise.ref` (`wolfram/egal_fullgr_pointwise.wl`): dR, C, grad C, grad h, pure-gauge C = L1 z, Q, F, delta u, delta rho, delta p, delta(T-gT/2), R30 flux and terms, kappa^2, s (relative 1e-12); Q.M = q, Omega = 0 Q = q/s, Q against the stationary Euler matrix (printed); admission refusals and kappa^2 two ways; reflection parity; wrong variants (lambda -> -lambda, dropped t-phi jet, Q^ba flux); refusals of non-finite, H <= 0, K <= 0 and inadmissible input |
| `test_qnm_tensor_grid` | 86 checks, about 6 s, 0.3 GB: full-GR tensor grid and band assembly (`src/qnm/qnm_tensor_grid_mod.f90`), record `records/qnm/fullgr_qnm_lane2.md`; (q,p) angular matrices exact on sin^q mu^p G(mu^2) (bar 1e-11) and bitwise equal to the grid's at (m,0); sector parity of the node block (exact zeros at mu = 0, mirror identity 1e-13, frame inverse); flat outgoing pure gauge h = 2 grad grad (h_2^(2) Y_2m), m = 0, 1, 2, residual decreasing 201 to 401 (r > r_e/4) and the regular j_2 solution near the centre (201 to 401 decrease at two frequencies; node-2 rounding floor <= 1e-8 at 801 in the ladder); outer sixth-difference row against the reduced rows; wrong variants (incoming h_2^(1), axis power on C_++ at the centre and on h_tt); manufactured solve through `solve_band_system` at 201 x 3. Argument `ladder`: 801 points, n_mu 8, the 401 x 8 solve and the strongly damped G-INC report |
| `test_potential_qnm` | 23 checks (`tests/qnm/potential_qnm.nml`, record `records/qnm/fullgr_qnm_lane3.md`), 0.83 GB with `MallocLargeCache=0`: IL potential QNM solver (`src/qnm/potential/potential_qnm_mod.f90`, shared driver `src/qnm/qnm_mode_mod.f90`) on the nonrotating N=1 K=100 polytrope, e_c = 2.0e15, 201 x 6, m = 2 even sector, trials (8,1), half weight of the density-response jump at the aligned surface node (static-tide convention); `ci` and `root` use the seed in arguments 6–7 when present and otherwise use `start_omega`. Use `survey` for seed-free root finding. `ci` checks Cowling convergence when `cowling_start` is supplied. The l=2 f-mode is checked against the 1-D reference at the F1 bars (Re 1e-3 plus the background allowance, Im 0.1; twice the measured 201 x 6 gaps is below them); reduced-system residual 1e-8; refusals of lambda = 0, non-finite input, inadmissible real s, phase transitions and scalar-tensor theory. Ladder modes (root, mirror, variants, damping, surface) by argument |
| `test_potential_qnm_rotating` | 25 checks (`tests/qnm/potential_qnm_rotating.nml`, mode `rotating_ci`, record `records/qnm/fullgr_qnm_lane4.md`), about 40 s, 0.83 GB with `MallocLargeCache=0`: exact check of the surface cut-cell weights (`surface_cell_weights`: a linear source integrates exactly to the surface for t = 0, 1/4, 1/2, 3/4, 1-1e-6 and an aligned surface; the t -> 1 limit differs from the aligned rule at the next node by -(1,-2,1)/2; refusals outside the last fluid cell); rigidly rotating N=1 K=100 polytrope at e_c = 2.0e15, axis ratio 0.99, 201 x 6, m = +2 retrograde f-mode from the measured Omega = 0 root: converged, reduced residual 1e-8, admission margin positive and real projection admitted, Re omega below the Omega = 0 root, Re and Im within twice the measured gaps (7.2e-4, 7.3e-4) to the 401 x 8 root; refusals of a real frequency inside the excluded band and of lambda = 0 on the rotating model. Ladder modes (cutcell, limitcell, rotating, single, conjugate) by argument |
| `test_displacement_qnm` | 25 checks (`tests/qnm/displacement_qnm.nml`, record `records/qnm/m0_displacement_qnm.md`), about 130 s, 0.83 GB with `MallocLargeCache=0`: m=0 displacement closure on the shared QNM bodies (`src/qnm/quasiradial/displacement_qnm_mod.f90`), nonrotating N=1 K=100 polytrope, e_c = 2.0e15, 201 x 6, even sector, polar displacement trials; l=2 content (trials (8,1) without the l=0 family) from Kelvin -> Cowling root -> real scan -> Muller against the 1-D reference at the F1 bars (Re 1e-3 plus the background allowance, Im 0.1); reduced-system residual 1e-8; radial F (trials (8,0), real scan, no sign change of xi^r) against the Chandrasekhar sigma_F^2 (CI bar 2.3e-3 = twice the 201 x 6 gap; 1e-3 at 401 in the ladder) and |Im omega|/Re omega <= 5e-4; Cowling self-check (mu + omega^2 constant); wrong variants (matter off, incoming phase, Gamma1 = 5/3 in row 7); refusals of lambda = 0, non-finite omega and start, overflowing output, rotation, scalar-tensor theory, phase transitions and trial sizes above 16 |
| `test_m0_rotating_qnm` | 28 checks (`tests/qnm/m0_rotating_qnm.nml`, record `records/qnm/m0_rotating_qnm.md`), about 100 s, 0.85 GB with `MallocLargeCache=0`: m=0 displacement closure with uniform rotation, N=1 K=100 polytrope, e_c = 2.0e15, 201 x 6, full trial set (5,3); axis-1 F root from the stage-3b radial root, then axis ratios 1 - delta (delta = 2e-3, 5e-3, 1e-2) each continued from the previous root with the (b, Omega-hat) overlap >= 0.9; linear delta -> 0 extrapolant of Re(omega)^2 against the axis-1 root (CI bar 2.3e-3; 2.71e-4 at 401 in the record); no sign change of xi^r on any ray; pointwise rows 3 and 4 after the local solve <= 1e-8 and reduced residual <= 1e-8 at axis 0.99; Im omega / Re omega outgoing and incoming (decay sign barred only above three times the nonrotating floor 5.6e-6); angular family shares (`trial_family_norms`) at axis 0.99: the l = 0 or l = 2 trials alone classify as their family, and on a mixed l = 0 + l = 2 vector the l = 0 share equals the trial Gram ratio rho/(rho+sqrt(rho)) to 1e-6 while raw coefficients (wrong variant) pick l = 2; refusals of lambda = 0, differential rotation, scalar-tensor theory, non-finite background, the l-sector subset with rotation and rotation on an unflattened background |
| `test_qnm_block_sweep` | 25 checks, about 9 s, 1.4 GB: one-node block-banded assembly (`assemble_qnm_metric_band` with `blocks`, `src/qnm/qnm_tensor_grid_mod.f90`) and `solve_block_system` (`src/perturbation/perturbation_grid_mod.f90`), records `records/qnm/qnm_blocksweep_falsifier.md`, `records/qnm/qnm_block_assembly_smodel.md`; vacuum operator 201 x 6, band versus blocks (row scale, status, residual, rcond, solution gap) for three, one and zero right-hand sides, partitions grouping radial nodes refused by the assembler; coefficient form A0 + lambda A1 + lambda^2 A2 of the vacuum operator (`quadratic_block_terms`, degree guard 1e-12, agreement at lambda = i omega 1e-12) and a cubic matter block refused by the guard |
| `test_qnm_sampled_roots` | 28 checks (`tests/qnm/qnm_sampled_roots.nml`, band pins from the shifted Jacobi basis, `records/perturbation_layout_2.md`), about 165 s, 0.22 GB: sampled matrix model of the projected pencil (`sampled_qnm_roots`, `src/qnm/qnm_mode_mod.f90`), record `records/qnm/qnm_block_assembly_smodel.md`; known answers of a polynomial pencil (seeded, window, circle rules, 1e-12); nonrotating N=1 K=100, e_c = 2.0e15, 201 x 6: seeded model against Muller from the CI harness seeds (IL l = 2 f-mode, displacement radial F, 1e-9); IL band [1.2, 5.2] without a seed: every certified root a pinned Muller root (1e-9) and the two roots the true evaluation resolves to 1e-10 found; incoming-phase model misses the outgoing root (1e-6); refusals: window containing lambda = 0, refused band, degree 1, non-finite samples, disk around the IL pole at lambda = 0 (Laurent test) |
| `test_qnm_band_survey` | 32 checks (`tests/qnm/qnm_band_survey.nml`), about 29 s, 120 s timeout. Nonrotating N=1 K=100, e_c = 0.89164e15, 201 x 6, [0.3, 5.0]. The preferred (8,0) set and the rational search stage complete the band (33 samples, no fallback window, 39 survey calls) with zero floor calls. Checks F–H2 against independent shooting (2e-3 in Re omega) and the pinned dev survey forced to (8,0) (1e-9 complex relative), with pole and equator node counts. Exercises empty and non-finite bands, Gram cutoff and fallback at equality, a failed certificate at 1e-30, an exact-frequency cache check, conditioning refusal and singular LU refusal. Synthetic real and imaginary candidates exercise local floor retries and recording a failed stencil. The window-rule probes run with `rational_search = .false.`. Affine and quintic pencils on [1, 2] exercise degree 6 and degree 12 with 8 and 14 search calls. A 2 x 2 rational probe diag((omega-z_k)/(omega-p)) on one window of [1, 2]: the defaults return both zeros within 1e-12 without fallback in at most 49 samples; `rational_max_level = 0` falls back and the window rule returns both; the barycentric spectrum of its exact three-node form equals the arrowhead zggev pencil to 1e-10. Unit surface weight must move Re omega of F by more than 2e-3 relative. [Speed step 3](../records/qnm/qnm_survey_speed3.md), [rational stage](../records/qnm/qnm_rational_impl.md) |

Saved `m=0` coefficient references must carry `# trial basis: m=0 shifted Jacobi v1`, and m>=2 references
`# trial basis: m>=2 shifted Jacobi v1`.
Regenerate references with the current solver if the tag is absent or unrecognised.
`test_neutral_dispatch` exercises acceptance and the absent- and wrong-tag refusals.

The band survey can run on its own. See the
[shifted Jacobi validation and rotating survey comparison](../records/qnm/m0_orthogonal_basis.md)
for the conditioning, floor and root-identity measurements.

```sh
ctest --test-dir build -R '^test_qnm_band_survey$' --output-on-failure
make test-qnm-band-survey
```

Physical benchmarks run separately:

```sh
ctest --test-dir build -R '^physical_f_mode_' --output-on-failure
make test-neutral-physical
```

The existing polytrope generator supplies the fixture EOS. Five physical tests
evaluate the N=1,m=3 operator at recorded Newtonian and relativistic neutral
backgrounds, central mass-plus-neutral SHOOT_2D, a large-trial normalization
regression and surface rejection. The latter uses the passing 2D m=3 model
with test-only `neutral_conservation_tol=0.019`; the wrapper asserts that
continuity passes while the surface residual exceeds this tolerance. The
ordinary model keeps the production tolerance of 0.05. A further row,
`physical_f_mode_reject_nan_benchmark`, requires the driver to fail on a NaN
benchmark tolerance. The wrapper rejects non-finite result and residual lines,
on completed runs and on expected refusals. Fixtures create
the EOS and output directories. Tests use one BLAS thread and serial execution.

Only the m=3 reduced branch is benchmarked to the selected acceptance standard;
m=2,4,5 differ from the SF98 tables by 5-8 %; closed 2026-11-14 as a literature-level
uncertainty, not a code issue (records/neutral/m45_gap.md). m=0 is deferred.
See [physical results and limits](../records/neutral/physical_fmode.md).
The Wolfram checks are `verify_neutral_projection.wls`,
`verify_stationary_euler.wls` and `verify_sf_velocity_discriminator.wls` under
`wolfram/`; run through an RSS watchdog. The last check explicitly distinguishes
the literal printed SF forcing from the independently derived covariant Euler
equation; its discrepancy is documented, not silently treated as a code bug.

### Integration (`tests/integration/`)

End-to-end equilibrium solves driven from program entry, with reference
output gated by `tests/check_regression.sh` at **1e-4 default relative
tolerance** against `tests/reference/test_<name>.ref`.

| Test | Configuration |
|---|---|
| `test_gr_uniform` | GR + uniform rotation, MPA1, SDIV=401, MDIV=41, r_ratio = 0.7 |
| `test_gr_constj` | GR + constant-J differential rotation |
| `test_gr_uryu` | GR + Uryu rotation law |
| `test_st_uniform` | Scalar–tensor + uniform rotation, r_ratio = 0.7, B = 30, mphi = 0.2 (scalarized, near-GR mass) |
| `test_st_spherical` | Scalar–tensor, non-rotating, B = 500, mphi = 0.2 (strong-coupling branch) |
| `test_restart` | round-trip of `Res/res.rst` (writer ↔ reader unit consistency) |
| `test_quasiradial_block` | Nonrotating N=1, K=100 polytrope in OneModel, 201×8 survey. F (0,0), H1 (1,1) and H2 (2,2) within 2e-3 of shooting references, 120 s timeout. |

Scalar–tensor tests compare `Cont/properties_st.dat`; their references omit
the GH moments (undefined with a scalar field) and the slow-rotation moment of
inertia. T/W uses |W| = M_p + T − M with M_p the Jordan-frame matter energy plus
the scalar-field energy. Every integration test runs through
`tests/run_regression.sh`, which deletes the properties file before the solve.

Each test sets its model-specific `eos_file`, `active_theory`, `solver_type`,
`SDIV`, `MDIV`, etc. inside the test program. All test executables link a
dedicated `grass_ci_lib` compiled with `tests/CI/para_panel.f90`; production
executables continue to use `src/para_panel.f90`. The frozen CI panel pins
shared defaults, including `r_ratio = 0.7`, that are otherwise easy to inherit
silently from a production run configuration.

### Regression gate (`tests/check_regression.sh`)

Reads each numeric line from a reference `.ref` file, finds the corresponding
label in `Cont/properties.dat`, and fails if relative error exceeds **1e-4**
(4 significant digits). Only the first field after `=` is compared with the
reference. NaN, infinity or overflow in any field of a referenced line fails,
and three-digit exponents (`1.0+150`) are read in full; lines without a
reference are not checked. A trailing `tol=<value>` documents a field-specific
override. Constant-J `M4/M^5` uses `2e-4`, bounded from same-case observations
of `1.18e-4` on macOS, `1.20e-4` on Linux CI, and `1.91e-4` from the historical
hard-coded fixture on macOS. All other constant-J fields retain `1e-4`.
Catches reintroduced solver bugs and silent EOS-table changes. The gate is
invoked automatically by every integration test via CTest.

### Runtime config overrides (`GRASS_TIMING`, `GRASS_E_CENTER`)

The integration tests also pin two runtime-overridable knobs:

- `e_center` default-branch literal (`src/core/starting_model_mod.f90`),
  pulled from `e_center_default` in `src/para_panel.f90`.
- `timing` flag (`src/para_panel.f90`).

Both are now read at startup from environment variables in
`apply_runtime_overrides` (called from `initialize_theory`):

| Env var | Effect | Accepted values |
|---|---|---|
| `GRASS_TIMING` | overrides `timing` | `0/1`, `true/false`, `yes/no`, `on/off`, `t/f` |
| `GRASS_E_CENTER` | overrides `e_center_default` (cgs g/cm³) | float literal, e.g. `0.8e15` |

`tests/CMakeLists.txt` sets `ENVIRONMENT "GRASS_TIMING=0;GRASS_E_CENTER=0.8e15"`
on every integration test. Together with the dedicated CI parameter panel,
this keeps CTest independent of production run settings without source
patching.

Manual examples:

```bash
GRASS_TIMING=1 ./build/grass                    # profiling run
GRASS_E_CENTER=1.0e15 ./build/grass             # different central density
ctest --test-dir build -R test_gr_uryu          # baseline (env set by CTest)
```

---

## Quality harnesses

### Lint / static analysis

`gfortran -Wall -Wextra -Wno-maybe-uninitialized` is enabled by the
debug and sanitizer presets. There is no separate lint pass; the
compiler's diagnostics are the gate.

### Type checking

Fortran is statically and strongly typed at compile time; no separate
type-check step is needed.

### Sanitizers

The `sanitizer` CMake preset enables AddressSanitizer + UndefinedBehavior
sanitizer. CI runs the full unit + integration suite under sanitizer
on every push (with `test_brent` excluded due to a gfortran-runtime
ASan crash — see commit `d5e8ac3`).

### Coverage

Not currently enforced. `gfortran -fprofile-arcs -ftest-coverage` plus
`gcov` produces line coverage if needed; treat it as ad-hoc.

---

## Performance harnesses

There is no recurring perf gate in CI today. One-shot microbenchmarks
have been written to support specific perf-audit questions and live
under `.omc/research/` as research artifacts (not regression gates):

- `.omc/research/bench_dgemm_stack.f90` — wall-clock evidence for the
  proposed batched-derivative-DGEMM speedup. Used to verify the
  audit's speculation; the optimization was *not* adopted, so this
  file remains as methodology reference only and is not run by any
  automation.

If a recurring perf gate is needed in the future, a microbench should
be promoted to `tests/perf/` and wired into CTest with a tolerance-
gated baseline (same pattern as the integration regression).

### Production timing breakdown

`src/para_panel.f90 :: timing = .true.` enables in-binary CPU-time
buckets that print every 5 outer iterations and then early-exit:

```
precompute avg over 5:
  bessel              5.40e-06
  first_deriv_s       4.96e-04
  first_deriv_m       6.19e-03   ← summed across BLAS threads
  …
get_all_targets avg over 5:
  precompute        1.06e-02
  build_source_terms 3.56e-03
  …
```

Note: cpu_time is the *sum* across all BLAS-internal threads. With
OpenBLAS at default thread count, the CPU/wall ratio for these buckets
is roughly 3–6×; divide by that ratio to recover wall-clock impact.

Integration tests force `GRASS_TIMING=0` so the solver runs to
convergence regardless of the source default; for profiling, set
`GRASS_TIMING=1` in the shell before invoking the binary.

### Audit reports

- `.omc/research/theory_perf_audit.md` — ranked-recommendation perf audit.
- `.omc/research/theory_perf_audit_evidence.md` — wall-clock-vs-cpu_time
  evidence pass on top recommendations.

---

## Categories not applicable to GRASS

These appear in production-codebase checklists but have no analogue here.
Listed so the omission is explicit:

| Category | Why not applicable |
|---|---|
| End-to-end (Playwright / Cypress / Selenium) | no UI |
| API contract tests | no HTTP / RPC surface |
| Database integration | no persistent store |
| Dependency audit (npm audit, pip-audit, …) | system-library deps only (BLAS, LAPACK, FFTW); no package manifest |
| SAST / semgrep / CodeQL | no untrusted input, no network surface, no auth code |
| Load / stress tests | single-threaded by design (no parallelization, per CLAUDE.md) |
| Smoke test post-deploy | no deploy pipeline |
| Canary gate | no rollout |
| Migration dry-run | no schema |

---

## Test minimum-viable set (what we run on every CI push)

- Unit (5 tests) ✅
- Integration (6 tests) ✅
- Regression gate (1e-4) ✅
- Sanitizer build (ASan + UBSan) ✅
- Compiler-warning gate (`-Wall -Wextra`) ✅

This satisfies the "minimum viable production set" for a research-HPC
codebase: correctness + boundary contracts + reintroduction protection.
