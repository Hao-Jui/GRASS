# Displacement survey certification and projection

> Landing status (dispatcher, 2026-11-21): only the matter-block and affine-projection steps (lane commits
> `8757f37`, `3808211`) are on `dev`. The certification reuse step (`6b5de59`: `refine_block_system`,
> `block_inverse_norm_bound`, column-order scaling, `wolfram/qnm_cert_projection_bound.wls`) was dropped by the
> owner: every reuse attempt at 401×8 fell back. The Certification section, the G3 "new" columns and the routine
> rows for `perturbation_grid_mod.f90` below describe that unlanded tree. Walls of the landed tree, measured by
> the dispatcher back to back (loaded host, 1 thread, band 0.3–11.6, 401×8): axis 0.80 142.24 → 102.38 s
> (calls 49/58 → 49/55; sample 53.4 → 37.2 s, certification 81.3 → 58.8 s, preparation 5.9 → 4.5 s; 32/0/0,
> max gap 9.40e-11 of 1e-10, marginal); unstable sphere + rays 59.72 → 51.49 s (47/13 unchanged; 7/0/0, gap
> 1.36e-11). QNM CTests 12/12 on the landed tree. Peak RSS 2.46 GiB (axis).

Base `d7cd8db`, detached `qnm_cert_proj`. The 401×8 comparison uses a band of 0.3–11.6, the rational-stage inputs,
driver, and `compare.rb` from the earlier lane, and the same EOS files for base and new. Costs are loaded-host
measurements with the Celephais lane active. The 60 s figure is a target.

## Matter operator and Schur pencil

`qnm_node_block` gets its frame from `helicity_frame_jets` (`qnm_tensor_grid_mod.f90:187`). At zero displacement
the only stress used by the closure comes from the metric values, so `displacement_matter_block` builds it once
for the polynomial assembly and uses the same frame directly on the pointwise route.

| Model | Raw coefficient infinity gaps A0, A1, A2 | Largest absolute entries A0, A1, A2 |
|---|---:|---:|
| Sphere | 0, 0, 0 | 1.02017e8, 1.95706e3, 1.53746 |
| Axis 0.80 | 0, 0, 0 | 7.61464e7, 1.61300e3, 1.74280 |

The operator dump sums absolute entry differences over each row. The first commit is `8757f37`.

For λ = iω, the grid source is `X_grid^-1 (B0 + λ B1)`. The direct weak form is `D0 + λ² G`. The metric weak form
is `(C0 + λ C1) X_quad I_quad`. The same pointwise stress and weighting kernels provide the coefficients. Unit
vectors passed through `interp` give the interpolation weights. `prepare_survey_trial` caches the arrays for each
trial set. Each evaluation applies the phase scalings and projects with one ZGEMM. The survey search and fit
continue to use the assembled pencil. Commit `3808211`.

Each entry below is a relative Frobenius gap. B, D and C were checked against the pointwise expressions before
enabling the affine evaluator. S compares the enabled affine survey route with the base at a 1e-12 bar.

| Model | ω | B | D | C | S |
|---|---:|---:|---:|---:|---:|
| Sphere | 0.6 | 1.269e-16 | 2.050e-15 | 1.788e-16 | 4.129e-15 |
| Sphere | 3.6456 + 1e-4i | 1.241e-16 | 2.583e-15 | 1.817e-16 | 3.969e-15 |
| Sphere | 10.5 | 1.284e-16 | 5.547e-15 | 1.881e-16 | 3.662e-13 |
| Sphere | 0.3i | 1.291e-16 | 2.657e-15 | 1.875e-16 | 2.571e-15 |
| Axis 0.80 | 0.6 | 1.241e-16 | 3.428e-15 | 2.065e-16 | 4.680e-15 |
| Axis 0.80 | 3.6456 + 1e-4i | 1.248e-16 | 3.052e-15 | 2.102e-16 | 6.308e-14 |
| Axis 0.80 | 10.5 | 1.350e-16 | 3.315e-15 | 2.055e-16 | 2.112e-13 |
| Axis 0.80 | 0.3i | 1.223e-16 | 2.659e-15 | 2.040e-16 | 4.912e-15 |

## Certification

The first evaluation of each candidate follows the base order: factorization, DLACN2, refusal below 64ε, then
the Newton step. The count is returned through `factorizations=` and the factors live in the `rows` paired with
`sample_factor=`. `solve_block_system` adds only the optional `keep_reference`, `reference_rows`,
`reference_factor`, and `report` arguments. The candidate workspace holds the first scaled blocks and LU.

For a later check the code computes `Δ = \|M_k - M_1\|_1` from the two independently row-scaled matrices in the
same real embedding used by DLACN2. If `U ≥ \|M_1^-1\|_1`, the guard requires `η = U Δ < 1/2` and
`(1-η)/(U (\|M_1\|_1+Δ)) ≥ 64ε`. The block LU gives the inverse column squared 2-norms through the Gram
recurrences in `block_inverse_norm_bound`. Cauchy–Schwarz gives `U = sqrt(2N)` times the largest column 2-norm.
DLACN2 estimates the inverse norm from below, so its estimate would give the opposite inequality for this guard.
The exact symbolic check and independent algebra audit include unequal block widths and complex entries.

Refinement uses the first LU on `b_k - M_k x` and checks the relative Frobenius residual against 1e-13, with up
to four corrections. A failed guard or residual check goes through the original fresh solve for the rest of
the candidate. The Newton threshold (`tolerance_min = 1e-10`, or the existing factor of four times a measured
floor) and returned node counts are still governed by `certify` and `survey_node_counts`.

The initial guard-before-refinement order made axis wall rise from 153.59 to 169.73 s. Search fell from 57.00
to 41.53 s, while certification rose from 88.81 to 121.83 s. All 23 refinement attempts reached four sweeps.
The same outcome occurred on five attempts for the sphere. A two-frequency axis probe near 0.59984925 timed
1.429 s CPU for the inverse-norm Gram work and 0.919 s for the refinement. After four corrections the measured
relative residual was 4.371e-13. For its largest measured residual entry, the real part relative to the RHS
norm was 5.080e-14 in the production evaluation and 3.065e-14 with a 128-bit dot product. The production
relative residual stays the criterion. The final order evaluates the bound only after the residual passes.

That order met the axis wall bar. The unstable sphere pair still measured 67.24 → 67.57 s, with CPU
67.18 → 67.16 s. Preparation and sampling saved 4.89 s, and certification added 5.20 s. The next probe
compared the two native scaling scans at 401×8 on the unstable background. All seven row-norm results and all
three scaled block sets were exactly equal. Computing the row maxima by columns took 0.023–0.027 CPU s per
evaluation against 0.038–0.043 s by rows. The same contiguity change sped up two of three applications of the
scales (0.013–0.014 s versus 0.031–0.034 s). The code now traverses columns for both operations, retaining
the original row maxima and each entry's division. The block elimination uses the same inputs and code.

The 201×6 probe moved from 0.6 to 0.600000006, used one correction and zero additional factorizations or condition
estimates, and matched the fresh S to 2.406e-15. The CI assertion is `check_refined_projection`.

The axis 0.80 diagnostic run observed 23 reference-candidate fallbacks, all at the four-sweep limit, with relative
residuals from 4.106e-13 to 1.424e-12. The held-out pair at 0.3i and 0.300000003i also fell back at 5.045e-13.
Thus there were zero bound/fresh rows for the `bound ≤ 1.01 × fresh` comparison on this run. The numerical
comparison at 401×8 axis 0.80 was unexercised. The exact symbolic verification and the fresh-pencil CI check
exercise the bound and reuse logic separately. At the measured 0.92 s refinement and 1.43 s Gram cost per
candidate, enabling more reuse would also require cheaper bound evaluation to repay a single fresh solve.
The final scaling revision reproduced the axis root, factor and certification ledger lines byte-for-byte.

## G1, parity against the base build

The root bar is the larger certification tolerance of each pair. The relative gap is `abs(ω_new − ω_base)/abs(ω_base)`.
The SLy_SRq reference includes both extra roots at approximately `3.438028+0.054767i` and `3.615215−0.056879i`.

| Model | Found/missed/extra | Node mismatches | Incomplete base/new | Selected trial | Max relative gap |
|---|---:|---:|---:|---:|---:|
| Axis 0.80 | 32/0/0 | 0 | 0/0 | (5,2) | 9.39735e-11 |
| Sphere | 6/0/0 | 0 | 0/0 | (8,0) | 2.44763e-13 |
| Unstable sphere + rays | 7/0/0 | 0 | 0/0 | (8,0) | 1.36429e-11 |
| SLy_SRq | 6/0/0 | 0 | 0/0 | (8,0) | 9.17362e-13 |

Axis parity is marginal at 0.940 of the 1e-10 bar. The other three maxima are below 0.137 of their bars.

## G2, metric refusal

| Model | ω | Base rcond | Base status | Survey status after change |
|---|---:|---:|---:|---:|
| Sphere | 5.21548669 + 0.42177955i | 1.253049e-15 | 4 | 4 |
| Axis 0.80 | 4.8590 + 0.2590i | 1.149324e-11 | 0 | Outside G2 |

The base sphere coefficient solve crosses the unchanged `64ε ≈ 1.421e-14` threshold. The quoted axis solve
returns success on base, so the gate exercises the sphere alone. The CTests also cover certification refusal
below `64ε` and unchecked sampling refusal for a singular LU (`test_qnm_band_survey.f90:177,187`).

## G3, counts and time

Each entry is base → new. Calls are sample/certification/floor. Base estimates use the checked-call ledger.

| Model | Calls | LU | Estimates | Sweeps | Fallback candidates | Wall, s | CPU, s | RSS, GiB |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Axis 0.80 | 49/58/0 → 49/55/0 | 107 → 104 | 58 → 55 | 0 → 92 | 0 → 23 | 153.49 → 136.28 | 153.29 → 135.86 | 1.828 → 2.171 |
| Sphere | 33/11/0 → 33/11/0 | 44 → 44 | 11 → 11 | 0 → 20 | 0 → 5 | 52.33 → 45.85 | 52.07 → 45.77 | 1.790 → 2.068 |
| Unstable sphere + rays | 47/13/0 → 47/13/0 | 60 → 60 | 13 → 13 | 0 → 20 | 0 → 5 | 65.24 → 57.72 | 65.01 → 57.52 | 1.790 → 2.071 |
| SLy_SRq | 43/11/0 → 43/11/0 | 54 → 54 | 11 → 11 | 0 → 20 | 0 → 5 | 60.45 → 56.37 | 60.36 → 56.01 | 1.796 → 2.055 |

Wall decreased on all four, with a marginal pass for SLy_SRq at 6.75% under base. Axis factorizations match
the cap `49 + 32 + 23 = 104` exactly, and its 55 estimates are below the cap. All 38 reference attempts fell back.

## G4, QNM CTests

| Test | Wall, s |
|---|---:|
| `test_qnm_pointwise` | 0.10 |
| `test_qnm_tensor_grid` | 6.55 |
| `test_qnm_block_sweep` | 9.61 |
| `test_qnm_sampled_roots` | 162.72 |
| `test_qnm_band_survey` | 28.67 |
| `test_potential_qnm` | 28.25 |
| `test_potential_qnm_rotating` | 15.96 |
| `test_displacement_qnm` | 36.98 |
| `test_m0_rotating_qnm` | 24.59 |
| `test_quasiradial_block` | 24.97 |

The EOS and output-directory fixtures passed. The provisional `test_qnm_pointwise` run stopped at the relative
fixture `tests/reference/qnm_pointwise.ref` (`test_qnm_pointwise.f90:121`), present in the repository and absent
in the relocated test directory. Copying it byte-for-byte into that directory passed the one-test retry.
All 10 QNM rows and both fixtures passed on the final tree in one run. The suite reported `0 tests failed out of 12`.

## Reuse and call sites

Search scope for each operation was `src/qnm src/perturbation src/neutral src/tool`. The search patterns were
`interp|interpolat\w*|lagrange|barycentric_spectrum`,
`refin(e|ement)|\bzgemm\b|\bzgbcon\b|\bzgbtrs\b|\bzgecon\b|\bzgetrs\b`, and
`function .*norm|norm2\(\[norm2\(real|sum\(abs\(real\(.*aimag`, plus `row_scale` for the division loops.
Exact routine references were then checked under
`src` and `tests` using `rg -n -i '\b(routine1|routine2|…)\b'` with the names below.

| Added routine | Source or closest operation |
|---|---|
| `displacement_grid_rhs` | Pointwise stress-to-helicity loop extracted from base `displacement_qnm_mod.f90:465`. |
| `displacement_quadrature_point` | Point geometry and circular velocity extracted from base `displacement_qnm_mod.f90:610`. |
| `displacement_projection_column` | Weighted fluid rows extracted from base `displacement_qnm_mod.f90:548`. |
| `displacement_projection_stencil` | Applies `toolkit_mod.f90:188 interp` to unit columns to obtain the weights of the same interpolant. |
| `prepare_displacement_projection` | Holds the affine coefficients of the base RHS and weak-form loops at `displacement_qnm_mod.f90:465,548`. Calls the shared kernels. |
| `apply_displacement_grid_phase` | Applies `outgoing_factor` (`qnm_tensor_grid_mod.f90:155`) to the cached RHS coefficients. |
| `displacement_projection_matrix` | Applies the same phase and interpolation weights to the cached weak-form coefficients before ZGEMM. The base is the per-trial interpolation and contraction at `displacement_qnm_mod.f90:536`. |
| `embedding_column_sums`, `complex_frobenius_norm`, `subtract_block_product` | Extracted from the base `perturbation_grid_mod.f90:365,404,412` scaled norm and residual calculation. |
| `scale_block_part` | Extracts the native division loops of base `perturbation_grid_mod.f90:349,360` and traverses the same entries by columns. |
| `refine_block_system` | No frozen-LU refinement body in the search. Uses `apply_block_inverse` and the same residual calculation as the fresh solve. |
| `block_inverse_norm_bound` | The closest existing code is the DLACN2 solve loop in base `perturbation_grid_mod.f90:390`, which returns an inverse norm estimate from below. The new Gram recurrence gives an upper bound using the existing LU. |
| `coefficient_self_check`, `check_affine_projection`, `check_refined_projection` | Test entry points around `evaluate_displacement_qnm` and `evaluate_survey_trial`. |

Tracked call sites of changed routines (line numbers on the final source unless marked base):

- `displacement_matter_block` is called by `prepare_displacement_qnm` and the pointwise evaluator
  (`displacement_qnm_mod.f90:297,673`). The internal `operator_at` is passed to `quadratic_block_terms` at `:302`.
- `prepare_displacement_qnm` is called by survey preparation at `displacement_qnm_mod.f90:1175` and by
  `test_displacement_qnm.f90:132,272,273,317,322,327,331`, `test_m0_rotating_qnm.f90:132,206,211,217,221,226`,
  `test_qnm_sampled_roots.f90:74`, and `test_qnm_band_survey.f90:151,324`.
- `evaluate_displacement_qnm` is called by the two solver callbacks (`displacement_qnm_mod.f90:1091,1105`),
  survey floor and selected evaluation (`:1233,1257,1261,1265`), and directly by `test_displacement_qnm.f90`
  (`:151,220,256,274,275,294,308,310,314,319,324,329,332`), `test_m0_rotating_qnm.f90`
  (`:203,208,213,219,222,228`), and `test_qnm_band_survey.f90:326`.
- `prepare_survey_trial` and `evaluate_survey_trial` are passed together by `displacement_qnm_mod.f90:147` and
  `test_qnm_band_survey.f90:78,106,111,117,134`. The explicit test calls are `:327,343,345,347`. The optional
  callback argument also reaches the synthetic `evaluate_probe` and the disposable timing wrapper.
- `solve_block_system` callers are `displacement_qnm_mod.f90:711,715`, `potential_qnm_mod.f90:241`,
  `test_qnm_block_sweep.f90:60`, and `test_qnm_band_survey.f90:403`.
- `block_row_scale` is called by the block assembler (`qnm_tensor_grid_mod.f90:369`) and the survey coefficient
  evaluation (`displacement_qnm_mod.f90:697`). Its per-part maximum still uses `add_row_scale` at `:423–425`.
- In `qnm_mode_mod.f90`, search uses `sample_survey_pencil` at `:552`, certifiers at `:827` and floor
  evaluations call the closure directly at `:1315`. The three `certify` call sites are `:388,801,1084`.
  The other `survey_qnm_band` callers use synthetic closures at
  `test_qnm_band_survey.f90:174,183,193,206,223,233,242,255`.

The block elimination, sampling rule, fit, certification threshold and node classifier retain their existing
implementations. Real-basis storage and polishing the accepted axis resonance probe were outside the run scope.

## Reproduction and resource accounting

- Base build source was exported with `git archive d7cd8db | tar -x -C scratch/base_src`. The base and candidate
  used `tests/CI/para_panel.f90`, Release CMake, and `cmake --build … -j 2`. The base configure command was
  `cmake -S scratch/base_src -B build_base -DCMAKE_BUILD_TYPE=Release`. The candidate used
  `cmake -B build -DCMAKE_BUILD_TYPE=Release`.
- `scratch/measure-step1.zsh` produced `identity-step1-{a,b}.log`, `scratch/measure-affine.zsh` produced
  `affine-probe-{a,b}.log`, and `scratch/measure-step2.zsh` produced `identity-step2-{a,b}.log`. The original
  parity driver gained disposable probe modes for these comparisons.
- `scratch/run-gates.zsh` ran one base/new pair per model with the suite lock held across the pair. The two
  executables ran sequentially, each under `/usr/bin/time -l`. `scratch/compare.rb` also reported the selected
  trial and maximum relative gap. Input names `a`, `b`, `d-sphere`, `e` map to sphere, axis 0.80, unstable sphere,
  SLy_SRq, respectively.
- `scratch/run-axis-diagnostic.zsh` built a disposable overlay to log the bound and fresh estimate on each
  reuse. Production timings exclude the overlay. The symbolic check ran with
  `wolfram_run.sh -m 2 wolfram/qnm_cert_projection_bound.wls` and printed `{True, True, True}`.
- `scratch/run-g4.zsh` selected the QNM CTests and kept generated fixtures and model output in `scratch/run`.
  The suite lock, `OMP_NUM_THREADS=1`, and `VECLIB_MAXIMUM_THREADS=1` applied to builds and runs. A live
  sibling used an empty-directory lock, so the copied wrapper waited for its release with a one-second poll.
  An in-place edit to the disposable provisional runner gave a pathname redirection error after the sphere
  output had completed. The final pairs used a stable runner file.

Peak RSS below is `/usr/bin/time -l` maximum resident set size in GiB. CPU is user plus system time. Each
base/new model process is accounted separately in G3.

| First run of a class or final check | Wall, s | CPU, s | Peak RSS, GiB |
|---|---:|---:|---:|
| Archive Release build | 45.88 | 92.12 | 0.295 |
| Worktree Release build | 49.14 | 98.44 | 0.298 |
| Revised step 3 incremental build | 4.00 | 9.68 | 0.188 |
| Row-scale layout incremental build | 7.80 | 17.22 | 0.175 |
| Base refusal, sphere | 7.80 | 7.68 | 1.789 |
| Archive operator and pencil dump, sphere | 12.50 | 12.12 | 1.792 |
| Step 1 coefficient comparison, sphere | 5.24 | 5.06 | 1.811 |
| Affine identity probe, sphere | 5.52 | 5.27 | 1.811 |
| Four final step 2 pencils, sphere | 10.05 | 9.86 | 1.811 |
| Symbolic Gram and perturbation check | 2.02 | 0.99 | 0.178 |
| Sample inverse-bound arithmetic probe, axis | 8.68 | 8.25 | 2.527 |
| CI-size refinement probe | 2.90 | 2.80 | 0.760 |
| Axis residual discriminator | 11.11 | 10.75 | 2.632 |
| Axis bound diagnostic | 158.14 | 157.23 | 2.165 |
| Unstable sphere scaling comparison | 9.71 | 9.57 | 2.404 |
| First G4 suite and single fixture retry | 358.21 | 355.91 | 1.343 |
| Final G4 suite | 338.48 | 336.81 | 1.343 |

The largest peak across provisional and final runs was 2.644 GiB. The stop bars were 10 GiB per job and 5 h
total wall. Swap-outs stayed flat in the final pairs, with at most four observed page-ins per pair.
