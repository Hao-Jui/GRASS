# Diagnosis of rotating survey refusals and the SLy_SR frequency gap

_Base `1643c30189ded7aaf974ce8d29102b00d240b2b8`, 2026-11-20. [M] measured, [P] arithmetic, protocol or interpretation. Code line numbers refer to this base._

`S=/private/tmp/claude-501/-Users-horay-ptmp-GRASS/7b9f980c-6b04-4847-963a-de3beb916ebc/scratchpad/survey_diag/robust401`; run from `"$S/diagnosis2"` with `VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 GFORTRAN_UNBUFFERED_ALL=1` and prefix each command with `/usr/bin/time -l`. Setup and band callbacks reuse `$S/qnm_survey_driver.f90` and `model_at.inc`, seeded search reuses `sampled_qnm_roots` (`src/qnm/qnm_mode_mod.f90:201–278`), and `pencil_stencil`, `pencil_scatter` and `scalar_scatter` reuse `../noise_stencil.inc` relative to `$S`. The `rg` search for `sampled_qnm_roots|noise_stencil|mode_overlap|classify_qnm_root|solve_radial_qnm` in `src`, `tests` and `$S` found the existing implementations. The disposable driver extracts its existing setup and seed blocks as `prepare_trial`, `admitted` and `seed_survey` (local lines 139–160). The stencil accepts a complex direction (local lines 25–31), and the disposable solver exposes its existing interpolant's anchor frequencies. The tracked solver is unmodified.

## Part A. Axis 0.80

[P] Use displacement closure, 401×8, stored quadratic coefficient form, `neutral_N1_K100` at `e_c=2.0e15` g/cm³ on the stable side, `2.48289206089887e15` g/cm³ on the unstable side (1.01 times the 401-point rotating neutral density, `records/qnm/m0_rotating_qnm.md:69–71`).

### A1. Frequency floor

[M] Run commands and logs:

```sh
/bin/zsh ./build_diagnostics.zsh
./qnm_diag floor_stable neutral_N1_K100 2e15 0.80
./qnm_diag floor_imag neutral_N1_K100 2.48289206089887e15 0.80 5 2
```

[P] Each stencil makes five true calls at `ω(1+k×1e-9)`, `k=-2,…,2`. Define `n` as the largest absolute detrended deviation of μ divided by `|ω dμ/dω|`. The matrix statistic is the largest detrended Frobenius deviation relative to the centre matrix. Use the centre rcond(A). Evaluate the old `n_R` at Re ω with the clamped log-linear interpolation in `qnm_survey_robustness.md:7` and `qnm_survey_diagnosis.md:176–184` (the latter measured the 401×8 floor with (10,0), then used the combined table for the nonrotating (8,0) run). `τ_R=max(1e-10,4n_R)`.

[M] Logs `a1_stable.log`, `a1_imag.log`. Stable trial sets (nt, cond₂ G): (7,2) (42, 2.7843937013e14), (5,3) (45, 3.8370692981e12), (5,2) (32, 2.2068495182e11). Unstable (5,2) (32, 2.1994707768e11). All are admitted.

| Trial | ω | rcond(A) | Relative S scatter | Absolute μ scatter | n | n / old n_R [P] | n / old τ_R [P] |
|---|---:|---:|---:|---:|---:|---:|---:|
| (7,2) | 0.6 | 4.2537e-7 | 3.634e-14 | 1.706e-8 | 2.65199e-9 | 62.7 | 15.7 |
| (7,2) | 3.0 | 2.5294e-7 | 1.818e-13 | 5.079e-12 | 3.08872e-13 | 0.0198 | 0.00309 |
| (7,2) | 7.1 | 5.1043e-7 | 1.633e-13 | 4.444e-7 | 1.15762e-9 | 17.4 | 4.36 |
| (7,2) | 10.5 | 8.8344e-7 | 1.236e-13 | 6.187e-5 | 2.06686e-8 | 7.60 | 1.90 |
| (5,3) | 0.6 | 4.2537e-7 | 3.359e-14 | 2.795e-7 | 1.01734e-8 | 241 | 60.2 |
| (5,3) | 3.0 | 2.5294e-7 | 1.805e-13 | 4.319e-12 | 2.62166e-13 | 0.0168 | 0.00262 |
| (5,3) | 7.1 | 5.1043e-7 | 1.618e-13 | 2.667e-8 | 2.32035e-10 | 3.49 | 0.873 |
| (5,3) | 10.5 | 8.8344e-7 | 1.229e-13 | 1.069e-5 | 5.35706e-9 | 1.97 | 0.493 |
| (5,2) | 0.6 | 4.2537e-7 | 3.642e-14 | 2.325e-10 | 5.06438e-10 | 12.0 | 3.00 |
| (5,2) | 3.0 | 2.5294e-7 | 1.818e-13 | 2.083e-13 | 1.26688e-14 | 0.000812 | 0.000127 |
| (5,2) | 7.1 | 5.1043e-7 | 1.634e-13 | 1.311e-9 | 1.33530e-11 | 0.201 | 0.0503 |
| (5,2) | 10.5 | 8.8344e-7 | 1.236e-13 | 1.388e-6 | 4.83171e-9 | 1.78 | 0.444 |
| (5,2) | +0.1397i | 1.0547e-8 | 1.586e-14 | 1.042e-13 | 4.15735e-12 | 0.0984 | 0.0246 |

[P] A(a) supported over A(b): the stable medians are 1.904805e-9, 2.7945475e-9 and 2.598955e-10 in the trial-set order above. With (5,2) the median falls 7.33× and the four individual floors fall 5.24×, 24.38×, 86.69× and 4.28× versus (7,2). The rival prediction was less than 3× improvement at fixed operator, which these probes disprove. rcond(A) is unchanged across sets at the printed precision and S scatter changes little while μ scatter falls. (5,3) worsens the median despite improving cond₂(G); the measurement identifies trial-set sensitivity without isolating Gram conditioning from the change in trial content. The table undershot the original (7,2) floor at 0.6, 7.1 and 10.5. At +0.1397i the measured floor is below both the earlier tolerance and the new 1e-10 base tolerance.

### A2. One stable-band rerun

[M] `./qnm_diag band_diag neutral_N1_K100 2e15 0.80 5 2 5.06438e-10 1.26688e-14 1.33530e-11 4.83171e-9` (`a2.log`). The rule uses A1's lowest-median (5,2) and clamps and log-linearly interpolates its four floors against Re ω. All other Rule R parameters follow `qnm_survey_robustness.md:7`. The match uses each root's dominant overlap and assigns the strongest root with overlap ≥0.70 for each reference (`qnm_survey_robustness.md:15–17`, `known_roots.dat`).

[M] 23 roots, 5 radial representatives, 18 unassigned, 3 unassigned below the inertial edge 1.476263162. 260 sample slots, 99 certification slots, 35 cache hits and 324 true calls. Survey 592.680 s (1.829 s per true call), process 599.07 s. Previous S1 had 6 roots, 2 radial representatives, 17 incomplete windows and 505 calls in 844.640 s survey (`qnm_survey_robustness.md:46–63`).

| Reference | Nonrotating Re ω | A2 representative Re ω | Dominant overlap |
|---|---:|---:|---:|
| F | 0.725291648 | 0.599849250 | 0.99873 |
| H1 | 3.573506768 | 2.956688404 | 0.85373 |
| H2 | 5.448666412 | 4.541255324 | 0.75448 |
| H3 | 7.205569091 | Missed | — |
| H4 | 8.912290746 | 6.981631732 | 0.85333 |
| H5 | 10.592500593 | 8.283313487 | 0.82168 |

[M] H3's largest overlap was 0.64259 at Re ω = 5.834258691. Highest root 10.959530721 − 1.743e-6i, estimate 8.9463e-9 and tolerance 1.9327e-8, 53.7% headroom [P]. Incomplete leaf windows [0.300000000, 0.770833333], [0.770833333, 1.241666667], [1.241666667, 1.712500000]. The more-than-three branch did not trigger.

[P] A(c) unsupported by the specified test. F is returned with nodes 0/0 and overlap 0.99873, so the stage-3c seed was not triggered (`m0_rotating_qnm.md:117–120`). Its frequency is 0.826% below the archived Re ω. Held-out error is 3.99779e-9 for the parent [0.300000000, 1.241666667] and 2.62887e-11 for the child [0.300000000, 0.770833333], below the 0.02 limit. The parent changes from 11 to 10 polished candidates, and the child retains eight polished candidates but certifies only two. The returned F estimate 6.8253e-10 is 4.04× the old table tolerance and clears its new tolerance 2.0258e-9. The run changed the trial set and tolerance together. The measurements separate the window's tested model-error bound from its candidate and certification failures, while leaving finer structure in the inertial band open.

### A3. The unstable F seeds

[M] `./qnm_diag seeds_imag neutral_N1_K100 2.48289206089887e15 0.80 5 2 4.15735e-12` (`a3.log`). The single measured imaginary floor sets the tolerance for both signs, 1e-10. Each seed ±0.1397i returned one root with status 0 and six true calls (five samples, one certification); positive 9.290 s, negative 9.625 s.

| Seed | Re ω | Im ω | Nodes P/E | Estimate | Tolerance | Lorenz | TT | F overlap | rcond(A) | Outer fraction |
|---|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|
| seed+ | 2.641e-14 | 0.139710914229 | 0/0 | 1.5673e-11 | 1.00e-10 | 2.441e-2 | 8.279e-2 | 0.998525 | 1.055e-8 | 0.00000000000000 |
| seed- | 2.747e-15 | -0.139710385362 | 0/0 | 6.0930e-11 | 1.00e-10 | 8.180e-3 | 8.432e-2 | 0.998525 | 7.077e-7 | 0.00000000000000 |

[P] Both are strong F matches. Their estimates fall below the earlier S3 rotating minima of 5.4191e-10 and 4.2568e-10, even with a stricter tolerance (prior S3 used 1.6906e-10; `qnm_survey_robustness.md:102–117`). A3 changes the trial set and seeds directly, so it cannot separate those effects. The −i floor and a renewed imaginary-band census were unmeasured.

### A4. Metric diagnostics on the A2 roots

[M] The disposable callback logs Lorenz, TT and outer fraction from the same certification response (`qnm_survey_driver.f90:243–285` in `$S/diagnosis2`; classifier `src/qnm/qnm_mode_mod.f90:697–700,750,783`). It covers every returned root and parent certifications later superseded by bisection. No additional true call. Original S1 only logged this classifier for unstable models (`$S/qnm_survey_driver.f90:49`; `$S/s1_axis080.log` has no `ROB_GAUGE`).

| A2 partner | Re ω | Im ω | Nodes P/E | Overlaps in order F,H1–H5 | Estimate | Tolerance | Lorenz | TT | Outer fraction | ΔRe (%) [P] |
|---|---:|---:|---|---|---:|---:|---:|---:|---:|---:|
| F | 0.599849250 | -3.641e-6 | 0/0 | 0.9987, 0.6260, 0.3181, 0.1333, 0.0507, 0.0177 | 6.825e-10 | 2.026e-9 | 6.720e-3 | 4.459e-2 | 1.00000000000000 | -17.295 |
| — (F max) | 0.667811331 | 5.059e-8 | 1/3 | 0.3727, 0.2398, 0.1302, 0.0563, 0.0168, 0.0007 | 2.221e-10 | 1.502e-9 | 8.109e-2 | 2.105e-2 | 1.00000000000000 | — |
| — (F max) | 0.975378137 | 1.623e-8 | 3/5 | 0.0242, 0.0180, 0.0093, 0.0012, 0.0035, 0.0077 | 9.817e-11 | 3.862e-10 | 2.129e-1 | 3.985e-2 | 1.00000000000000 | — |
| — (H5 max) | 1.324279771 | 1.567e-9 | 2/3 | 0.0021, 0.0025, 0.0018, 0.0036, 0.0075, 0.0159 | 9.026e-11 | 1.000e-10 | 2.528e-1 | 6.457e-3 | 1.00000000000000 | — |
| — (F max) | 1.715911179 | 8.997e-4 | 0/0 | 0.2205, 0.2142, 0.0901, 0.0364, 0.0192, 0.0050 | 5.041e-13 | 1.000e-10 | 2.386e-3 | 5.646e-1 | 1.00000000000000 | — |
| — (H1 max) | 2.357794461 | 5.362e-5 | 0/1 | 0.0386, 0.1192, 0.0040, 0.0231, 0.0073, 0.0044 | 1.511e-13 | 1.000e-10 | 5.885e-3 | 4.977e-1 | 1.00000000000000 | — |
| H1 | 2.956688404 | 5.975e-5 | 0/1 | 0.3664, 0.8537, 0.3770, 0.1112, 0.0644, 0.0203 | 4.676e-13 | 1.000e-10 | 3.539e-3 | 1.510e-1 | 1.00000000000000 | -17.261 |
| — (H1 max) | 3.645638814 | 9.428e-5 | 1/2 | 0.2520, 0.5251, 0.4874, 0.1522, 0.0282, 0.0315 | 5.713e-12 | 1.000e-10 | 2.409e-3 | 2.023e-1 | 1.00000000000000 | — |
| — (H2 max) | 4.035913371 | 2.099e-5 | 1/2 | 0.0557, 0.0945, 0.3323, 0.0048, 0.0351, 0.0169 | 1.592e-11 | 1.000e-10 | 2.098e-2 | 1.761e-1 | 1.00000000000000 | — |
| H2 | 4.541255324 | 1.811e-5 | 1/2 | 0.1410, 0.2393, 0.7545, 0.3524, 0.0203, 0.0526 | 1.958e-12 | 1.000e-10 | 6.755e-3 | 5.867e-2 | 1.00000000000000 | -16.654 |
| — (H2 max) | 5.226292229 | 4.272e-7 | 2/3 | 0.0183, 0.0286, 0.1048, 0.0269, 0.0992, 0.0624 | 1.687e-11 | 1.000e-10 | 4.256e-2 | 1.235e-1 | 1.00000000000000 | — |
| — (H3 max) | 5.474916214 | 8.254e-7 | 2/3 | 0.0849, 0.1359, 0.4296, 0.6072, 0.1878, 0.0004 | 8.914e-11 | 1.000e-10 | 3.070e-3 | 5.027e-2 | 1.00000000000000 | — |
| — (H3 max) | 5.834258691 | 2.474e-5 | 2/3 | 0.0405, 0.0680, 0.1675, 0.6426, 0.1982, 0.0491 | 9.525e-11 | 1.000e-10 | 1.713e-2 | 5.280e-2 | 1.00000000000000 | — |
| — (H3 max) | 6.506628959 | -1.447e-6 | 2/3 | 0.0142, 0.0232, 0.0550, 0.2266, 0.1404, 0.1264 | 8.694e-11 | 1.000e-10 | 3.281e-2 | 1.079e-1 | 1.00000000000000 | — |
| H4 | 6.981631732 | -7.076e-6 | 3/4 | 0.0287, 0.0480, 0.1068, 0.4259, 0.8533, 0.2084 | 6.563e-12 | 1.000e-10 | 4.392e-3 | 8.498e-2 | 1.00000000000000 | -21.663 |
| — (H4 max) | 7.225398650 | 1.949e-6 | 3/3 | 0.0038, 0.0050, 0.0095, 0.0681, 0.1449, 0.0117 | 4.164e-11 | 1.000e-10 | 1.725e-2 | 4.168e-2 | 1.00000000000000 | — |
| — (H4 max) | 7.878309282 | 1.493e-7 | 2/5 | 0.0010, 0.0019, 0.0039, 0.0104, 0.0790, 0.0416 | 1.699e-10 | 2.057e-10 | 3.628e-2 | 1.572e-1 | 1.00000000000000 | — |
| H5 | 8.283313487 | 1.492e-5 | 4/5 | 0.0093, 0.0163, 0.0329, 0.1083, 0.4847, 0.8217 | 3.528e-10 | 4.150e-10 | 1.908e-2 | 7.790e-2 | 1.00000000000000 | -21.800 |
| — (H5 max) | 8.655640072 | 7.813e-6 | 4/4 | 0.0007, 0.0008, 0.0004, 0.0043, 0.0329, 0.2107 | 4.270e-10 | 7.912e-10 | 3.103e-2 | 6.085e-2 | 1.00000000000000 | — |
| — (H5 max) | 9.347440278 | 6.952e-8 | 4/6 | 0.0005, 0.0009, 0.0019, 0.0052, 0.0288, 0.0686 | 1.804e-9 | 2.623e-9 | 3.162e-2 | 1.571e-1 | 1.00000000000000 | — |
| — (H5 max) | 9.630684024 | -8.799e-6 | 4/6 | 0.0024, 0.0042, 0.0085, 0.0199, 0.1099, 0.5144 | 1.967e-9 | 4.285e-9 | 8.077e-3 | 9.683e-2 | 1.00000000000000 | — |
| — (H5 max) | 10.148980730 | -9.420e-6 | 5/6 | 0.0002, 0.0004, 0.0009, 0.0031, 0.0025, 0.0083 | 3.705e-9 | 1.052e-8 | 1.766e-2 | 9.649e-2 | 1.00000000000000 | — |
| — (H5 max) | 10.959530721 | -1.743e-6 | 4/7 | 0.0000, 0.0000, 0.0001, 0.0003, 0.0022, 0.0107 | 8.946e-9 | 1.933e-8 | 1.338e-2 | 1.086e-1 | 1.00000000000000 | — |

[M] All 23 stable returned roots have outer fraction 1 at logged precision, as did all four S3 unstable real-band roots (`qnm_survey_robustness.md:109–114`). Stable TT spans 6.457e-3–5.646e-1, including part of S3's 0.114–0.590 range. [P] The falsifier was a stable root with an appreciably non-unit outer fraction, and none occurred. These ratios alone cannot establish the four S3 identities or exclude physical roots. A3 has outer fraction zero at logged precision for its high-overlap imaginary pair.

[P] Rule R for the tested axis-0.80 model. Set (5,2), `nt=32` and Gram limit 1e15. Keep 12 equal windows over [0.3,11.6], degrees 6 and 12 with cap 12, bidirectional candidate match 0.02 half-width, held-out ≤0.02, at most three true certification calls, locality 1e-3 half-width and no stagnation acceptance. Set `τ=max(1e-10,4n)`; for real searches log-linearly interpolate and clamp n through (.6,5.06438e-10), (3,1.26688e-14), (7.1,1.33530e-11), (10.5,4.83171e-9). Bisect at most once and flag incomplete leaves. For the tested unstable seeds use degree 4 and half-width 1% of ±0.1397i with n=4.15735e-12 at those locations. A2 does not validate the real F fallback, other models' tables, H3, unassigned roots or completeness.

[M] Part A resources. Times are seconds, RSS is decimal GB, and true calls count the displacement solve, including certification. Search wall excludes setup. Build command is listed in A1.

| Job | Log | True calls | Search wall | Process wall | CPU | Peak RSS |
|---|---|---:|---:|---:|---:|---:|
| Build | `build.log` | 0 | — | 4.51 | 4.44 | 0.168 |
| A1 stable | `a1_stable.log` | 60 | — | 116.39 | 115.94 | 3.589 |
| A1 imaginary | `a1_imag.log` | 5 | — | 13.17 | 13.16 | 2.625 |
| A2 | `a2.log` | 324 | 592.680 | 599.07 | 598.07 | 2.648 |
| A3 | `a3.log` | 12 | 18.915 | 25.18 | 25.08 | 2.500 |

## Part B. SLy_SR F frequency

[P] Nonrotating `e_c=2.0e15` g/cm³ from `records/neutral/m0_realistic_evidence/sly_sr_radial_401.log:9`; same SLy_SR table as S5 (`qnm_survey_robustness.md:135–140`, `$S/s5_md5.log`). The previous gaps of 1.087%–3.586% apply to four orders. This part measures convergence of F.

### B1. EOS derivative and surface inputs

- [P] `src/core/eos_mod.f90:62–77` loads both `neutral_N1_K100.dat` and `SLy_SR.dat` as tables. The low-density continuation is an analytic tail fitted to the first retained table row (`:143–161`). `p_at_e_dual` returns the tail derivative below the join and the inverse derivative of the interpolated `e(p)` above it (`:564–582`). The agreement within 6.6e-5 on the second N=1 model therefore already used the table path (`qnm_survey_robustness.md:126–132`).
- [P] Radial pencil. `src/neutral/axisymmetric/radial_neutral_mod.f90:243–249` supplies `p_at_e_dual(... )%der` and the EOS number response. `src/qnm/quasiradial/radial_qnm_mod.f90:98–119,159–168` uses that derivative for row 7 by default and allows an optional `Γ₁p/(e+p)` override. The source weight is 1 off the aligned surface and 0.5 on it (`:109–111`). Integrated baryon rows reach the surface and explicit material and regular-limit EOS rows impose `Δh=0` and `δn=(dn/dH)δh/h` there (`:176–188`).
- [P] Displacement closure. `src/qnm/quasiradial/displacement_qnm_mod.f90:118–127,137–155` builds shared fluid maps on interior metric nodes and separate fitted quadrature nodes. The maps use that same default EOS derivative and optional row-7 override (`src/neutral/axisymmetric/axisymmetric_fluid_rows_mod.f90:207–219,234–244`). The surface fitted Gauss quadrature locates the enthalpy surface ray by ray (`src/perturbation/perturbation_grid_mod.f90:55–85,89–101`). The weak momentum form has a surface term proportional to the vanishing β (`displacement_qnm_mod.f90:384–386`). The nominal density weight likewise defaults to 0.5 (`:42,105–107`). Both displacement and potential setup call the common `surface_density_weights` body (`displacement_qnm_mod.f90:137–140`, `src/qnm/potential/potential_qnm_mod.f90:105–111,411–455`). It uses that half weight at alignment and extrapolates over the partially filled cell otherwise. The radial stencil and the fitted weak form thus treat the same EOS and weight with different boundary discretisations.

### B2. One F seed at each grid and pencil-only 801

[M] Run once each, in order:

```sh
./qnm_diag slyseed SLy_SR 2e15 1 201
./qnm_diag slyseed SLy_SR 2e15 1 401
./qnm_diag pencil SLy_SR 2e15 1 801
```

[P] Follow the S5 interior-profile check: select the lowest real pencil eigenpair with zero nodes through the fourth point before the surface, peak in that interior ≥0.1 of the full peak, and interior second-difference roughness ≤0.1 (`$S/diagnosis2/qnm_survey_driver.f90:351–380`; QZ sorting, normalisation, nodes and full roughness in `src/qnm/quasiradial/radial_qnm_mod.f90:327–375`). Use the model's own pencil σ as each closure seed. The background radial grid follows n_s. Closure `n_mu=8`, trial (8,0), nt 9, coefficient form on and original Rule R tolerance. Both seeds used the degree-4 1% model, recentered once, and certified on their first true certification call (10 samples + 1 certificate in each run, `src/qnm/qnm_mode_mod.f90:236–260`).

| n_s | Mass (M☉) [M] | Pencil σ² [M] | Pencil σ [P] | Closure Re ω [M] | Closure Im ω [M] | Complex gap (%) [P] | Certificate / tolerance [M] |
|---:|---:|---:|---:|---:|---:|---:|---|
| 201 | 1.989342119 | 2.262770158541 | 1.5042506967 | 1.3796861168 | 7.5291887e-3 | 9.0448 | 5.6137e-11 / 1.2692e-10 |
| 401 | 1.988789605 | 2.086812214571 | 1.4445802901 | 1.3946517962 | 2.9112006e-3 | 3.5861 | 4.0796e-11 / 1.2609e-10 |
| 801 | 1.988795290 | 2.017394524022 | 1.4203501413 | — | — | — | — |

[M] All pencil F values have σ² > 0. Both closure roots have nodes 0/0. The 401 seed reproduces the prior band F to relative gap 1.610e-10 [P] (`$S/s5.log`, `b2_401.log`). The closure Gram conditions are 9.66508e+11 at 201 and 9.66437e+11 at 401.

| n_s | F roughness full / interior [M] | F interior/full peak [M] | Negative roots [M] | Largest negative-root interior/full peak [M] | Node of peak curvature (F and negative roots) [M] |
|---:|---:|---:|---:|---:|---:|
| 201 | 3.420e-1 / 3.009e-3 | 0.866098 | 21 | 6.32003e-2 | 100 |
| 401 | 2.548e-1 / 2.134e-3 | 0.915521 | 19 | 5.69306e-4 | 200 |
| 801 | 2.770e-1 / 2.170e-3 | 0.946058 | 20 | 2.85553e-4 | 400 |

[P] Use `|ω−σ|/|ω|` for the same-grid gaps, as in S5. Changes relative to the coarser result: pencil σ -3.967% from 201→401 and -1.677% from 401→801. Closure Re ω increases 1.085%, Im ω decreases 61.334%, and the complex-frequency distance is 1.135% from 201→401. Neither side clears the 0.2% resolution bar.

- [P] B(a), pencil surface problem: the spikes and full-grid filter refusal replicate at 401 (19 negative eigenpairs, maximum interior/full peak 5.6931e-4, F retains 0.9155). The smooth-interior F eigenvalue itself still moves 1.68% at the fine step. This identifies the pencil as the larger resolution sensitivity. The cause of its drift within the pencil was not isolated.
- [P] B(b), displacement closure: the 401 |Im ω| is 2.9112e-3, about 416× the brief's polytrope reference 7e-6. It decreases 61.3% on refinement. Its complex shift is smaller than the pencil's real shift, and the imaginary part alone cannot attribute the real gap to the closure.
- [P] B(c), resolution: supported for both discretisations and stronger for the pencil over 201→401. The same-grid complex gap falls from 9.045% to 3.586%. The preregistered formulation-only criterion would require both movements ≤0.2%, and fails. No same-grid 801 closure result or continuum residual gap is established. The two surfaces use different treatments (B1), and the measurements do not distinguish that candidate from other discretisation effects.

### B3. Matched-input branch

[P] Skipped per the owner ruling. Both defaults already use the same `p_at_e_dual` derivative and nominal half density-source weight (B1). The optional controls change those inputs, while the aligned radial boundary rows and fitted weak-form closure would still differ. No extra evaluation.

[M] Part B resources from `/usr/bin/time -l`. One pencil solve per row. Search wall and true calls refer to the displacement closure. Times are seconds, RSS is decimal GB.

| Job | Log | True calls | Search wall | Process wall | CPU | Peak RSS |
|---|---|---:|---:|---:|---:|---:|
| 201 | `b2_201.log` | 11 | 6.490 | 10.13 | 10.08 | 1.338 |
| 401 | `b2_401.log` | 11 | 13.839 | 23.97 | 23.83 | 2.660 |
| 801 | `b2_801.log` | 0 | — | 62.58 | 62.42 | 0.252 |
