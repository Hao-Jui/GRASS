<!-- Dispatcher header, 2026-11-21. Audit by measurement (Codex sol high, brief
~/.celephais/briefs/brief_qnm_surface_solver_audit_sol_20261121.md), scratch exports OLD 86a47a3 / NEW 214a538, no
tracked edit, no fix. Paths under audit/ and logs/ pointed into session scratch and are not preserved. -->

# Surface-moment solver audit

2026-11-21. Dispatch `dev` HEAD `9400a2f3d87b6bf534a8217ca60c8c340c293c33`. OLD `86a47a3`, NEW `214a538`. All audit code is disposable under `audit/`. Pairs are Re and Im in code units.

## Known answers

| Pointwise control | Re ω | Im ω | Absolute change vs recorded (Re, Im) |
|---|---:|---:|---|
| NEW IL rotating 201×6 | 1.41683647062917784 | 3.45999337247839673e-4 | 0, 0 |
| NEW IL rotating 401×8 | 1.41728860489196906 | 3.45709313288140201e-4 | 2.02e-14, 4.61e-16 |
| NEW Lorenz SLy_SRq 401×8 | 1.4060623811459838 | −1.8346910006375057e-4 | 2.05e-13, 1.02e-14 |

`bash audit/run-known-il.sh` and `bash audit/run-known-lorenz.sh` returned three nodeless modes. SLy table SHA-256 matched the archived table (`7b347812…3df48`).

## A1. Spherical IL node crossing

`bash audit/run-a1.sh` imposed the cutoff only in `density_rhs` using the production moment/deposition bodies (NEW `src/qnm/potential/potential_qnm_mod.f90:461–476`). The geometry, masks, trials, Gram and fluid quadrature stayed frozen. Seven pointwise pencils at `1.6617120384892 + 8.222600375966e-4 i`, with no root solve.

| Offset / h | Cut | Re μ | Im μ | Relative pencil gap to centre |
|---:|---:|---:|---:|---:|
| 0 | 101 | −2.23795478e-8 | +3.67764077e-10 | 0 |
| −1e-3 | 100 | −2.23901013e-4 | +3.67943212e-6 | 4.29429e-7 |
| +1e-3 | 101 | +2.23861250e-4 | −3.67883699e-6 | 4.30714e-7 |
| −1e-5 | 100 | −2.26119403e-6 | +3.71590832e-8 | 4.29663e-9 |
| +1e-5 | 101 | +2.21643467e-6 | −3.64235711e-8 | 4.29676e-9 |
| −1e-7 | 100 | −4.47675207e-8 | +7.35673930e-10 | 4.29665e-11 |
| +1e-7 | 101 | +8.48065446e-12 | −1.51331106e-13 | 4.29666e-11 |

Linear one-sided intercepts from the two smallest offsets differ by `1.72282e-15` in relative Frobenius norm. The next coarser pair gives `1.13651e-11` and the two fine centre-to-intercept gaps are `1.46979e-15 / 1.50708e-15`. The donor surface was about `1.00e-7 h` above node 101, explaining the nonzero centre μ. This crossing is continuous.

## A2. Fixed IL mode and term errors

At fixed metric the reduced IL fluid pencil contains no OLD/NEW surface-weight input. The audit keeps the 801 left/right mode and metric fixed for direct terms, then projects the response to each metric-RHS difference through the same native operator at that frequency.
`bash audit/run-a2.sh` uses matched native donors at eight rays. The weak projection reference uses 4× fitted Gauss order on the same donor. The metric-source reference deposits the full phased stress onto native hats, using 8 Gauss points per wet cell (about 4× SDIV per ray). Coarse metric amplitudes are restricted and jets recomputed by production routines. Both original rules share the operator per grid.
Entries are signed native minus reference errors in frequency-equivalent units, `−(leftᴴ δS right)/μ′(ω₈₀₁)`. The rates are `log₂|error_coarse/error_fine|` for the 201→401 and 401→801 pairs. Asterisk marks a sign change. Raw complex contractions and the 801 slopes are in the logs.

| Geometry / term | 201 (Re, Im) | 401 (Re, Im) | 801 (Re, Im) | Re rates | Im rates |
|---|---|---|---|---|---|
| rotating Density metric RHS, OLD | −1.369e-4, −1.231e-5 | −2.762e-5, −3.053e-6 | −6.102e-6, −7.592e-7 | 2.31, 2.18 | 2.01, 2.01 |
| rotating Density metric RHS, NEW | −8.826e-5, −1.202e-5 | −2.192e-5, −3.013e-6 | −5.466e-6, −7.544e-7 | 2.01, 2.00 | 2.00, 2.00 |
| rotating Pressure/velocity metric RHS, both | −1.439e-5, 9.353e-6 | −2.400e-6, 2.271e-6 | −5.248e-7, 5.598e-7 | 2.58, 2.19 | 2.04, 2.02 |
| rotating Metric-jet stress in RHS, both | 1.181e-6, −4.570e-6 | 4.057e-7, −1.138e-6 | 3.581e-7, −2.494e-7 | 1.54, 0.18 | 2.01, 2.19 |
| rotating Direct density, both | −3.147e-9, 2.022e-12 | 7.250e-11, 2.041e-14 | −5.068e-12, −4.334e-14 | 5.44*, 3.84* | 6.63, −1.09* |
| rotating Direct pressure/velocity, both | 2.005e-10, −1.291e-13 | 9.928e-11, 6.293e-14 | 1.665e-12, 2.394e-15 | 1.01, 5.90 | 1.04*, 4.72 |
| rotating Direct metric jets, both | −5.411e-6, −2.392e-6 | −1.709e-6, −5.918e-7 | −6.144e-10, −3.657e-12 | 1.66, 11.44 | 2.02, 17.30 |
| rotating Density unit blend within taper support | −8.903e-5, −1.201e-5 | −2.198e-5, −3.011e-6 | −5.471e-6, −7.542e-7 | 2.02, 2.01 | 2.00, 2.00 |
| rotating Density Gauss scalar × node tensor and phase | −1.335e-4, −1.156e-5 | −3.337e-5, −2.893e-6 | −8.340e-6, −7.238e-7 | 2.00, 2.00 | 2.00, 2.00 |
| rotating Whole NEW fixed-mode residual | −4.424e-4, 5.165e-7 | 1.181e-5, 1.868e-7 | −3.049e-13, −1.039e-14 | 5.23*, 25.21* | 1.47, 24.10* |
| rotating Remainder beyond tabulated matter and projection errors | −3.355e-4, 1.015e-5 | 3.743e-5, 2.659e-6 | 5.634e-6, 4.440e-7 | 3.16*, 2.73 | 1.93, 2.58 |
| spherical Density metric RHS, OLD | −8.425e-5, −1.432e-5 | −2.107e-5, −3.580e-6 | −5.265e-6, −8.949e-7 | 2.00, 2.00 | 2.00, 2.00 |
| spherical Density metric RHS, NEW | −8.512e-5, −1.426e-5 | −2.115e-5, −3.573e-6 | −5.275e-6, −8.941e-7 | 2.01, 2.00 | 2.00, 2.00 |
| spherical Pressure/velocity metric RHS, both | −2.976e-5, 1.257e-5 | −7.445e-6, 3.144e-6 | −1.861e-6, 7.859e-7 | 2.00, 2.00 | 2.00, 2.00 |
| spherical Metric-jet stress in RHS, both | 4.425e-6, −5.798e-6 | 1.191e-6, −1.428e-6 | 4.088e-7, −3.362e-7 | 1.89, 1.54 | 2.02, 2.09 |
| spherical Direct density, both | 9.976e-10, 4.183e-12 | 5.663e-10, −7.506e-13 | −1.137e-11, −2.302e-13 | 0.82, 5.64* | 2.48*, 1.71 |
| spherical Direct pressure/velocity, both | −2.397e-9, −4.303e-12 | −1.651e-10, −1.627e-13 | −2.652e-12, −5.674e-15 | 3.86, 5.96 | 4.73, 4.84 |
| spherical Direct metric jets, both | −3.314e-6, −1.836e-6 | −8.812e-7, −3.688e-7 | 3.961e-10, 5.016e-12 | 1.91, 11.12* | 2.32, 16.17* |
| spherical Density unit blend within taper support | −8.512e-5, −1.426e-5 | −2.115e-5, −3.573e-6 | −5.275e-6, −8.941e-7 | 2.01, 2.00 | 2.00, 2.00 |
| spherical Density Gauss scalar × node tensor and phase | −1.301e-4, −1.354e-5 | −3.254e-5, −3.385e-6 | −8.136e-6, −8.462e-7 | 2.00, 2.00 | 2.00, 2.00 |
| spherical Whole NEW fixed-mode residual | 2.606e-4, 2.748e-6 | 5.216e-5, 5.483e-7 | −5.799e-13, 6.720e-14 | 2.32, 26.42* | 2.33, 22.96 |
| spherical Remainder beyond tabulated matter and projection errors | 3.744e-4, 1.207e-5 | 8.044e-5, 2.774e-6 | 6.727e-6, 4.443e-7 | 2.22, 3.58 | 2.12, 2.64 |

At 201, changing OLD to NEW reduces the rotating density-RHS |Im error| by 2.32% and the spherical one by 0.379%. The signed change is +2.858e-7 rotating and +5.432e-8 spherical. D1/D2 root changes are +2.056e-7 and +5.431e-8. At rotating 401/801 the replay gives +3.939e-8/+4.837e-9 versus +3.963e-8/+4.886e-9 in the roots. The fixed-vector linearisation differs most at rotating 201. The corresponding Re changes in the replay are +4.864e-5/+5.701e-6/+6.356e-7 rotating and −8.695e-7/−8.011e-8/−9.899e-9 spherical.

The largest resolved non-density Im error at 201 is the regular pressure/velocity metric RHS, +9.353e-6 rotating and +1.257e-5 spherical, with rate about two. Its sign opposes the density error. The metric-jet terms have the density sign in Im. The remainder is also positive (+1.015e-5 rotating, +1.207e-5 spherical). It contains the difference between the coarse metric operator acting on the restricted metric and the reference source, plus the residual of the reference projection on the receiver donor. This audit cannot assign it to a single row. For rotating Re the remainder is largest at 201 and changes sign at 401.

The unit-blend control changes rotating 201 Im by +1.808e-8 and spherical 201 Im by less than 4e-19. The all-star extension returned bad input before the replay. The moment routine requires decreasing enthalpy in active cells, so the control kept the original support. With a Gauss-integrated scalar alone, rotating 201 still has −1.156e-5 Im error. The node-evaluated trial, tensor and phase factors together explain the bulk of the density-RHS discrepancy against this reference. The deposition is at `src/qnm/potential/potential_qnm_mod.f90:461–476,615–623`, and the opposing regular source is at `:842–870` and `src/qnm/potential/potential_closure_mod.f90:185–194`.

## A3. Rotating IL with a fixed equilibrium donor

`bash audit/run-a3.sh` sampled the strict 801 donor through production `regrid_fields` (`src/core/regrid_mod.f90:168–216`), kept the donor scalars and preset eight rays, then solved at step tolerance `1e-12`. Both coarse roots are nodeless, and the 801 root comes from D1.

| SDIV | Own Re ω | Own Im ω | Frozen Re ω | Frozen Im ω |
|---:|---:|---:|---:|---:|
| 201 | 1.4168362453048 | 3.459968612240e-4 | 1.4172483536868 | 3.471407749577e-4 |
| 401 | 1.4172886048919 | 3.457093132886e-4 | 1.4172716316379 | 3.458060771962e-4 |
| 801 | 1.4172767859197 | 3.455226291316e-4 | 1.4172767859197 | 3.455226291316e-4 |

| Donor | 201−401 (Re, Im) | 401−801 (Re, Im) | Signed ratios | Three-grid p (Re, Im) |
|---|---|---|---|---|
| own | −4.5235959e-4, 2.8754794e-7 | 1.1818972e-5, 1.8668416e-7 | −3.8274021e1, 1.5402910e0 | sign reversal, 0.623 |
| freeze | −2.3277951e-5, 1.3346978e-6 | −5.1542819e-6, 2.8344806e-7 | 4.5162356e0, 4.7087912e0 | 2.175, 2.235 |

With own donors, Re reverses its step sign and Im fits p=0.623. Both components have a near-second-order three-grid rate with the 801 donor, despite a larger absolute Im error on the receivers. This isolates the donor's effect on the irregular ladder. At 201, own minus frozen is (−4.12108e-4, −1.14391e-6), and at 401 it is (+1.69733e-5, −9.67639e-8). The individual donor ingredients remain unresolved. The coarse difference can enter through geometry, enthalpy, mass and spin in the grid preparation (`src/qnm/potential/potential_qnm_mod.f90:398–457`). The conditional pole-quadrature root runs were unnecessary.

## A4. Fixed SLy_SRq Lorenz F

`bash audit/run-a4.sh` uses the 801 F vector at `1.4052383153480703 − 2.6573730147280124e-6 i`, frozen left and right coefficients, MDIV 21, eight rays and trials (8,0). It adds no frequency solves. The A2 reference and same-operator replay apply to the displacement closure. Entries are native minus reference in projected μ units with leftᴴ G₈₀₁ right = 1. Rates and sign-change asterisks have the A2 convention.

| Term | 201 (Re, Im) | 401 (Re, Im) | 801 (Re, Im) | Re rates | Im rates |
|---|---|---|---|---|---|
| Metric RHS density-response moment | 1.295e-3, −3.922e-4 | 7.851e-4, −2.224e-4 | −8.762e-5, 6.435e-6 | 0.72, 3.16* | 0.82, 5.11* |
| Metric RHS regular pressure/velocity and remaining density | −1.021e-4, −2.804e-4 | −2.310e-5, −6.673e-5 | −6.156e-6, −1.660e-5 | 2.14, 1.91 | 2.07, 2.01 |
| Metric RHS metric-value stress | 7.515e-5, 2.212e-4 | 1.400e-5, 5.541e-5 | 3.528e-6, 1.385e-5 | 2.42, 1.99 | 2.00, 2.00 |
| Direct Euler inertial term | 8.619e-9, 3.020e-12 | 1.716e-10, −4.345e-14 | −1.281e-11, −4.785e-15 | 5.65, 3.74* | 6.12*, 3.18 |
| Direct Euler pressure/energy term | −6.499e-6, 1.441e-9 | −1.179e-6, 1.942e-10 | 9.568e-8, −1.666e-11 | 2.46, 3.62* | 2.89, 3.54* |
| Direct Euler metric term | 4.086e-5, 4.900e-7 | 5.391e-8, 3.941e-8 | 9.559e-9, −2.482e-9 | 9.57, 2.50 | 3.64, 3.99* |
| Whole fixed-mode residual | 2.845e-3, −3.788e-4 | 1.165e-3, −2.233e-4 | 7.335e-13, 2.504e-14 | 1.29, 30.57 | 0.76, 33.05* |
| Remainder beyond tabulated terms | 1.543e-3, 7.206e-5 | 3.906e-4, 1.042e-5 | 9.014e-5, −3.680e-6 | 1.98, 2.12 | 2.79, 1.50* |

Lorenz is the production max-norm ratio. Raw H, radial momentum and lapse use the Dirac record’s varied projectors, term-relative RMS and `0.05 < r/rₑ < 0.95` mask. “Local” recovers the metric on each grid at the fixed frequency and displacement. “Restricted” samples the 801 metric.

| SDIV / metric | Lorenz | Raw H | Raw momentum | Raw lapse |
|---|---:|---:|---:|---:|
| 201 local | 1.316e-2 | 1.911e-4 | 2.961e-4 | 1.699e-4 |
| 201 restricted | 2.523e-3 | 1.753e-4 | 1.502e-4 | 5.253e-5 |
| 401 local | 6.521e-3 | 1.425e-4 | 1.642e-4 | 7.823e-5 |
| 401 restricted | 5.422e-4 | 7.167e-5 | 3.571e-5 | 2.384e-5 |
| 801 local | 3.246e-3 | 9.289e-5 | 4.463e-5 | 2.733e-5 |
| 801 restricted | 3.246e-3 | 9.289e-5 | 4.463e-5 | 2.733e-5 |

| SDIV / metric | Signed H (Re, Im) | Signed momentum (Re, Im) | Signed lapse (Re, Im) |
|---|---|---|---|
| 201 local | 1.754e-4, −7.610e-6 | 1.601e-5, 2.408e-4 | 1.129e-4, −1.850e-5 |
| 201 restricted | −9.517e-5, −3.669e-6 | 2.720e-6, −8.045e-5 | 2.457e-5, −8.632e-7 |
| 401 local | 1.158e-4, −4.508e-6 | 9.032e-6, 1.497e-4 | 6.010e-5, −1.074e-5 |
| 401 restricted | 8.707e-6, 8.966e-7 | −8.732e-7, 8.677e-6 | 1.842e-5, −4.640e-8 |
| 801 local | 1.810e-5, 8.150e-7 | −8.478e-7, 1.050e-5 | 2.037e-5, 3.693e-8 |
| 801 restricted | 1.810e-5, 8.150e-7 | −8.478e-7, 1.050e-5 | 2.037e-5, 3.693e-8 |

The displacement density-response source changes sign in both channels between 401 and 801 (`src/qnm/quasiradial/displacement_qnm_mod.f90:399–415,997–1006`). Its Im drops in magnitude only 1.76× from 201 to 401, then crosses zero. The two signed Im steps of the whole residual are −1.556e-4 and −2.233e-4. The density steps are −1.698e-4 and −2.288e-4, accounting for the irregularity in this fixed-mode measurement. The opposing regular-source and metric-value Im errors each fall at about second order. In Re, the remainder is the largest term at 201, while the density step is the largest at 401→801.

Local Lorenz violation halves at each refinement. The raw H, momentum and lapse RMS all decrease across the local metrics; the restricted metrics do not follow the local ladder. At 401 the local H and momentum are 1.425e-4 and 1.642e-4. The archived OLD Dirac row used a different mode/donor, so its 1.039e-3 and 1.373e-3 values are context for the normalisation.

## Scope and resources

The largest isolated opposite-sign error in IL is the regular pressure/velocity stress entering the metric RHS (`src/qnm/potential/potential_qnm_mod.f90:842–870`). A comparably large positive remainder prevents a unique attribution of the full cancellation. The dry-endpoint jump is excluded for A1's crossing. The poorer rotating three-grid order tracks the donor, and the SLy irregularity tracks a different term, its displacement density-response source.

The 801 whole-pencil residuals measure reconstruction of the anchor. The resulting 401→801 whole-pencil ratios reflect anchoring. No pole-quadrature root reruns were needed after A3.

The scratch-only `audit_il_anchor`, `audit_il_term_grid`, `reference_stress`, `project_split`, `audit_sly_terms`, `reference_lorenz_stress`, `project_lorenz_split` and `measure_constraints` compose existing bodies found via `rg -n 'potential_node_sources|potential_weak_terms|surface_fitted_quadrature|displacement_grid_rhs|project_monopole_rows' src records/qnm/qnm_dirac_monopole.patch`. The new diagnostic operations are signed fixed-mode contractions, source differences and constraint averages.

The 25 retained timing logs, including retries, total 185.49 s wall inside the lock and 183.74 s CPU. A2's first successful build log was overwritten by its rebuild. Peak RSS was 1.395 GiB (A2 rotating anchor, `/usr/bin/time -l`) and the largest sampled process-tree RSS was 1.277 GiB (A2 rotating 801). Swapouts were flat at 164360. `dev` advanced externally to `2e0b65a2e7e2165750e310d27aa7118b29a09150` during the audit. No tracked changes from this lane.
