# Taylor moments of the m=0 metric solve

_2026-11-20 · Scratch feasibility measurement at dev `e287925fc2fd17f4ecf33a8fa742e2fe810a07d2`._

---

## 🔬 Method

One guarded block polynomial in \(\lambda=i\omega\) from `prepare_displacement_qnm` and `quadratic_block_terms` (`displacement_qnm_mod.f90:106,223`, `qnm_tensor_grid_mod.f90:446`). For stored \(C_j\), the two recurrence multipliers are \(iC_1-2\omega_0 C_2\) and \(-C_2\). `quadratic_block_value` and `block_row_scale` form the centre matrix and its fixed row scale (`qnm_tensor_grid_mod.f90:512,412`). `solve_block_system` reuses one `block_sample_factor` for the initial solution and all moments (`perturbation_grid_mod.f90:288,435,475`). The recurrences use unscaled RHS and operator blocks before the solve applies the centre scale.

The RHS worker evaluates the existing zero-metric closure at its fluid nodes and divides the stress by \(\chi=(1-s)e^{-i\omega\phi}\) before helicity packing (`displacement_qnm_mod.f90:398–415`, `qnm_tensor_grid_mod.f90:155`). The projection multiplies the interpolated helicity columns by \(\chi\) at the quadrature nodes, then adds the direct fluid term in the weak Euler rows (`displacement_qnm_mod.f90:451–491,545–555`). The Fourier projection samples this full affine map applied to the finite \(Y_{K_\max}\) polynomial on a circle. Its radius is capped at 0.5 and shrunk until each \(\rho_S^k\|Y_k\|\) is at most \(\|Y_0\|\). T3 supplies \(Y_K\) to the same projection at the requested frequency.

```mermaid
flowchart LR
    accTitle: Metric moment measurement paths
    accDescr: Right-hand-side samples feed one factorised recurrence. Taylor pencils and exact projection are compared against fresh metric solves.
    rhs["RHS circle"] --> moment["One LU and moment solves"]
    moment --> expanded["Fourier coefficients of projected moments"]
    moment --> direct["Reconstructed metric and exact projection"]
    expanded --> compare["Compare Y, S and window roots"]
    direct --> compare
    truth["Fresh metric solve and projected pencil"] --> compare
```

Each spherical model-root shift compares the closest polished root of the same fixed degree-12 Chebyshev window model. The true model uses actual pencils and condition-checked evaluations for its certificate. The Taylor model reports polished candidates before certification (`qnm_mode_mod.f90:374–379,620,665,730`). The rotating shift is the largest of the nearest-root differences. The sample timing uses all 13 true nodes once, with the degree-6 timing taken from the seven nested nodes. Positive \(\delta=0.47\) and both actual endpoints must pass for a reported order to meet the \(10^{-8}\) pencil bar.

## Reproduction

Scratch at `/private/tmp/claude-501/-Users-horay-ptmp-GRASS/7b9f980c-6b04-4847-963a-de3beb916ebc/scratchpad/taylor`. The pinned source archive, `scratch.patch`, preparation scripts, driver and namelists are there. GNU Fortran 15.2.0, Accelerate/FFTW, CI background 401×21 and QNM grid 401×8. The polytrope has \(N=1\), \(K=100\) and \(e_c=2\times10^{15}\). The sphere uses trials (8,0) and \(n_t=9\). Axis ratio 0.80 uses (5,2) and \(n_t=32\).

```sh
/bin/zsh ./locked.zsh /bin/zsh ./build.zsh > log/build.log 2>&1
/bin/zsh ./run.zsh sphere rotating
awk -f verify.awk log/sphere.log log/rotating.log
awk -f summarize.awk log/sphere.log log/rotating.log
```

[M] Both jobs finished under the suite lock, with two build workers and one solver thread. The verifier found 3 windows, 43 moment rows, 72 probe rows and 3 complete timing rows. Wall / total CPU were 73.28 / 73.10 s and 47.42 / 47.40 s. Peak RSS was 2.70 and 3.05 GiB. Swapouts stayed at 136736. The rotating peak exceeded the 3 GiB planning estimate by 0.05 GiB. The first build log records a duplicate scratch export of `polynomial_matrix_value`, removed before the successful build.

Reuse search and scratch additions:

- `rg -n 'block.*(matvec|multiply|product)|subroutine .*fft|call .*fft|block_first\(b-1\):first-1|subroutine (segment_samples|segment_model)|polynomial_matrix_value' src tests`. Moved the existing RHS and projection loops into `build_displacement_rhs` and `project_displacement_pencil` (locations above), the residual products into `subtract_block_product` (`perturbation_grid_mod.f90:410–421`), and the DFT sum into `circle_fourier_add` (`qnm_mode_mod.f90:582–589`). Reused `polynomial_matrix_value` (`:983`), the fixed-degree hook (`:374–379`), and the earlier scratch `model_at` and background initialization.
- `rg -n -i 'pad[eé].*(pencil|matrix|moment)|log.*norm.*radius' src records/qnm`. The scratch driver adds `elapsed`, `require_ok`, `measure_window`, `fit_log_radius`, `window_sample` and the conditional `pade_pencil`. The nearest matrix-series evaluator is `polynomial_matrix_value`. The driver owns timing and orchestration, the norm fit, and the conditional rational fit. The rational fit was never invoked.

## T0 and T1

[M] In spherical 3.60, spherical 5.48 and rotating 3.60 order, centre relative \(Y/S\) gaps were \(1.30\times10^{-14}/2.10\times10^{-16}\), \(8.20\times10^{-14}/1.86\times10^{-15}\) and \(2.93\times10^{-14}/9.31\times10^{-15}\). Centre reciprocal condition estimates were \(2.39,1.39,1.93\times10^{-7}\). Each recurrence used one LU. The quadratic degree guards gave relative gaps 1.47e-16 for the sphere and 3.91e-16 for the rotating model.

[M] The RHS-only DFT used 64 points at radius 2. At \(\delta=1.5\), the order-16 RHS errors were \(2.83,2.82,2.93\times10^{-16}\) against the \(10^{-12}\) bar. The projection DFT used 64/64/32 nodes at radius 0.5. Its \(S_0\) gaps were \(2.54,2.41,9.76\times10^{-15}\).

## T2, T3 and T5

[M] Each probe shows relative \(Y\) in the Euclidean grid-plus-trials norm, the Taylor-expanded \(S\) error and the exact-projection \(S\) error, in that order. Both pencil errors use Frobenius norms. Root shifts use the Taylor-expanded pencil and the true degree-12 model.

| Sphere centre | Order | δ=0.10 | δ=0.20 | δ=0.47 | δ=0.94 | δ=1.50 | Relative root shift |
|---:|---:|---|---|---|---|---|---:|
| 3.60 | 2 | 5.74e-05 / 5.77e-06 / 2.32e-06 | 4.74e-04 / 4.95e-05 / 2.10e-05 | 6.97e-03 / 7.99e-04 / 4.01e-04 | 7.70e-02 / 1.05e-02 / 7.15e-03 | 4.52e-01 / 8.56e-02 / 7.66e-02 | 6.28e-08 |
| 3.60 | 4 | 3.41e-07 / 2.32e-08 / 1.44e-08 | 1.12e-05 / 7.99e-07 / 5.16e-07 | 8.69e-04 / 7.10e-05 / 5.03e-05 | 3.25e-02 / 3.58e-03 / 2.93e-03 | 3.89e-01 / 6.86e-02 / 6.57e-02 | 1.27e-11 |
| 3.60 | 6 | 1.20e-09 / 8.57e-11 / 4.71e-11 | 1.49e-07 / 1.16e-08 / 6.46e-09 | 5.86e-05 / 5.58e-06 / 3.32e-06 | 9.14e-03 / 1.13e-03 / 8.19e-04 | 3.24e-01 / 5.71e-02 / 5.36e-02 | 1.87e-13 |
| 3.60 | 8 | 1.19e-11 / 3.41e-13 / 3.29e-13 | 5.76e-09 / 1.82e-10 / 1.73e-10 | 1.11e-05 / 4.83e-07 / 4.52e-07 | 4.51e-03 / 3.64e-04 / 3.39e-04 | 2.56e-01 / 4.43e-02 / 4.19e-02 | 1.88e-13 |
| 3.60 | 10 | 2.79e-13 / 2.71e-14 / 2.54e-14 | 4.00e-10 / 6.32e-12 / 1.06e-11 | 3.99e-06 / 6.67e-08 / 1.25e-07 | 5.04e-03 / 1.23e-04 / 2.33e-04 | 5.27e-01 / 4.01e-02 / 5.83e-02 | 1.88e-13 |
| 3.60 | 12 | 4.27e-13 / 2.78e-14 / 2.77e-14 | 2.32e-11 / 3.79e-13 / 6.66e-13 | 1.28e-06 / 2.19e-08 / 4.28e-08 | 6.77e-03 / 1.45e-04 / 3.29e-04 | 1.46e+00 / 3.74e-02 / 1.17e-01 | 1.88e-13 |
| 3.60 | 16 | 4.24e-13 / 2.78e-14 / 2.76e-14 | 1.81e-12 / 4.62e-14 / 4.66e-14 | 6.92e-08 / 1.43e-09 / 2.49e-09 | 6.21e-03 / 1.58e-04 / 3.20e-04 | 9.52e+00 / 3.50e-01 / 8.52e-01 | 1.01e-13 |
| 5.48 | 2 | 5.00e-03 / 7.86e-04 / 8.64e-04 | 3.79e-02 / 5.66e-03 / 6.41e-03 | 4.12e-01 / 5.63e-02 / 6.89e-02 | 2.36e+00 / 3.18e-01 / 4.41e-01 | 6.72e+00 / 9.78e-01 / 1.54e+00 | 2.52e-08 |
| 5.48 | 4 | 2.02e-04 / 3.17e-05 / 3.48e-05 | 6.12e-03 / 9.12e-04 / 1.03e-03 | 3.68e-01 / 5.01e-02 / 6.14e-02 | 8.42e+00 / 1.13e+00 / 1.57e+00 | 6.11e+01 / 8.84e+00 / 1.40e+01 | 4.52e-09 |
| 5.48 | 6 | 8.13e-06 / 1.28e-06 / 1.40e-06 | 9.87e-04 / 1.47e-04 / 1.67e-04 | 3.27e-01 / 4.46e-02 / 5.47e-02 | 3.00e+01 / 4.03e+00 / 5.59e+00 | 5.54e+02 / 8.02e+01 / 1.27e+02 | 4.41e-09 |
| 5.48 | 8 | 3.28e-07 / 5.15e-08 / 5.67e-08 | 1.59e-04 / 2.37e-05 / 2.69e-05 | 2.92e-01 / 3.98e-02 / 4.87e-02 | 1.07e+02 / 1.44e+01 / 1.99e+01 | 5.03e+03 / 7.28e+02 / 1.15e+03 | 4.41e-09 |
| 5.48 | 10 | 1.32e-08 / 2.08e-09 / 2.29e-09 | 2.57e-05 / 3.83e-06 / 4.34e-06 | 2.60e-01 / 3.54e-02 / 4.34e-02 | 3.81e+02 / 5.12e+01 / 7.11e+01 | 4.56e+04 / 6.61e+03 / 1.05e+04 | 4.41e-09 |
| 5.48 | 12 | 5.33e-10 / 8.37e-11 / 9.20e-11 | 4.15e-06 / 6.18e-07 / 7.01e-07 | 2.32e-01 / 3.16e-02 / 3.87e-02 | 1.36e+03 / 1.83e+02 / 2.53e+02 | 4.14e+05 / 6.00e+04 / 9.51e+04 | 4.41e-09 |
| 5.48 | 16 | 1.52e-12 / 3.23e-13 / 3.47e-13 | 1.08e-07 / 1.61e-08 / 1.82e-08 | 1.84e-01 / 2.51e-02 / 3.07e-02 | 1.73e+04 / 2.32e+03 / 3.22e+03 | 3.41e+07 / 4.94e+06 / 7.83e+06 | 6.12e-08 |

| Axis 0.80 order (centre 3.60) | δ=0.20 | δ=0.47 | Relative root shifts |
|---|---|---|---|
| 8 | 3.03e-08 / 1.76e-08 / 1.22e-08 | 7.37e-05 / 5.42e-05 / 4.15e-05 | 4.37e-09, 5.74e-12 |

[M] Exact projection gave the smaller pencil error in 23 of 35 spherical 3.60 probes and both rotating probes. The Taylor-expanded projection was better in all 35 spherical 5.48 probes. At spherical 3.60 and \(\delta=0.10\), orders 10–16 gave a pencil floor near \(2.7\times10^{-14}\). The \(Y\) error reached \(2.79\times10^{-13}\) at order 10 and then rose to about \(4.2\times10^{-13}\). At \(\delta=0.94\) both pencils gave their best result at order 10. At \(\delta=1.50\) the best orders were 12 for the Taylor pencil and 8 for exact projection.

[M] At spherical 5.48, \(\delta=0.10\) passed the pencil bar at order 10 and still improved through order 16. At \(\delta=0.20\) order 16 was the best observed and reached \(1.61\times10^{-8}\) with the Taylor pencil. At \(\delta=0.47\) error still fell through order 16, with Taylor log error slope −0.0576 per order from 12 to 16. Both pencils grew throughout the orders tested at 0.94 and 1.50.

[M] The checked spherical baseline roots were \(3.573506767746599-5.0723376255\times10^{-5}i\) and \(5.448666411687280-8.3820404923\times10^{-7}i\). In the 5.48 window the order-12 Taylor root was \(3.38\times10^{-14}\) from the checked root in relative terms, while the true degree-12 candidate was \(4.41\times10^{-9}\) away. At order 16 the Taylor root gap to the checked root rose to \(6.54\times10^{-8}\). Model counts matched at every order tested, one in each spherical window and two in the rotating window.

## T4 and rotating cost

[M] Seconds below. The core includes the initial solve, one LU, the specified moment count and 13 exact projections. Full adds the RHS circle, its DFT and centre/recurrence-block formation. The shared coefficient model setup is outside both the Taylor and true timings. Expanded-projection preparation took 7.02, 7.03 and 9.93 s and is outside the T3 timings. Once prepared, the expanded pencil cost 2.71, 2.69 and 17.5 µs per probe. The 5.48 true timing reuses the coincident upper-endpoint probe, which also captures the grid solution.

| Window | Timed order | LU | Initial solve | Moment (backsolve) | RHS/node | T3/node | Core | Full | True 7 | True 13 | Max sampled T3 error in window |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Sphere 3.60 | 16 | 0.5556 | 0.1069 | 0.1471 (0.0568) | 0.00899 | 0.1097 | 4.4420 | 5.2299 | 5.7171 | 10.5996 | 2.21e-09 |
| Sphere 5.48 | 16 | 0.5504 | 0.1059 | 0.1454 (0.0567) | 0.00893 | 0.1097 | 4.4098 | 5.1720 | 5.7255 | 10.6238 | 3.95e-02 |
| Axis 0.80, 3.60 | 8 | 0.5555 | 0.1546 | 0.2231 (0.1023) | 0.02758 | 0.3104 | 6.5302 | 8.8059 | 7.5311 | 14.0153 | 3.87e-05 |

[M] Only spherical 3.60 met the window bar, at order 16. Core cost was 0.777× / 0.419× the 7 / 13 true baseline. Full cost was 0.915× / 0.493×. Diagnostic full ratios for sphere 5.48 and axis 0.80 were 0.903× / 0.487× and 1.169× / 0.628× respectively.

## T6 and T7

[M] Fitting \(\log\|Y_k\|\) over spherical orders 10–16 gave radii 0.89192 and 0.49786. At 3.60 the observed eight-digit reach of 0.47 was 0.53 of the fitted radius. The last norm ratio gave 1.01230 and the inferred pole moved from \(3.676+0.691i\) to \(3.590+1.012i\), so the distance to the nearest determinant zero remains undetermined there.

[M] At 5.48 the last norm ratio gave 0.4978607. The one-pole estimate was \(5.21548672+0.42177956i\) with relative fit defect \(2.63\times10^{-8}\) and a final shift of \(5.84\times10^{-8}\). The last passing probe at 0.10 was 0.20 of this inferred distance. At 0.47 (0.94 of that distance) only about 1.5 digits remained in the exact projection. The fit exceeds the 0.47 half-width, so T6 did not trigger. The rotating fit over orders 2–8 was 1.28766 with no stable pole estimate or passing probe.

[P] Production would need reusable RHS/projection entry points and a fixed-centre recurrence (`displacement_qnm_mod.f90:398–491`, `perturbation_grid_mod.f90:288–421`), plus window error control with true-sample fallback and checked root certification (`qnm_mode_mod.f90:481,730,892–917`). Certification filters generated candidates. Missing candidates remain a completeness risk. Determinant zeros, between-node accuracy and completeness beyond the tested windows remain unverified.
