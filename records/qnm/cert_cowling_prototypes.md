# E3 and E4 scratch prototypes

Rotating IL uses `test_nonradial_block_rotating` at 201 × 8 from `19f322b`. MPA1_SR χ = 0.50, 801 × 8 uses the E0 weighted-basis replay, `16162dd` plus its archived patch. IL is (12,3), MPA1 IL is m = +2, and displacement is (12,2). Accuracy and parity determine the verdict. Timings are report-only.

## E3 — lazy certification · FAIL

Extend the stable-pass Hermite gate to IL and test the full value pencil before solving jets. With row scaling R, reuse the live LU for `(R⁻¹M)ᴴa = Cᴴl`. The contraction is `lᴴ(D′r+C′Ur)+aᴴR⁻¹(B′r−M′Ur)`. Multiply by `i/(lᴴGr)` to obtain the ω slope. A second adjoint column supplies the nested (6,1) slope. Reflected IL slopes use the conjugate native slope.
E3 uses a 1e-12 relative gap bar for the full slope and nested shift. The nested shift is −μ/μ′. The corrected-root reference uses the full Taylor pencil and its derivative there. The prototype translates the sampled shift by the full-root correction, omitting the change of the nested slope. At two rotating extrema, the adjoint repeated within 1.91e-16. With the same eigenvectors in both routes, the full and nested slope gaps remained 2.07e-12 and 2.51e-12.

| Workload | Full slope gap | Nested slope gap | Nested shift at sample | Nested shift at corrected root | Checks |
|---|---:|---:|---:|---:|---:|
| Rotating IL | 2.07e-12 | 2.51e-12 | 2.51e-12 | 2.76e-12 | 23 |
| MPA1 IL | 6.05e-13 | 6.84e-13 | 6.84e-13 | 7.52e-10 | 12 |
| MPA1 displacement | 8.37e-14 | — | — | — | 34 |

| Workload | Pass 1 cert wall (s) | Pass 2 cert wall (s) | Pass 2 solve wall (s) | Pass 2 solve cut | Value-probe accepts P1/P2 | Returned roots via value probe |
|---|---:|---:|---:|---:|---:|---:|
| Rotating IL | 19.28 → 19.04 | 29.16 → 17.18 | 6.72 → 2.93 | 56.49% | 3/26 | 26/39 |
| MPA1 IL | 38.69 → 38.98 | 59.22 → 36.43 | 11.74 → 6.05 | 48.46% | 3/15 | 15/20 |
| MPA1 displacement | 32.37 → 31.93 | 76.94 → 84.85 | 12.91 → 15.81 | -22.44% | 3/37 | 37/41 |

`apply_potential_weak_adjoint` reuses the weak maps and stencil from `potential_qnm_mod.f90:1820–1851` and `apply_block_inverse` at `perturbation_grid_mod.f90:1000`. The forward projection and `helicity_field_jets` (`qnm_tensor_grid_mod.f90:805`) form trial columns. An adjoint needs their transposed stencil applied to a left vector.

## E4 — compressed Cowling pencil · FAIL

Store the affine and exact corotation matrices and compress the nonzero-pole Cauchy sum by complete-pivot cross interpolation on real targets. The kernel residual is F(w)/[F(p)(w−p)] for the product F of selected zero factors over pole factors, using w = ω + mΩ. One coefficient-form evaluator serves training, polishing and full-pencil certification.
`prepare_cowling_compression` replaces the repeated Cowling contraction in `potential_qnm_mod.f90:1794–1854`. The closest fitter, `aaa_fit` at `qnm_mode_mod.f90:2443`, fits sampled pencils. Setup needs scalar pivots over the known pole set followed by one residue contraction. It reuses `chebyshev_lobatto_points` and BLAS.

The 1e-13 relative bar applies to D, D′ and D″ at L ≤ 50. Below are max Frobenius gaps on 598 points per model, covering both admitted edges and Im ω ∈ [−0.05, 0.05]. Each endpoint passed the original guard. Corotation, NaN and infinity were refused.

| Rank, rotating / MPA1 | Rotating IL | MPA1 IL |
|---|---|---|
| 4 / 4 | 4.73e-01, 2.47e+00, 2.18e+01 | 5.52e-02, 2.45e+00, 1.12e+02 |
| 8 / 8 | 1.94e-02, 2.30e-01, 1.64e+00 | 3.29e-03, 1.76e-01, 6.58e+00 |
| 12 / 12 | 2.44e-03, 5.44e-02, 5.44e-01 | 4.35e-04, 2.80e-02, 1.01e+00 |
| 16 / 16 | 3.11e-04, 1.15e-02, 1.52e-01 | 1.26e-04, 1.71e-02, 9.61e-01 |
| 20 / 20 | 3.94e-05, 1.76e-03, 2.62e-02 | 2.50e-05, 3.71e-03, 2.12e-01 |
| 24 / 24 | 5.29e-06, 2.69e-04, 4.95e-03 | 2.24e-06, 4.47e-04, 3.06e-02 |
| 30 / 30 | 8.49e-07, 5.82e-05, 1.36e-03 | 6.59e-07, 1.51e-04, 1.11e-02 |
| 36 / 36 | 9.41e-09, 6.88e-07, 1.63e-05 | 1.24e-06, 3.54e-04, 3.51e-02 |
| 44 / 44 | 2.07e-09, 2.04e-07, 5.92e-06 | 3.67e-09, 1.18e-06, 1.25e-04 |
| 49 / 50 | 4.09e-11, 4.13e-09, 1.19e-07 | 2.02e-09, 8.08e-07, 9.22e-05 |

Rotating IL used 2332 admitted distinct solver queries (118 breaches), gaps 1.79e-11, 1.95e-09, 6.23e-08. Setup 0.243 s. E0 Cowling phase 10.759 → 0.053 s/1000 calls. Matched D/D′/D″ triplets 29.631 → 0.156 s/1000.
MPA1 IL used 1902 admitted distinct solver queries (0 breaches), gaps 1.53e-14, 1.57e-14, 1.64e-14. Setup 0.972 s. E0 Cowling phase 43.621 → 0.052 s/1000 calls. Matched D/D′/D″ triplets 121.456 → 0.164 s/1000.

## Full-process results

| Prototype / workload | Matched roots | Max ΔRe / ΔIm | Max fraction of allowance | Wall (s), saving | E0 cert share (%) | E0 Cowling share (%) |
|---|---:|---|---:|---:|---:|---:|
| E3 Rotating IL | 20/19 | 3.60e-14 / 4.16e-15 | 0.013 | 113.07 → 95.72, 15.35% | 42.84 → 37.84 | 22.92 → 22.19 |
| E3 MPA1 IL | 20 | 2.86e-13 / 1.27e-12 | 0.217 | 220.27 → 197.52, 10.33% | 44.45 → 38.18 | 31.54 → 34.30 |
| E3 MPA1 displacement | 41 | 0.00e+00 / 0.00e+00 | 0 | 182.75 → 191.26, -4.66% | 59.81 → 61.06 | 0.00 → 0.00 |
| E4 Rotating IL | 20/19 | 1.33e-13 / 4.55e-15 | 0.0361 | 114.28 → 88.08, 22.92% | 41.73 → 50.61 | 23.28 → 0.15 |
| E4 MPA1 IL | 20 | 2.82e-13 / 1.80e-12 | 0.282 | 221.79 → 148.17, 33.19% | 44.33 → 59.70 | 31.37 → 0.07 |

Every root paired one to one with identical node counts and zero incomplete windows. Each component met both per-root allowances, `max(certificate, 1e-12) × |ω|`. The rotating golden comparator passed on both sides.
Timed peak RSS 2.41 GiB, zero swapouts. Astra file activity appeared in early E4 baseline samples. PID attribution was unavailable there. The repeat rule did not trigger.
Unchecked scope includes E3 outside-in vacuum omission and a spherical E4 end-to-end run. The TSV retains both certificates, per-pass phases, rank data and resource records. The archive contains runnable scratch patches, raw logs, replay and digest.
