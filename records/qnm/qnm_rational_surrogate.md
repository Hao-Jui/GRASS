# Rational surrogate for the projected \(m=0\) QNM pencil

_2026-11-20 · Scratch measurement at dev `a45e41b8d5fea5e8bcc855c667a0bb0002d94009`._

---

## 🔬 Method

The \(N=1,\ K=100,\ e_c=2.0\times10^{15}\ {\rm g\,cm^{-3}}\) reference uses a 401×21 background and 401×8 displacement closure. Real frequencies span [0.3, 11.6]. Trials are (8,0) for the sphere and (5,2) at axis 0.80. R0 reuses the archived survey background builder and calls `prepare_survey_trial` and `evaluate_survey_trial` with the landed search options. It writes \(G\) and the unscaled \(S\) as binary stream data. The five byte comparisons per model independently prepare the standalone coefficient-form evaluator for the same trial set, grid and frequencies. See `drivers/dump_rational_samples.f90:62–100` and `src/qnm/quasiradial/displacement_qnm_mod.f90:901,978,1013–1015`.

```mermaid
flowchart LR
    accTitle: Rational QNM measurement
    accDescr: The landed endpoint supplies true projected pencils and a separate metric determinant contour. Offline fits yield candidates compared with the archived certified survey.
    metric["Landed metric block LU"] --> pencil["True projected pencil samples"]
    pencil --> rational["Shared-weight AAA"]
    rational --> roots["Projected surrogate roots"]
    roots --> compare["Archived certified roots"]
    metric --> contour["Local determinant winding"]
    rational --> poles["Surrogate poles and residues"]
    contour --> poles
```

R1–R3 use set-valued AAA with one set of scalar weights and support frequencies for all entries of \(S\). Greedy selection maximises the unscaled matrix Frobenius residual, and an SVD of the vertically stacked divided differences determines the weights. The relative fit test divides the maximum residual by the largest training-pencil Frobenius norm. The reported non-support or held-out error uses the largest dense-pencil Frobenius norm. Fit coordinates map the real band onto [−1,1]. No pole cleanup enters the fit.[^1]

A barycentric numerator pencil gives complex candidates. Shift-invert on block differences removes the common-block kernel exactly. Candidates in the landed Bernstein ellipses (\(\rho=1.1\)) over the real band are polished on the smallest-modulus eigenvalue \(\mu\) of \((R,G)\), using Newton with the analytic barycentric derivative. A fixed Gram Cholesky congruence gives the same generalized eigenvalues. The polished \(|\mu|/\|R_{\rm whitened}\|_F\) must be at most \(10^{-11}\). Both shifts are checked independently. The rotating acceptance region uses the two final children of [4.5375, 5.9500], as in the archived run. The ellipse and locality follow `src/qnm/qnm_mode_mod.f90:653,673–700,769,888–892,930–947`.

Found/missed/false means one-to-one proximity to the W-8 certified roots within the landed locality \(10^{-3}\) times the local half-width. Reported root gaps are \(|\omega_{\rm fit}-\omega_{\rm ref}|/|\omega_{\rm ref}|\) on matches before certification. The archived per-root certification tolerance is scored separately. False means unmatched to the archived survey. R2 rounds the ideal equispaced positions to the nearest of the 300 grid indices with ties rounded upward. Its index rule is \(1+\lfloor 299j/(n-1)+1/2\rfloor\), \(j=0,\ldots,n-1\). [M] Maximum node displacement is 0.0188963 for every subset. The `SUBSET` lines save all indices.

In R3, a flag means matrix residue norm below \(10^{-10}\) times the largest in that fit or proximity within \(10^{-6}\) to a polished quotient zero. Near-pole polishing includes candidates outside the real-window ellipses. R4 defines a stable nearby pole as one at distance at most 1.0 from the real segment, above the residue threshold, with a \(10^{-6}\)-fit pole within \(10^{-3}\). The large-residue count before that cross-tolerance test is also reported. The R4 operator probe accumulates row-scale logs and complex pivot phases from the landed block LU and takes the first contour moment of the de-wound log determinant. See `drivers/dump_rational_samples.f90:120` and `src/perturbation/perturbation_grid_mod.f90:288,435,463`.

[^1]: Lietaert, Meerbergen, Pérez and Vandereycken, *Automatic rational approximation and linearization of nonlinear eigenvalue problems*. https://doi.org/10.1093/imanum/draa098

## 🧪 Reproduction

Run from `/private/tmp/claude-501/-Users-horay-ptmp-GRASS/7b9f980c-6b04-4847-963a-de3beb916ebc/scratchpad/rational`. The `tree/` archive is the pinned Git tree. Use a fresh scratch copy for reproduction because the sampler refuses to overwrite its binary streams. The commands take the suite lock individually for the Release build and solver runs. NumPy analysis uses one thread outside the lock. The W-8 certified roots and tolerances come from `logs/W-{sphere,rotating}-8.log`, reproduced by the window-count commands in `records/qnm/qnm_survey_degree6.md:148–162`.

```sh
/bin/zsh ./locked.zsh /bin/zsh ./build.zsh "$PWD/tree" "$PWD/build" grass_ci_lib > logs/build.log 2>&1
/bin/zsh ./locked.zsh /bin/zsh ./link.zsh > logs/link.log 2>&1
/bin/zsh ./sample.zsh sphere > logs/sphere.log 2>&1
/bin/zsh ./sample.zsh rotating > logs/rotating.log 2>&1
/bin/zsh ./analyze.zsh smoke > logs/smoke.log 2>&1
/bin/zsh ./analyze.zsh sphere > logs/fit-sphere.log 2>&1
/bin/zsh ./analyze.zsh rotating > logs/fit-rotating.log 2>&1
```

[P] Before launch, prior survey and Taylor sample timings put the sphere at about 4½ min including the contour and axis 0.80 at about 6 min. Block storage gives about 1.1 GB per three-term operator. Two independent setups and one sample/assembly workspace put expected solver RSS below 5 GiB.

[M] Release archive build and link took 22.40 s and 0.36 s wall, and 30.95 s and 0.39 s total CPU. EOS MD5 `672a8a1fbbd060f0ac746c7d63fa1c2d` matches the degree-6 record. R0 byte checks use 1-based indices 1, 76, 150, 225, 300. The dumped Gram condition numbers match the archived selected trials.

[M] The disposable NumPy harness recovered both known complex roots and a shared pole of an analytic test pencil to \(10^{-12}\), reproduced its exact support values, verified the analytic derivative, and refused invalid samples. An initial offline spectrum assertion isolated a numerical nonzero eigenvalue of the redundant shared-block direction. `logs/pole-spectrum-diagnostic.log` shows the extra eigenvalue across both shifts with nonzero denominator leading coefficient. Quotienting the common-block kernel removed it. The true-sample streams were reused.

| [M] Run | Dense pencils | Extra identity / contour factors | Wall / total CPU (s) | Peak RSS (GiB) |
|---|---:|---:|---:|---:|
| Sphere | 300 | 5 / 32 | 286.73 / 286.31 | 3.04 |
| Axis 0.80 | 300 | 5 / 0 | 350.08 / 349.67 | 3.29 |

[M] Both sets completed five byte-identical checks with one factorization per pencil. Swapouts stayed at 136736 across locked jobs. The offline sphere and axis 0.80 analyses took 1.05 and 10.98 s wall with 0.24 and 2.81 GiB peak RSS.

The reuse search was `rg -n 'subroutine.*(factor|det)|function.*(det|polynomial_pencil)|subroutine zggev|function.*rational|Loewner|Froissart' src tests`, plus `rg -n 'pencil.only|pencil_only|pade_pencil|rational|determinant|logdet' src/qnm src/neutral tests/qnm` and the earlier Taylor scratch. The added Fortran program reuses the survey endpoints and `model_at.inc`. Its sole added procedure `metric_logdet` reads the Schur LU pivots left by `solve_block_system` and adds the logarithmic determinant reduction. The Taylor scratch `pade_pencil` fits series moments instead of sampled matrices. The nearest existing root code is `polynomial_pencil`, `polynomial_matrix_value` and `model_mu` in `qnm_mode_mod.f90:1026,1006,661`. Their numerator and evaluation bases lack the shared barycentric denominator. The offline additions live in `logs/fit_aaa.py`: sample/reference readers `read_samples` and `certified_roots`, `evaluate` and `aaa`, `whiten`, `barycentric_spectrum` and `pole_data`, `local_windows` and `window_halves`, `matrix_derivative` and `newton_polish`, `distinct_append` and `model_roots`, `compare`, `root_metrics`, `run`, `contour` and `smoke_test`.

## 📊 R1 · Dense fits

[M] Pencils used for support selection per fit = 300. The complete complex pole and residue lists, individual root errors and unmatched candidates are in the `POLE`, `MATCH`, `MISSED` and `FALSE` rows of `logs/fit-{sphere,rotating}.log`. Residue norms are in the original units of \(S\) and \(\omega\).

| Model | Fit tolerance | \(m\) | Poles | Non-support error | Found/missed/false | Max rel. root gap | Within archived tolerance |
|---|---:|---:|---:|---:|---:|---:|---:|
| Sphere | 1e-04 | 8 | 7 | 6.408e-05 | 5/1/1 | 6.719e-05 | 0/6 |
| Sphere | 1e-06 | 14 | 13 | 9.141e-07 | 6/0/0 | 5.367e-05 | 0/6 |
| Sphere | 1e-08 | 23 | 22 | 7.624e-09 | 6/0/0 | 2.633e-07 | 0/6 |
| Axis 0.80 | 1e-04 | 10 | 9 | 9.138e-05 | 17/15/14 | 1.013e-04 | 0/32 |
| Axis 0.80 | 1e-06 | 17 | 16 | 7.154e-07 | 32/0/0 | 1.454e-04 | 0/32 |
| Axis 0.80 | 1e-08 | 25 | 24 | 4.085e-09 | 32/0/0 | 1.319e-06 | 0/32 |

## 📉 R2 · Restricted training sets

[M] The held-out column uses all remaining dense grid points. The 9-point fits at the two tighter tolerances and the 17-point rotating fit requested at \(10^{-8}\) used all available support slots with one fitting point left. Their training residuals exceeded the requested tolerances.

| Model | Inputs | Fit tolerance | \(m\) | Train error | Held-out error | Found/missed/false | Max rel. root gap | Within archived tolerance |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Sphere | 9 | 1e-04 | 8 | 1.680e-05 | 1.082e-01 | 0/6/4 | — | 0/6 |
| Sphere | 9 | 1e-06 | 8 | 1.680e-05 | 1.082e-01 | 0/6/4 | — | 0/6 |
| Sphere | 9 | 1e-08 | 8 | 1.680e-05 | 1.082e-01 | 0/6/4 | — | 0/6 |
| Sphere | 17 | 1e-04 | 8 | 5.506e-05 | 6.037e-05 | 4/2/2 | 5.198e-05 | 0/6 |
| Sphere | 17 | 1e-06 | 11 | 8.929e-07 | 2.752e-06 | 6/0/0 | 1.115e-04 | 0/6 |
| Sphere | 17 | 1e-08 | 15 | 2.477e-09 | 2.810e-06 | 6/0/0 | 6.123e-05 | 0/6 |
| Sphere | 33 | 1e-04 | 8 | 5.090e-05 | 5.097e-05 | 5/1/1 | 1.482e-04 | 0/6 |
| Sphere | 33 | 1e-06 | 16 | 9.265e-07 | 9.805e-07 | 6/0/0 | 1.102e-04 | 0/6 |
| Sphere | 33 | 1e-08 | 22 | 6.591e-09 | 1.573e-07 | 6/0/0 | 9.696e-08 | 0/6 |
| Sphere | 65 | 1e-04 | 8 | 7.263e-05 | 7.273e-05 | 5/1/1 | 7.796e-05 | 0/6 |
| Sphere | 65 | 1e-06 | 14 | 8.955e-07 | 8.963e-07 | 6/0/0 | 3.129e-05 | 0/6 |
| Sphere | 65 | 1e-08 | 23 | 7.635e-09 | 1.111e-08 | 6/0/0 | 3.952e-08 | 0/6 |
| Axis 0.80 | 9 | 1e-04 | 8 | 1.234e-05 | 2.864e-01 | 0/32/21 | — | 0/32 |
| Axis 0.80 | 9 | 1e-06 | 8 | 1.234e-05 | 2.864e-01 | 0/32/21 | — | 0/32 |
| Axis 0.80 | 9 | 1e-08 | 8 | 1.234e-05 | 2.864e-01 | 0/32/21 | — | 0/32 |
| Axis 0.80 | 17 | 1e-04 | 10 | 4.976e-05 | 4.970e-05 | 18/14/14 | 9.836e-04 | 0/32 |
| Axis 0.80 | 17 | 1e-06 | 14 | 5.089e-07 | 2.415e-06 | 32/0/0 | 1.479e-04 | 0/32 |
| Axis 0.80 | 17 | 1e-08 | 16 | 3.502e-08 | 8.601e-04 | 22/10/10 | 3.158e-04 | 0/32 |
| Axis 0.80 | 33 | 1e-04 | 10 | 8.133e-05 | 8.336e-05 | 17/15/14 | 1.216e-04 | 0/32 |
| Axis 0.80 | 33 | 1e-06 | 17 | 7.303e-07 | 8.027e-07 | 32/0/0 | 1.101e-05 | 0/32 |
| Axis 0.80 | 33 | 1e-08 | 24 | 9.728e-09 | 1.297e-07 | 32/0/0 | 2.811e-06 | 2/32 |
| Axis 0.80 | 65 | 1e-04 | 11 | 4.771e-05 | 4.765e-05 | 20/12/12 | 9.287e-04 | 0/32 |
| Axis 0.80 | 65 | 1e-06 | 17 | 8.163e-07 | 8.295e-07 | 32/0/0 | 1.878e-05 | 0/32 |
| Axis 0.80 | 65 | 1e-08 | 25 | 3.401e-09 | 3.362e-09 | 32/0/0 | 2.055e-06 | 2/32 |

[M] The largest difference between retained roots from the two independent shifts was \(2.11\times10^{-14}\) in \(\omega\), with identical counts and zero refused in-ellipse candidates. Every reported root is a surrogate root before true-evaluation certification. The certified references test agreement with the landed search for these two backgrounds. Completeness between samples and on other backgrounds remains unverified.

## 🔎 R3 and R4 · Pole checks

| [M] Dense \(10^{-8}\) fit | Flagged pole | Residue norm | Pole–zero gap | Distance to band | Large-residue within 1.0 | Stable within 1.0 |
|---|---:|---:|---:|---:|---:|---:|
| Sphere | \(5.21548606+0.42177650i\) | 1.33052 | \(4.69\times10^{-9}\) | 0.42178 | 4 | 1 |
| Axis 0.80 | \(4.85895585+0.25902274i\) | 2.27046 | \(4.47\times10^{-8}\) | 0.25902 | 4 | 1 |

[M] Each dense fit has one proximity flag and zero low-residue flags. Neither flagged pole lies within 0.05 of the real band. The seeded spherical perturbation multiplied each matrix by an independent real factor \(1+10^{-12}U[-1,1]\), with maximum realised perturbation \(9.95\times10^{-13}\). It kept 6 roots and 22 poles, with maximum nearest-root change \(1.52\times10^{-10}\) and maximum nearest-pole change 0.0397. The nearby stable pole moved \(1.90\times10^{-9}\). Restricted-fit flags are logged under `FROISSART` as well.

[M] The 32-factorization counterclockwise contour of radius \(10^{-3}\) at \(5.2155+0.4218i\) gave winding +1. Maximum phase increment was 0.296 rad. Both alternating half-contours also gave +1, and their first moments agreed with the full contour to \(1.1\times10^{-12}\). The zero was \(5.21548669+0.42177955i\), \(3.12\times10^{-6}\) from the stable spherical surrogate pole. That pole triggered the proximity screen even with the independently checked operator zero. The stable axis-0.80 pole matched across fit tolerances. Operator validation covered the one spherical contour.

## 🎯 R5 · Sample economy

[M] The smallest tested input count with full locality matches and zero false roots is 17 for each model. At \(10^{-6}\), the max relative pre-certification gaps are \(1.11\times10^{-4}\) and \(1.48\times10^{-4}\). These counts save 50/67 spherical samples (74.6%) and 76/93 axis-0.80 samples (81.7%) against the landed search stage. At \(10^{-8}\), the corresponding minima are 17 and 33, saving 50 and 60 samples. None of the 17-input fits met the archived certification tolerance for any matched root.

[M] At 17 inputs the tighter axis-0.80 fit raised held-out error from \(2.42\times10^{-6}\) to \(8.60\times10^{-4}\), missed 10 roots and added 10 unmatched candidates. Better training error alone was insufficient to predict root recovery.

[P] A production path needs adaptive true-sample selection and an independent error/completeness check, a shared-weight fit and rational candidate extraction routine, a pole-aware acceptance guard and a window fallback. The present condition-checked true certification remains the acceptance step. Count savings measure the search stage. Total cost and root recovery after true certification remain unmeasured.
