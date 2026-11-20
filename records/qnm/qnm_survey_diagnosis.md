# Why the radial QNM survey took 309 evaluations

_Diagnosed 2026-11-19–20 against detached worktree `b70dbed`. [M] denotes measured evidence, including archived runs. [P] denotes inference, a control choice or a cost prediction._

## Known answer first

[M] The seeded F root was `0.72560166969436 - 4.0745605781660e-6 i` in 11 evaluations, status 0. Its relative gap was 3.3e-13 against `b10C_201.log` and 1.57e-12 against Muller from the same seed. Total wall was 8.22 s.
[M] The archived 309 calls used per-frequency assembly. Coefficient form took 308 calls and 109 s at 201×6, and 310 calls and 443 s at 401×8, with setup timed separately. [Step C record](qnm_block_assembly_smodel_3.md)

Commands ran from the worktree with `D=/private/tmp/claude-501/-Users-horay-ptmp-GRASS/7b9f980c-6b04-4847-963a-de3beb916ebc/scratchpad/survey_diag`.
Drivers linked to `build/libgrass_ci.a`. Solver calls ran alone under `/usr/bin/time -l` with `VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1`. [M] Maximum RSS was 0.77 GB.

```sh
/bin/zsh "$D/../drv/build_driver.zsh" "$PWD/build" "$D/qnm_baseline"
"$D/qnm_baseline" dseedC 201 6 8 0 2e15 1 .6477178 0
/bin/zsh "$D/build_diagnostics.zsh"
```

## Q1. Evaluation ledger

Candidates were an exhausted degree cap, slow matrix decay, bisection and certification retries. [M] `rg '^DRV_SEGMENT|^DRV_SURVEY' "$D/../b/b10_8.log" "$D/../c/b10C_201.log"` supplies the ledger. Only the two ambiguous option-off windows were replayed. Candidate counts are after model polishing. Rejects are candidates minus returned roots.
[M] `"$D/qnm_diag" ambiguous 201 6 8 0 2e15 1` filled those gaps. `"$D/qnm_diag" surveytraceC 201 6 8 0 2e15 1 2e-13` confirmed the option-on counts at both degrees and collected Q2.

| Segment | Degrees | Samples | Candidates | Cert calls off / on | Rejected |
|---|---|---:|---:|---:|---:|
| 0.3000–1.2417 | 12, 24 | 25 | 1 | 1 / 1 | 0 |
| 1.2417–2.1833 | 12, 24 | 25 | 0 | 0 / 0 | 0 |
| 2.1833–3.1250 | 12, 24 | 25 | 0 | 0 / 0 | 0 |
| 3.1250–4.0667 | 12, 24 | 25 | 1 | 1 / 1 | 0 |
| 4.0667–5.0083 | 12, 24 | 25 | 0 | 0 / 0 | 0 |
| 5.0083–5.9500 | 12, 24 | 25 | 1 | 1 / 1 | 0 |
| 5.9500–6.8917 | 12, 24 | 25 | 0 | 0 / 0 | 0 |
| 6.8917–7.8333 | 12, 24 | 25 | 1 | 1 / 1 | 0 |
| 7.8333–8.7750 | 12, 24 | 25 | 0 | 0 / 0 | 0 |
| 8.7750–9.7167 | 12, 24 | 25 | 1 | 2 / 1 | 0 |
| 9.7167–10.6583 | 12, 24 | 25 | 1 | 3 / 3 | 1 |
| 10.6583–11.6000 | 12, 24 | 25 | 0 | 0 / 0 | 0 |
| Total | | 300 | 6 | 9 / 8 | 1 |

The initial 12-way split and compulsory second degree consumed 300 calls, including 150 in six empty windows. Every window passed the root test at degree 24. Any degree-48 or positive-depth row would falsify that accounting. The nine option-off cert calls included three retries.
The driver uses root movement below 1e-8, with no matrix-error test. See `src/qnm/qnm_mode_mod.f90:267–294,351–381,539–591` and `../drv/qnm_lane_driver.f90:234,422`.

## Q2. Chebyshev decay and matrix scatter

Candidate causes were analytic truncation and evaluation scatter. [M] `surveytraceC` reused 300 survey samples and added 24 nested points in each of the two slow windows. `awk -f "$D/summarize_tails.awk" "$D/q2_band.log"` summarizes the full `TAIL` rows.
Norms are Frobenius, after scaling S by diag(G)^(-1/2) on both sides. Ratio is (norm(c12)/norm(c6))^(1/6). End slope in decades/order and median tail both use k = N−4 to N−1, omitting the half-weight endpoint.
E(d) is the maximum difference of the degree-N fit and its degree-d truncation on 2N+1 Lobatto nodes, relative to norm(c0). [P] Floor degree is the first d with every remaining E ≤ 2E(N−6). Q3 gives independent local scatter.

| Segment | N | norm(c0) | c6/c0 | c12/c0 | c24/c0 | Ratio | E(N−6) | End slope | Median tail / c0 | Floor degree |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.3000–1.2417 | 24 | 107 | 2.1e-8 | 4.1e-12 | 3.0e-16 | 0.24 | 3.0e-15 | +0.173 | 7.6e-16 | 18 |
| 1.2417–2.1833 | 24 | 93 | 1.1e-7 | 3.1e-12 | 4.5e-16 | 0.17 | 4.1e-15 | −0.016 | 9.8e-16 | 16 |
| 2.1833–3.1250 | 24 | 70 | 4.2e-7 | 1.1e-11 | 9.5e-16 | 0.17 | 7.1e-15 | +0.020 | 2.1e-15 | 16 |
| 3.1250–4.0667 | 24 | 44 | 1.8e-5 | 1.9e-10 | 1.5e-14 | 0.15 | 6.8e-14 | +0.140 | 9.1e-15 | 16 |
| 4.0667–5.0083 | 48 | 77 | 1.6e-3 | 1.3e-6 | 7.5e-13 | 0.30 | 1.4e-13 | −0.067 | 4e-14 | 37 |
| 5.0083–5.9500 | 48 | 213 | 5.0e-3 | 2.8e-5 | 8.7e-10 | 0.42 | 2.2e-13 | +0.123 | 4.3e-14 | 34 |
| 5.9500–6.8917 | 24 | 272 | 1.7e-5 | 7.8e-10 | 3.8e-15 | 0.19 | 3.4e-14 | −0.046 | 1.1e-14 | 17 |
| 6.8917–7.8333 | 24 | 343 | 2.4e-7 | 7.2e-13 | 1.7e-14 | 0.12 | 8.2e-14 | −0.074 | 1.8e-14 | 13 |
| 7.8333–8.7750 | 24 | 436 | 5.8e-8 | 7.0e-13 | 1.5e-14 | 0.15 | 1.2e-13 | −0.120 | 2.7e-14 | 12 |
| 8.7750–9.7167 | 24 | 550 | 6.9e-8 | 3.9e-13 | 5.1e-15 | 0.13 | 1.4e-14 | +0.153 | 4e-15 | 13 |
| 9.7167–10.6583 | 24 | 689 | 4.6e-8 | 2.1e-13 | 8.5e-15 | 0.13 | 5.4e-14 | −0.047 | 1.3e-14 | 12 |
| 10.6583–11.6000 | 24 | 852 | 1.7e-8 | 1.1e-13 | 9.8e-15 | 0.14 | 1.0e-13 | +0.011 | 1.9e-14 | 13 |

The two slow windows had degree-24 held-out errors 4.95e-13 and 7.58e-10. The latter falsifies a full matrix floor by degree 24. Their slower decay is compatible with nearby singularities, whose locations were unverified. Q4 concerns a different background and region. See `src/qnm/qnm_mode_mod.f90:323–399`.

## Q3. Where the eigenvalue scatter enters

[M] Each row uses five true evaluations at real relative offsets −2e-9 through +2e-9, in steps of 1e-9, with fixed Im ω. Scatter is the maximum residual from an affine fit. Matrix Frobenius and max-entry scatter are relative to their centre norms. Shift is the undetrended scaled change to the next point.
Affine QZ uses only the fitted S and scaled Gram. Each full point was evaluated once. rcond(A) estimates the reciprocal 1-norm condition of the row-scaled real embedding. See `src/perturbation/perturbation_grid_mod.f90:313–351`.

```sh
"$D/qnm_diag" dnoiseC 201 6 8 0 2e15 1 .7256016696946 -4.07456058e-6 4.857828117403 0 7.206303271281 2.77062363e-5 10.59 0
"$D/qnm_diag" dnoiseC 201 6 5 0 2e15 1 4.857828117403 0
"$D/qnm_diag" inoise 201 6 8 1 2e15 1 2 4.857828117403 2.28e-8 2.486314207772 1.0106e-7
"$D/qnm_diag" inoise 201 6 5 0 2e15 1 2 4.857828117403 2.28e-8
```

| Closure, trials | Re ω | cond₂(G) | rcond(A) | Raw S | Scaled S | Entry | Shift | μ scatter | Affine QZ | Relative ω floor proxy |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Displacement (8,0) | 0.7256 | 8.64e11 | 1.87e-6 | 3.65e-14 | 1.53e-15 | 3.54e-15 | 6.82e-11 | 2.72e-13 | 6.29e-14 | 3.73e-13 |
| Displacement (8,0) | 4.8578 | 8.64e11 | 5.46e-7 | 1.42e-13 | 1.17e-13 | 1.44e-13 | 1.02e-8 | 2.63e-11 | 1.79e-12 | 5.82e-13 |
| Displacement (8,0) | 7.2063 | 8.64e11 | 2.20e-6 | 3.15e-14 | 1.72e-14 | 3.34e-14 | 2.03e-9 | 8.88e-10 | 3.88e-11 | 8.90e-12 |
| Displacement (8,0) | 10.59 | 8.64e11 | 3.58e-6 | 4.03e-14 | 1.62e-14 | 4.67e-14 | 2.45e-9 | 6.04e-7 | 1.08e-7 | 2.98e-9 |
| Displacement (5,0) | 4.8578 | 2.57e7 | 5.46e-7 | 1.42e-13 | 1.22e-13 | 1.44e-13 | 1.01e-8 | 5.87e-12 | 2.06e-13 | 1.30e-13 |
| IL (8,1), m=2 | 4.8578 | 1.20e14 | 1.64e-6 | 1.38e-15 | 3.80e-15 | 7.02e-15 | 1.99e-9 | 2.63e-7 | 3.94e-8 | 4.44e-9 |
| IL (5,0), m=2 | 4.8578 | 2.41e8 | 1.64e-6 | 5.64e-15 | 5.09e-15 | 7.02e-15 | 1.58e-9 | 6.29e-11 | 9.38e-12 | 9.91e-13 |
| IL (8,1), m=2 | 2.4863 | 1.20e14 | 2.83e-6 | 1.82e-15 | 2.77e-15 | 5.97e-15 | 4.05e-9 | 1.09e-8 | 1.30e-9 | 4.40e-10 |

The proxy divides μ scatter by |ω μ′|. [M] `rg '^DRV_EVAL' "$D/../b/dbg_eval2.log"` gives IL slope 9.8 on the wider pair, implying a relative floor of 5.5e-9 with this scatter. The archived μ scatter ~5e-7 and relative floor ~1e-8 came from the wider stencil. [Step B record](qnm_block_assembly_smodel_2.md)
Band solve, trial Gram and projection were candidates. IL μ scatter drops ~4,200× with the smaller trial set while rcond(A) stays fixed and scaled S scatter grows slightly. IL isolation exceeds 1.4e7 and QZ scatters even on affine S. Comparable μ scatter with the smaller set or large scatter already in S would weaken the reduced-pencil amplification verdict.
The displacement (8,0) floor governs the survey. Its largest μ scatter is at 10.59, where its rcond(A) was highest. The split of small upstream S perturbations between solve and projection remains unassigned. See `src/qnm/qnm_mode_mod.f90:42–77`, `src/qnm/potential/potential_qnm_mod.f90:241,270–298` and `src/qnm/quasiradial/displacement_qnm_mod.f90:357–368,386–417`.

## Q4. Metric zeros near λ = 0

Candidates were resolution-stable modes and exterior discretisation zeros. [M] Used the nonrotating B9 model at fixed angular resolution 6 and shifts 0.15 and 0.15i on the stored coefficient form. QEP residuals use the original blocks. [Research method](qnm_algorithm_research.md)
The shift-invert companion maps [x, y] to [−K⁻¹((A₁ + 2σA₂)x + A₂y), x], with K = A(σ). The 201 imaginary-shift basis was extended once because unresolved Ritz values at 0.4–0.6 could affect the comparison.
Retained relative Ritz residual ≤1e-10 and scaled QEP residual ≤1e-9. The two shifts overlap on 44 and 46 roots at the respective grids, to ≤1.4e-10. The largest retained QEP residual was 4.1e-11.

```sh
"$D/qnm_diag" qepC 101 6 8 0 2.61648e15 1 160
"$D/qnm_diag" qepC 201 6 8 0 2.61648e15 1 160
"$D/qnm_diag" qepimagC 201 6 8 0 2.61648e15 1 280
```

[M] Retained |λ| < 0.6, with |Im λ| < 2e-8 for all listed values. These are −Re λ, rounded. Both components are in the logs.

```text
101×6 (44)
.0267565 .0267565 .0268710 | .0833605 .0833998 .0834624 | .1037949 .1038136 .1043915
.1794385 .1796179 .1796913 .1799213 .1801972 .1803588 .1812079 | .2338743 .2340549 .2342632
.2576453 .2577384 .2594973 | .3376412 .3386952 .3389426 | .4392485 .4398515 .4401598 .4408307 .4417752 .4423008 .4449953
.5039950 .5047149 .5055628 | .5298112 .5325839 .5336967 | .5895166 .5916884 .5930434 .5943493 .5968944 .5992009
201×6 (62)
.0134088 .0134088 .0134377 | .0417779 .0417876 .0418033 .0519924 .0519946 .0521406
.0903893 .0904360 .0904551 .0905145 .0905843 .0906258 .0908438 | .1169804 .1170173 .1170674 .1287899 .1288006 .1292469
.1708425 .1711250 .1711899 | .2206619 .2208023 .2208674 .2210329 .2212447 .2213660 .2220517
.2507436 .2508642 .2510216 .2638341 .2640734 .2649628 | .3053383 .3060020 .3064138 .3068072 .3075674 .3082502 .3101729
.3972508 .3981044 .3983342 | .4518657 .4519722 .4521463 .4528446 .4536340 .4540635 .4555294
.4803163 .4807547 .4811636 | .5056051 .5069365 .5124334 | .5969066
```

The nearest-to-zero clusters move from −0.0268 to −0.0134, with 96–99% and 98–99% of squared transformed eigenvector norm in the outer radial quarter. Every 101-grid zero with |λ| in [0.1,0.25] moves at least 0.008 from its nearest 201-grid value.
Resolution-stable values there would falsify the exterior-discretisation verdict. Movement and localisation support it. Disk completeness and nonzero projected residues remain unverified. See `src/qnm/qnm_tensor_grid_mod.f90:512–525`.

## Q5. Noise-aware survey and cost

[P] Full-matrix refinement to Q2's floor would cost about 218 distinct samples before certifying, using the estimated degrees and endpoint reuse. The test below discriminates that requirement from earlier refinement to the root noise floor.

1. Use ceil(11.6 − 0.3) = 12 equal windows, nested degrees 6 and 12, cap 12. Reuse cached successful evaluations within 8ε max(1, |ω|).
2. Keep the Bernstein ellipse ρ = 1.1 and existing polish. Require equal polished candidate counts and a match within 0.02 times the window half-width for every candidate in both directions. Empty lists pass the match. Require degree-6 held-out relative error ≤0.02.
3. Certify every degree-12 candidate using the relative Newton step, at most three true evaluations, locality limit 1e-3 times the half-width and stagnation off. Tolerance is max(1e-10, 4n(Re ω_start)), where n is log-linear between (0.7256, 4e-13), (4.8578, 6e-13), (7.2063, 9e-12) and (10.59, 3e-9), clamped outside. Flag acceptance above 1e-10 as at the floor.
4. Stop when the model tests pass and all candidates certify. Otherwise bisect at the midpoint once and repeat both degrees. Flag a failed leaf as incomplete.

```mermaid
flowchart LR
    accTitle: Noise-aware survey window
    accDescr: Compare the two models and certify their candidates. One bisection is available before a window is marked incomplete.
    fit["Fit degrees 6 and 12"] --> certify["Check models and certify candidates"]
    certify --> ready{"Window passes?"}
    ready -->|Yes| keep["Keep certified roots"]
    ready -->|No, depth zero| split["Bisect once"] --> fit
    ready -->|No, child window| incomplete["Flag incomplete"]
```

[P] Forecast before running was 145 distinct samples plus 6–18 cert calls without splits, for **151–163 true evaluations**. That gives **52–56 s** at 201×6 (0.33 s/eval plus 2.2 s setup), and **218–332 s** at 401×8 at the same count (1.4–2.0 s/eval plus 6.3 s setup). A split adds up to 22 new samples plus child cert calls. [Step C timings](qnm_block_assembly_smodel_3.md)

```sh
"$D/qnm_diag" noisesurveyC 201 6 8 0 2e15 1 0.3 11.6 6 12 1 4
```

[M] **152 true evaluations, 42.8 s survey and 45.70 s total.** 156 sample slots, 11 cache hits, seven cert calls,
zero splits and zero incomplete windows. All four roughness-filtered radial pencil references at 201 were recovered.
The driver's aggregate line shows 163 evaluation slots. The `Q5_TOTAL` counter excludes the 11 cache hits.

| Nodes | Re ω, Im ω | 201 radial σ | Relative gap | Cert steps | Final estimate / tolerance |
|---:|---|---:|---:|---:|---:|
| 0 | 0.725601670, −4.07457e-6 | 0.7246081 | 1.37e-3 | 1 | 1.31e-11 / 1e-10 |
| 1 | 3.573953396, −2.06513e-4 | 3.5741168 | 7.37e-5 | 1 | 2.36e-13 / 1e-10 |
| 2 | 5.449424984, −3.88794e-6 | 5.4474554 | 3.61e-4 | 2 | 9.95e-13 / 1e-10 |
| 3 | 7.206303271, +2.77062e-5 | 7.2007979 | 7.64e-4 | 1 | 1.67e-12 / 1e-10 |
| 4 | 8.913268536, +2.34811e-5 | — | — | 1 | 1.44e-10 / 6.75e-10 |
| 5 | 10.593490083, +8.03451e-5 | — | — | 1 | 5.49e-9 / 1.20e-8 |

The minute is reachable on this 201×6 benchmark. The last two candidates have no same-grid pencil reference surviving
the roughness filter. The 401×8 archive has six pencil references but certified only four with the original rule.
[P] At the measured 401×8 setup cost, a minute allows 26–38 true evaluations, or about 0.35 s per evaluation at 152.
The noise-aware variant at 401×8, the child-window fallback, seed-free completeness and rotation remain unverified.

The scratch drivers add `pencil_stencil`, `pencil_scatter`, `scalar_scatter`, `trace_tail`, `displacement_root_tolerance`, `metric_poles` and `block_vector`.
The `rg` search for DCT, polynomial evaluation, pencil eigensolve, SVD, Arnoldi and block factorisation across `src`, `tests` and lane scratch found reusable DCT, Clenshaw, QZ, SVD and block LU. The nearest block product is `src/perturbation/perturbation_grid_mod.f90:360–370`, which uses the saved unfactored blocks of a factored solve. The scratch matvec uses coefficient blocks directly. The prior Arnoldi source was deleted. Sources and logs are in `$D`.

## 401×8 follow-up (2026-11-20)

[M] Known answer first. `"$D/qnm_baseline" dseedC 401 8 8 0 2e15 1 .6477178 0` gave `0.72529164807620 - 1.4545615583643e-6 i` in 11 evaluations, status 0. The relative gap to `../c/b10C_401.log` was 1.25e-12. See `followup_known_401.log`.
Reused the Q5 driver and `pencil_stencil` in `$D/followup401` (set `S="$D/followup401"`). Build with `/bin/zsh "$S/build_diagnostics.zsh"`. Run each solver command below with the single-thread settings above and `/usr/bin/time -l`.
[M] `"$S/qnm_diag" dnoiseC 401 8 12 0 2e15 1 .7256016696946 -4.07456058e-6 4.857828117403 0 7.206303271281 2.77062363e-5 10.59 0` checked the Gram limit in descending order and measured each stencil once (20 true calls). `noise.log` records 43.43 s total and 3.808 GB peak RSS.
[M] Trial sets `(12,0)` and `(11,0)` prepared successfully with nt 13 and 12, but Gram conditions 4.859e16 and 1.748e16 exceeded 1e15. `(10,0)` was the first below the limit, with nt 11 and 9.05339e14, a marginal pass. Gram calculation at `src/qnm/quasiradial/displacement_qnm_mod.f90:173–187`.

| Re ω | 201×6 `(8,0)` [M] | 401×8 `(10,0)` [M] | Q5 prior [P] | Used n [P] |
|---:|---:|---:|---:|---:|
| 0.7256 | 3.72856e-13 | 4.22644e-11 | 4e-13 | 4.22644e-11 |
| 4.8578 | 5.82255e-13 | 6.90792e-12 | 6e-13 | 6.90792e-12 |
| 7.2063 | 8.89846e-12 | 7.39509e-11 | 9e-12 | 7.39509e-11 |
| 10.59 | 2.97858e-9 | 1.82918e-9 | 3e-9 | 3e-9 |

[M] `"$S/qnm_diag" noisesurveyC 401 8 "$j" 0 2e15 1 0.3 11.6 6 12 1 4 4.22644e-11 6.90792e-12 7.39509e-11 3e-9` ran once with j=10 (`survey10.log`) and, after the miss, once with j=8 (`survey8.log`). Both used the pointwise maximum of the prior Q5 and measured 401 floors, with Q5 interpolation, stopping and splitting.
[M] `(10,0)` found F–H4 and missed H5. It took 200 true calls (208 sample slots, 15 cert slots, 23 cache hits), 255.6 s survey, 266.07 s total, 1.278 s/true call in survey, 265.55 s CPU and 2,656,829,440 B peak RSS. Two bisections left one incomplete window, [10.187500, 10.658333].
[M] `(8,0)` found F–H5 with nt 9 and Gram condition 8.645e11. It took 152 true calls (156 sample slots, 7 cert slots, 11 cache hits), 187.4 s survey, 197.77 s total, 1.233 s/true call in survey, 197.44 s CPU and 2,656,043,008 B peak RSS. Zero bisections and no incomplete windows.
[M] All six roughness-filtered pencil references agree with the archive. A match requires the reference node count and a gap within 1%. Gap below is `abs(ω−σ)/abs(ω)`. Each result gives Re ω, Im ω / gap / final cert estimate / cert tolerance.

| Mode / ξʳ sign changes | Reference σ | `(10,0)` result | `(8,0)` result |
|---|---:|---|---|
| F / 0 | 0.7251304 | 0.72529161695, -1.4492362e-6 / 2.22e-4 / 1.1678e-10 / 1.6906e-10 | 0.72529164809, -1.4545346e-6 / 2.22e-4 / 3.9435e-11 / 1.6906e-10 |
| H1 / 1 | 3.5735343 | 3.57350678299, -5.0839781e-5 / 1.62e-5 / 4.0937e-11 / 1.0000e-10 | 3.57350676775, -5.0723376e-5 / 1.62e-5 / 2.7195e-13 / 1.0000e-10 |
| H2 / 2 | 5.4484861 | 5.44866626469, -8.4605147e-7 / 3.31e-5 / 2.2912e-11 / 1.0000e-10 | 5.44866641168, -8.3820472e-7 / 3.31e-5 / 1.6557e-12 / 1.0000e-10 |
| H3 / 3 | 7.2051601 | 7.20556794448, 6.9587741e-6 / 5.66e-5 / 1.5519e-10 / 2.9559e-10 | 7.20556909056, 6.9447825e-6 / 5.68e-5 / 5.1952e-11 / 2.9559e-10 |
| H4 / 4 | 8.9111017 | 8.91227399905, 6.0131239e-6 / 1.32e-4 / 8.4130e-11 / 1.9134e-9 | 8.91229074614, 6.0613866e-6 / 1.33e-4 / 1.0349e-9 / 1.9134e-9 |
| H5 / 5 | 10.5899480 | Missed | 10.59250059336, 2.0537805e-5 / 2.41e-4 / 1.0960e-8 / 1.2000e-8 |

The larger admitted trial set missed H5 under the shared rule. `(8,0)` recovered all six with a marginal H5 cert pass. Recovery with sets above the Gram limit and completeness beyond these references remain unverified.
