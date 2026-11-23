# IL survey factorizations by role

2026-11-23, turn 2. Base `72a90208d809dcd711bb9a3a84f8b839341494df`. One instrumented Release build, 401 radial by 8 perturbation angular nodes, background MDIV 41. The five surveys preserved root counts and classes. The eight extra MPA1 (m=+2) samples recur. The five archived (m=-2) floor calls did not recur on this base. [Run and trace method](il_survey_calls_evidence/method.log)

## [M] Factorizations and wall

| Survey | Roots | Initial samples LU / s | Fit-gap samples LU / s | Guard / cert window samples LU / s | Model candidates LU / s | Corrections LU / s | Floor LU / s | Total LU | Survey s |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| IL N1 sphere | 11 | 9 / 8.564 | 0 / 0 | 0 / 0 | 11 / 14.660 | 0 / 0 | 0 / 0 | 20 | 27.965 |
| IL MPA1 0.88 (m=+2) | 10 | 9 / 8.589 | 8 / 7.572 | 0 / 0 | 10 / 12.639 | 0 / 0 | 0 / 0 | 27 | 39.383 |
| IL MPA1 0.88 (m=-2) | 8 | 9 / 8.550 | 0 / 0 | 0 / 0 | 8 / 9.842 | 1 / 1.215 | 0 / 0 | 18 | 20.560 |
| IL SLy_SRq sphere | 7 | 9 / 8.547 | 0 / 0 | 0 / 0 | 7 / 8.668 | 0 / 0 | 0 / 0 | 16 | 21.779 |
| Displacement N1 0.80 | 32 | 9 / 8.918 | 0 / 0 | 1 / 1.036 and 1 / 0.979 | 37 / 47.095 | 1 / 1.258 | 0 / 0 | 49 | 76.191 |

Every fresh survey callback factored once. Sample/certify/floor callback walls were respectively 8.564/14.660/0 s, 16.161/12.639/0 s, 8.550/11.056/0 s, 8.547/8.668/0 s, and 10.933/48.353/0 s. Survey wall includes setup, fitting, cache lookups and root processing. Each callback log gives role, reason, search `lambda = i*omega` and window. Exact checked cache hits in the same order were 8, 21, 5, 6 and 60. Model-only refits made no LU calls. The displacement W1 guard miss and W1 certification misses each added one sample. [Census](il_survey_calls_evidence/census.log) · [N1](il_survey_calls_evidence/n1.log) · [MPA1](il_survey_calls_evidence/mpa1.log) · [SLy_SRq](il_survey_calls_evidence/sly.log) · [Displacement](il_survey_calls_evidence/disp.log)

MPA1 separately ran four independent reflection-check LUs before the reflected survey. They use Re ω = ±2.204959355302448 and Im ω = 0 or 0.05, with λ = −Im ω + i Re ω. The positive Re probes are in the first reflected window. The printed 3.468 s is preparation for the independent check. Individual probe walls are unavailable. The pole-refusal probe used zero LUs. Spherical opposite-sign rows reuse the first survey (`potential_qnm_mod.f90:195–209,354–377`). [MPA1 diagnostics](il_survey_calls_evidence/mpa1.log#L934)

## 1. Noise floor

`certify` checks up to three true points in its first attempt. A Taylor probe can finish an eligible step from the same LU. If the first budget expires with a finite checked estimate, the stencil is centred on the last checked frequency. The five unscaled smallest eigenvalues at `omega + k*1e-9*omega`, for k = −2, …, 2, give the maximum absolute residual from an affine fit divided by `max(abs(slope*omega), tiny)`. The successful measurement feeds `max(1e-10, 4*floor)` and the retry starts from the checked cache entry. The saved floor attempts also populate the result's band and ray floor fields (`qnm_mode_mod.f90:31–34,1174–1300,1310–1312,2042–2056,2143–2178`).

**Archive attribution.** The 25-LU landing run spent all five floor LUs on the W1 reflected root (1.964227169741822+0.005401207420723i) in positive search coordinates. The first two checked step vectors are printed in the old `TAYLOR` rows. The first exceeded the 1e-6 relative Taylor move limit. The second satisfied the frequency and pole limits but the Taylor pencil did not certify. Subtracting that second step gives the third checked point and stencil centre. The retry's accepted anchor in the `CERTIFICATE` row gives the third step by difference. There were 11 fresh checked calls for eight roots, including four for this root. The first retry evaluation at the third point was a cache hit. [Archived counts, two steps and accepted anchor](il_taylor_cert_evidence/landing-surveys.log#L625)

| Checked point (omega) in search coordinates | Step Re | Step Im | Relative step |
|---|---:|---:|---:|
| (1.964232065962362+0.005401562032333i) | (+4.95692819e-6) | (+2.86643862e-7) | 2.52780232e-6 |
| (1.964227109034168+0.005401275388471i) | (-6.03970674e-8) | (+6.96302791e-8) | 4.69265416e-8 |
| (1.964227169431235+0.005401205758192i) | (-3.38638673e-10) | (-1.67679784e-9) | (8.70899583e-10) |
| Retry (1.964227169769874+0.005401207434990i) | | | 1.62057e-11 |

All five archived offsets had the same trigger, 8.7090e-10 at the third point. The two checked step ratios have modulus about 0.01856. The final ratio is about 0.01861. The steps were contracting steadily, and the third still exceeded 1e-10 by 8.71 times when the budget expired. The evidence supports finite-budget convergence using the surrogate slope (`qnm_mode_mod.f90:1214–1226`). Rounding stagnation would require a loss of contraction near the stopping scale. The archive printed retry tolerance 1.00000e-10, which bounds the effective measured floor by about 2.5e-11 at the printed precision. A nominal-tolerance retry along this same checked sequence would have made the same extra correction and accepted at 1e-10. The five eigenvalues, exact floor value and stencil wall are absent from the archive. [Step and offset reconstruction](il_survey_calls_evidence/census.log#L144) · [Archived root and tolerance](il_taylor_cert_evidence/landing-surveys.log#L640)

**Current base.** W1 used true relative steps 2.49961e-6 and 9.22090e-10 followed by an accepted Taylor step estimate 2.97752e-13. The rejection was the first Taylor frequency limit, and the second checked point supplied the accepted Taylor pencil. There was no third true step or retry. The separate Taylor candidate survey and the architecture replay also measured 18 LUs and no floor calls. The cause of the numerical difference between the two historical executions is unisolated. [Current W1](il_survey_calls_evidence/mpa1.log#L922) · [Other Taylor run](il_taylor_cert_evidence/candidate-mpa1.log#L263) · [Architecture replay](qnm_arch_steps_evidence/part2-measurements.log#L1311)

**Proposal [P]. Retain the on-demand stencil.** Checked steps measure deterministic corrections and can diagnose contraction in a logged sequence. They do not bound five independent rounding errors. The Taylor jet approximates one local analytic pencil and lacks a bound on the remainder and floating-point error of each off-centre solve and projected eigenvalue. `rcond` estimates conditioning of the row-scaled metric solve. A bound on the stencil ratio would additionally need assembly and solve errors, eigenvalue sensitivity and a lower bound on the fitted slope. Even centre reuse requires an equivalent evaluator. Reflected IL's unchecked callback reflects the computed eigenvalue, while checked split evaluation reflects the pencil before QZ, with rounding equivalence unverified (`potential_qnm_mod.f90:482–499,550–568`). [Current] 0 LU and 0 s to recover. [Archive projection] 5 LU and about 5 s at the funded rate were avoidable on that logged sequence with a nominal continuation. Reopen if an active shared-route trigger has measurable cost and a change can preserve the true-stencil decision at the tolerance edge. Existing behaviour stays bitwise under this proposal.

The floor and sample code is shared by single-band and background IL (`potential_qnm_mod.f90:147,213`) and displacement (`displacement_qnm_mod.f90:154`), including native fallback real windows and optional displacement rays (`qnm_mode_mod.f90:2015,2034–2039,2068–2086`). Signed Dirac uses its own root driver (`dirac_qnm_mod.f90:92,127`). The shared survey tests pin floor admission, failed stencils and cached retry (`test_qnm_band_survey.f90:193–228`).

## 2. Initial fit and extra samples

[M] Maximum normalized value residual of the first H2 fit at the nine observed Lobatto nodes in each window. `0*` means all sampled nodes in that window were interpolation supports. A dash means the first grid has no node in the window. Windows are numbered left to right with `window_index` (`qnm_mode_mod.f90:2686–2692`). The three non-reflected IL bands use [0.3, 11.5]. The reflected band uses [1.954959355302448, 11.5]. [Node data and first-fit maxima](il_survey_calls_evidence/census.log)

| IL survey | W1 | W2 | W3 | W4 | W5 | W6 | W7 | W8 | Global gap / bar |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| N1 sphere | 1.806848e-8 | 0* | 0* | — | 0* | 0* | 0* | 0* | 0.001807 |
| MPA1 (m=+2) | 1.275391e-5 | 0* | 0* | — | 0* | 0* | 0* | 8.867675e-6 | 1.275391 |
| MPA1 (m=-2) | 0* | 0* | 0* | — | 0* | 0* | 0* | 3.229408e-7 | 0.032294 |
| SLy_SRq sphere | 1.727120e-6 | 0* | 0* | — | 0* | 0* | 0* | 0* | 0.172712 |

`aaa_fit` divides Frobenius residuals by the largest sampled matrix norm and returns the best support set's residuals. It assigns zero to support nodes. `solve_hermite_models` compares the **band maximum** for the primary multiplicity-3 fit to `rational_held_out = 1e-5`. These are training residuals. They give no independent error bound between nodes. The original rational design selected 1e-5 from replays with unflagged windows up to 6.8e-6 and captured failures at 4.0e-5 and above. Hermite inherited this policy. (`qnm_mode_mod.f90:40,1543–1553,1581–1584,2485–2489,2519–2531,2583–2588`). [Rational rationale](qnm_rational_design.md#L65) · [Hermite admission](il_loewner_survey.md#L27)

The first (m=+2) fit exceeded the bar at ω = 0.726274617936795 in W1. Its W8 residual at ω = 11.073725382063206 was 11.3% below the bar. The earlier first-fit value was 1.275362235445895e-5. Refusal added eight interleaved nodes distributed as (2,1,0,1,1,0,1,2) from W1 to W8. The refit on 17 nodes had gap 4.08981e-11. All of the 17-to-9 excess is this whole-band refinement. Neither later cache refits nor pole-clearance windows added any IL samples. The checked root in reflected W1 was 0.00927 above the clearance edge, about 0.78% of that window width. [Refinement trace](il_survey_calls_evidence/mpa1.log#L230) · [Earlier fit](il_hermite_refine.md#L39)

The other additions are unresolved Hermite windows, one requested point per pass up to two per window, using an unmatched guard root or a midpoint, with an interior quarter-point rule on a near-duplicate. Without split jets, native Chebyshev stages and value-only AAA take samples through `take_sample`. AAA advances flagged windows to finer levels. Rejected bands can hand cached data to native windows and bisect incomplete leaves (`qnm_mode_mod.f90:860–877,895–945,1344–1375,1416–1458,1651–1675,1742–1794,2004–2015,2068–2086`).

**Proposal [P]. Reuse row balancing on the nine cached jets when the first H2 training gap refuses.** The confluent support equations use inverse separations through fifth power. The existing row scales temper this weighting for close nodes while preserving the exact nullspace of the homogeneous rectangular system. Apply the same balance policy in the primary and guard fits of that retry and use the existing interleaved refinement if the retried fit still refuses. Require the unchanged 1e-5 gap, guard, pole and true-certification rules, all five parity bars and a net cost improvement including checked calls. Accepted frequencies would be compared within the certification estimates. The shared trigger also covers displacement and synthetic split callers. Value-only and Dirac never enter this branch (`fit_hermite` and `confluent_loewner_rows`, `qnm_mode_mod.f90:1573–1588,2612–2641`). [Earlier 5-to-9 control](il_hermite_refine_evidence/final-g4.log#L17)

An earlier balanced nine-node control passed at 1.51782e-6 for (m=+2). It had seven extra certifications, saving one net LU and taking longer at that revision. [P] Gross opportunity here is eight sample LUs or about 8 s at the funded rate (7.572 s measured). Net saving is unestablished. Using the old (+7) certification shift and today's average 1.264 s per (m=+2) certifying callback gives one net LU yet roughly 1.3 s more callback wall before refit costs. A repeated increase in checked cost that absorbs the sample savings would rule it out. Other measured surveys passed their first fit and would bypass this retry.

## 3. Condition estimate

`solve_block_system` forms the 1-norm of the row-scaled operator's real embedding, factors once and estimates its inverse 1-norm through sequential `DLACN2` normal and adjoint one-RHS solves. The resulting reciprocal condition controls a `NEUTRAL_LINEAR_FAILURE` return before the physical RHS solve if nonfinite, negative or below 64 ε, or below the optional caller minimum. The source search found no current caller supplying the optional minimum. A checked survey callback propagates that status to `certify`. The value is copied into the cache and returned certificate as a diagnostic. Non-survey checked IL and displacement closures also return it for result and test diagnostics. The value has no further branch in survey acceptance, mode classification, Taylor admission or floor selection (`perturbation_grid_mod.f90:749–755,784–831`, `qnm_mode_mod.f90:775–829,1196–1202,1310–1312`).

| Survey | Checks | Iterations (solves per check × frequency) | Min rcond | Min / 64 ε | Estimator total / mean / range, seconds | Mean LU seconds |
|---|---:|---|---:|---:|---|---:|
| IL N1 sphere | 11 | 5×1, 7×3, 9×3, 11×4 | 2.97047e-7 | 2.09e7 | 3.553 / 0.323 / 0.174–0.563 | 0.421 |
| IL MPA1 (m=+2) | 10 | 5×2, 7×2, 9×1, 11×5 | 2.51017e-7 | 1.77e7 | 3.063 / 0.306 / 0.173–0.384 | 0.386 |
| IL MPA1 (m=-2) | 9 | 5×3, 7×2, 9×1, 11×3 | 4.89186e-7 | 3.44e7 | 2.475 / 0.275 / 0.172–0.389 | 0.386 |
| IL SLy_SRq sphere | 7 | 5×1, 7×2, 9×2, 11×2 | 4.15621e-8 | 2.92e6 | 2.045 / 0.292 / 0.172–0.382 | 0.386 |
| Displacement N1 0.80 | 38 | 5×3, 7×21, 9×3, 11×11 | 9.57195e-8 | 6.74e6 | 10.766 / 0.283 / 0.173–0.385 | 0.387 |

[M] The exact threshold is 1.42108547152020037e-14 on every call. None of the 75 checks were decisive. The smallest estimate was 2.92 million times the threshold, over six orders of magnitude above it. The median estimator time was 0.246 s, mean 0.292 s and total 21.903 s, excluding assembly of norm column sums before the LU. The median one-node LU was 0.386 s and the total was 29.371 s. Each checked call, duration pair, evaluation frequency and threshold decision is listed in the evidence. Cache hits reused the exact previously checked frequency without a further estimate. [All 75 condition estimates](il_survey_calls_evidence/certifications.log) · [Raw census](il_survey_calls_evidence/census.log)

**Proposal [P]. Retain the adaptive estimator and refusal.** The normal and adjoint probes can reveal a near-null direction absent from the physical RHS. A small physical residual or a wide observed reference margin gives no upper bound on the inverse norm. The published reach log contains an admitted IL refusal at 8.54e-15 and a synthetic shared-survey refusal at 4.44e-16. Fixed fewer probes could miss an existing refusal. [P] 0 LUs and 0 s recoverable by an established reduction, with bitwise behaviour from retaining the estimator. Reopen for a cheaper equivalent decision with preserved numeric diagnostics, or a faster implementation of the same normal and adjoint solves. [Refusal controls](il_taylor_cert_evidence/landing-ctest.log#L384) · [IL pin](il_taylor_cert_evidence/landing-ctest.log#L598)

IL uses the checked block path in the coefficient form and pointwise form (`potential_qnm_mod.f90:1021,1817–1823,2214`). Displacement shares it (`displacement_qnm_mod.f90:786–789,1235,1249,1356,1389`). Both reuse the existing LU for derivative solves without estimating again (`potential_qnm_mod.f90:1844,1863`, `displacement_qnm_mod.f90:799,808`). Dirac calls the same block solver without requesting `rcond` (`dirac_qnm_mod.f90:387`). Direct block tests call it at `test_qnm_block_sweep.f90:67` and `test_qnm_band_survey.f90:522`.

## Verification and resources

[M] Archive root-row parity was 11/11 bitwise for N1, 7/7 for SLy_SRq and 32/32 for displacement. MPA1 had 10 and 8 roots with identical class pairs and maximum gap 0.451 of the root comparison bar. The displacement window flag matched exactly, one incomplete window [0.3, 1.7045669924578564], status 5, selected trial orders (5,2). Its 32 root rows and window flag appear in the evidence. The 23 CTest reach rows and two sentinels are deferred to turn 3. [Parity](il_survey_calls_evidence/parity.log) · [Displacement rows](il_survey_calls_evidence/disp.log#L467) · [Comparison rule](il_taylor_cert.md#L215)

| Job | Peak RSS GiB | Wall / CPU s |
|---|---:|---:|
| Release target build | 0.528 | 30.97 / 48.82 |
| Displacement driver link | 0.068 | 0.28 / 0.34 |
| N1 IL | 1.167 | 28.49 / 27.26 |
| MPA1 IL, both signs | 1.447 | 67.30 / 67.19 |
| SLy_SRq IL | 1.142 | 22.01 / 21.98 |
| N1 displacement | 2.982 | 76.68 / 76.46 |

Displacement exceeded the 2 GiB expectation with no process swaps or host swap-counter change during its run. The sandbox blocked `time -l` resource reporting after the successful CMake configure and blocked `sysctl vm.swapusage`. Timed jobs used Darwin `wait4`, and `vm_stat` recorded host swap counters. The suite lock covered configure, build, link and runs. The CI panel retained `sacra_export = .false.`. The source diff returned to empty before the record was committed. Added procedures **zero**. [Resource records](il_survey_calls_evidence/resources.log) · [Configure](il_survey_calls_evidence/resources-configure.log)

## 2026-11-23 — Ruled items and shared fit retry

**Noise floor closed.** Retain the stencil, with zero floor LUs on the current base. The historical contraction, retry tolerance and limits on a same-LU scatter bound are recorded above.

**Condition estimator closed.** Retain the estimator and refusal. The estimate cost 3.55 s of 27.97 s on N1, 12.7% of survey wall. Reopen for a cheaper equivalent decision with preserved numerical diagnostics or faster identical normal and adjoint solves.

**Shared fit retry.** Candidate A reuses the existing row scaling on the nine cached jets after a first H2 training-gap refusal. The positive row scales preserve the exact nullspace and change the approximate singular-vector fit. A successful retry uses the same policy for the guard, any full-pencil companion and subsequent refits. On failure the existing whole-band refinement follows. The same 1e-5 training-gap bar, H1 comparison, pole checks and full-order root certificates apply. The retry uses the shared Hermite body for IL, displacement and synthetic split surveys. Signed Dirac uses its own root driver. New procedures **zero**. [Retry and fallback](../../src/qnm/qnm_mode_mod.f90#L1362) · [Fit and admission](../../src/qnm/qnm_mode_mod.f90#L1544) · [Existing row scaling](../../src/qnm/qnm_mode_mod.f90#L2642)

Candidate B selects interleaved nodes from windows whose first H2 training residual exceeds the bar. The nested Lobatto grid supplies candidate coordinates. The fitter gathers distinct cached coordinates and uses their pairwise separations, so an 11-node mixed grid is admissible. With >9 nodes the existing balance rule applies. If the local refit refuses, the candidate fills the rest of the whole-band grid from the same cache and restores the original insertion order before refitting. MPA1 m=+2 selected two W1 points and passed its local refit. The whole-band fallback was not exercised by this candidate's reference surveys. [Node generator](../../src/qnm/qnm_mode_mod.f90#L1351) · [Cache coordinates](../../src/qnm/qnm_mode_mod.f90#L1508) · [Confluent rows](../../src/qnm/qnm_mode_mod.f90#L2616)

### [M] Candidate runs

Each cost entry is sample / certify / floor LUs. Candidate A is the cached balanced retry. Candidate B is local sampling. Survey wall includes fitting and cache activity. The instrumented builds share the turn 2 Release configuration, EOS files and timing method. [Census by role, reason and callback wall](il_survey_calls_evidence/turn3/fit-and-lu.log)

| Survey | Roots | Base LU / wall s | A LU / wall s | B LU / wall s | Byte-identical root rows, A and B |
|---|---:|---:|---:|---:|---:|
| IL N1 sphere | 11 | 9/11/0 · 27.965 | 9/11/0 · 27.939 | 9/11/0 · 28.539 | 11/11 |
| IL MPA1 0.88 m=+2 | 10 | 17/10/0 · 39.383 | 9/10/0 · 27.913 | 11/10/0 · 30.018 | 0/10 |
| IL MPA1 0.88 m=−2 | 8 | 9/9/0 · 20.560 | 9/9/0 · 21.083 | 9/9/0 · 21.252 | 8/8 |
| IL SLy_SRq sphere | 7 | 9/7/0 · 21.779 | 9/7/0 · 21.965 | 9/7/0 · 24.550 | 7/7 |
| Displacement N1 0.80 | 32 | 11/38/0 · 76.191 | 11/38/0 · 76.977 | 11/38/0 · 79.856 | 32/32 |

MPA1 m=+2 kept all ten certifications in both variants. A saved eight LUs and 11.470 s (29.1%) against the measured base. B saved six LUs and 9.365 s (23.8%). B's two W1 nodes at ω = 1.243770171105747 and 0.407602429741910 cost 1.986 s. A used two fewer LUs and 2.105 s less survey wall than B. The earlier 5-to-9-node balanced control took 26 LUs (9 samples and 17 checks) and 52.351 s, compared with 27 LUs and 46.358 s at 17 nodes in that study. Today's balanced retry kept ten certifications, each using one fresh LU. [Earlier control](il_hermite_refine.md#L53) · [A MPA1](il_survey_calls_evidence/turn3/balanced/mpa1.log) · [B MPA1](il_survey_calls_evidence/turn3/local/mpa1.log)

All 68 roots retained their class pairs in both variants. The bar is applied to the signed relative Re difference and signed absolute Im difference, using absolute gaps and `max(sum of the two reported certification step estimates, 2e-13)` per root. The four bypass surveys gave zero differences in every recorded frequency component, with byte-identical output rows and full-precision fit and certification traces after removing timings. Displacement reproduced status 5 and the single W1 flag [0.3, 1.70456699245785637]. [A root comparisons](il_survey_calls_evidence/turn3/balanced/parity.log) · [B root comparisons](il_survey_calls_evidence/turn3/local/parity.log) · [A bypass](il_survey_calls_evidence/turn3/balanced/bypass.log) · [B bypass](il_survey_calls_evidence/turn3/local/bypass.log)

| MPA1 m=+2 | Max relative Re gap | Max absolute Im gap | Largest fraction of Re / Im bar |
|---|---:|---:|---:|
| A vs base | 3.70657e-14 | 5.46261e-14 | 0.02433 / 0.10904 |
| B vs base | 5.22290e-14 | 5.23832e-14 | 0.04326 / 0.18482 |

### [M] First and next primary H2 fit by window

The first fit was identical in all builds. The next fit is the refusal retry on MPA1 m=+2 and the ordinary cache refit after the first certification pass on the four bypass surveys. `0*` denotes interpolation supports only. A dash denotes no sampled node. The global bar remains 1e-5. [Node-level trace reduction](il_survey_calls_evidence/turn3/fit-and-lu.log)

| Survey and fit | Nodes | W1 | W2 | W3 | W4 | W5 | W6 | W7 | W8 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| N1 first | 9 | 1.80685e-8 | 0* | 0* | — | 0* | 0* | 0* | 0* |
| N1 next, all builds | 17 | 0* | 2.16994e-13 | 0* | 0* | 0* | 0* | 0* | 0* |
| MPA1 +2 first | 9 | 1.27539e-5 | 0* | 0* | — | 0* | 0* | 0* | 8.86768e-6 |
| MPA1 +2 base retry | 17 | 0* | 0* | 0* | 0* | 0* | 0* | 0* | 4.08981e-11 |
| MPA1 +2 A retry | 9 | 1.19409e-6 | 0* | 0* | — | 0* | 0* | 0* | 1.51781e-6 |
| MPA1 +2 B retry | 11 | 5.14298e-10 | 0* | 0* | — | 0* | 0* | 0* | 0* |
| MPA1 −2 first | 9 | 0* | 0* | 0* | — | 0* | 0* | 0* | 3.22941e-7 |
| MPA1 −2 next, all builds | 14 | 0* | 0* | 0* | 0* | 1.22735e-11 | 1.23178e-11 | 0* | 0* |
| SLy_SRq first | 9 | 1.72712e-6 | 0* | 0* | — | 0* | 0* | 0* | 0* |
| SLy_SRq next, all builds | 15 | 0* | 0* | 0* | 0* | 0* | 0* | 1.45328e-11 | 0* |
| Displacement first | 9 | 4.19837e-7 | 0* | 0* | — | 0* | 0* | 0* | 0* |
| Displacement next, all builds | 19 | 5.92123e-13 | 0* | 3.13078e-11 | 0* | 0* | 0* | 0* | 0* |

### Landing and resources

A lands as the shared retry because it passed all measured bars and saved the most LUs and wall. B remains measured evidence. Reopen local refinement if a shared first-fit refusal survives row balancing and the measured whole-band refinement cost warrants a selective retry.

The Release replay without temporary prints retained all 68 A root rows byte for byte. MPA1 m=+2 took 19 LUs and 30.318 s on that replay. The four bypass surveys still matched base root and class rows exactly. Displacement reproduced all 32 rows and the W1 flag. [Clean replay parity vs base](il_survey_calls_evidence/turn3/landing/parity.log) · [Trace removal comparison](il_survey_calls_evidence/turn3/landing/trace-removal-parity.log) · [Clean MPA1](il_survey_calls_evidence/turn3/landing/mpa1.log#L225) · [Clean displacement rows](il_survey_calls_evidence/turn3/landing/disp.log)

| Job class | A peak GiB | B peak GiB | Clean replay peak GiB |
|---|---:|---:|---:|
| Incremental Release build | 0.410 | 0.445 | 0.375 |
| Displacement driver link | 0.068 | 0.068 | 0.069 |
| IL N1 sphere | 1.105 | 1.257 | 1.097 |
| IL MPA1, both signs | 1.384 | 1.345 | 1.265 |
| IL SLy_SRq sphere | 1.164 | 1.062 | 1.132 |
| Displacement N1 0.80 | 2.652 | 2.482 | 2.978 |

Displacement reached 2.98 GiB on the clean replay. It incurred zero process swaps. All job walls, CPU times and host swap counters are in the resource logs. Builds and runs used the suite lock, `-j 2` for builds and thread limits of one for surveys. The seeded CI panel retained `sacra_export = .false.`. [Method](il_survey_calls_evidence/turn3/method.log) · [A resources](il_survey_calls_evidence/turn3/balanced/resources.log) · [B resources](il_survey_calls_evidence/turn3/local/resources.log) · [Clean resources](il_survey_calls_evidence/turn3/landing/resources.log)

The prescribed reach selector passed all 23 rows in one `ctest -j 1` run, 368.23 s wall and 1.556 GiB peak RSS. The reach build peaked at 0.152 GiB. The shared displacement test still reached the native solver at a forced 1e-30 tolerance and admitted the nested-node fit at 7.679e-13. Both sentinel captures matched the archived bytes, 36 GR properties lines and 72 rotating m=0 rows after the registered CPU-time suffix was stripped. [Reach output](il_survey_calls_evidence/turn3/landing/reach-ctest.log) · [Reach commands and resources](il_survey_calls_evidence/turn3/landing/reach-resources.log) · [Sentinel comparisons](il_survey_calls_evidence/turn3/landing/sentinels.log)
