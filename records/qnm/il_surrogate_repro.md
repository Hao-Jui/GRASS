<!-- Dispatcher header, 2026-11-21. Independent reproduction (Codex sol xhigh, session 01a1ff32-de5a-7e43-bd7a-11d6a8d2791c,
brief ~/.celephais/briefs/brief_il_surrogate_repro_sol_20261121.md) of the external IL survey-surrogate claims, on a
scratch export of 8c56ca6. Scratch only: nothing here is in production. Relative links (logs/, originals/, *.f90)
resolve inside records/qnm/il_surrogate_repro_evidence.tar.zst (md5 e41120fca3bf8d332c386bcb97576834); binaries and dumps deleted.
Verdict classes: V1 invalid/falsified for IL; V2 sound, no end-to-end gain shown; V3 end-to-end gain under
production acceptance. Dispatcher spot-check: bench-summary COMPARISON rows match the table below. Walls are single
runs on a loaded host and predate 86a47a3 (form certification), which shortens baseline and both methods. -->

# GRASS IL survey surrogate reproduction

| Method | Verdict | A–C found/missed/extra | A–C total LUs and wall vs baseline | Fallbacks | Starvation and conditioning |
|---|---|---:|---|---:|---|
| Two-sided Hermite Petrov–Galerkin, R 3+3 | **V3** | 38/0/0 | 77 vs 182. 100.42 vs 192.81 s, **1.92×** overall, **1.80–2.04×** per band | 0/24 | 0 silent misses at 2+2, one native fallback. C dual pairing up to 8.91e4, worst held-out S error 6.49e-7 at 3+3. |
| Hermite-2 Loewner + exact Cowling, H 9 | **V3** | 38/0/0 | 97 vs 182. 114.18 vs 192.81 s, **1.69×** overall, **1.55–1.83×** per band | 0/24 | 0 silent misses at K=5, one floor retry. C ladder best 1.15e-10 at K=17 and 6.51e-9 at K=49. |

V3 would fail on any A–C miss, uncertified return or non-improving wall. All six method–band comparisons met those criteria. The smallest improvement was 35% of baseline wall. H used 70 certification LUs against 65 for the baseline.

## Reproduction

Export `8c56ca653a9778849edf8e8b1daca82e7317781f` on `dev`. The requested `8a04130` differs by one `HANDOFF.md` commit. Release GCC 15.2 / Apple Accelerate, 401×8 IL grid, uniform rotation, `neutral_N1_K100`, 18 trial columns, 32,001 metric unknowns. The first run could not open the untracked EOS (`eos_mod.f90:62–64`). A byte-identical input copy fixed it. R compiled unchanged. The dump changed only three output paths. The Python analysis file was unchanged and invoked on the fresh paths as disposable evidence.

Each cell gives external → rerun. R numerical lines excluding wall matched exactly at printed precision. All three H binary dumps matched byte for byte, and the disposable printed analysis matched in full. See [comparison](logs/reproduction-comparison.txt), [R](logs/reproduction-R.out), [dump](logs/reproduction-dump.out), [disposable H](logs/reproduction-H-disposable.out) and [output diff](logs/dump-output-path.diff).

| R, K=3+3 | A, nonrotating [0.3,11.5] | B, axis 0.88 direct [0.3,11.5] | C, axis 0.88 reflected [2.163641,11.5] |
|---|---:|---:|---:|
| Matched / candidates | 11/11 → 11/11 | 15/15 → 15/15 | 12/12 → 12/12 |
| Window-1 relative S gap | 6.23e-11 → 6.23e-11 | 1.25e-9 → 1.25e-9 | 8.13e-8 → 8.13e-8 |
| Max relative S gap, both halves | 4.64e-7 → 4.64e-7 | 5.80e-7 → 5.80e-7 | 5.58e-7 → 5.58e-7 |
| Max relative candidate gap | 2.74e-6 → 2.74e-6 | 4.90e-7 → 4.90e-7 | 2.50e-9 → 2.50e-9 |
| Reported early-exit cert LUs / one-call roots | 16 / 6 → 16 / 6 | 22 / 8 → 22 / 8 | 18 / 6 → 18 / 6 |
| Executed Halley LUs | 33 → 33 | 45 → 45 | 36 → 36 |
| Scan / fixed-Halley wall, s | 0.286 / 10.42 → 0.278 / 10.47 | 0.316 / 16.57 → 0.300 / 16.11 | 0.303 / 13.32 → 0.406 / 13.90 |

R's printed total is 38/38 and 0 extra in both runs. The external scanner has no fallback path. Six Hermite sample factorizations per band exclude the midpoint row-scale LU and the reproduction-only controls and held-out evaluations. The §7 early-exit walls 5.05/8.10/6.66 s are projections. The fixed-iteration measured walls are above.

| H data, external → rerun | A | B | C |
|---|---:|---:|---:|
| Dump max relative S gap at midpoint | 8.44e-15 → 8.44e-15 | 3.83e-13 → 3.83e-13 | 1.16e-14 → 1.16e-14 |
| First derivative gap to production | 3.26e-14 → 3.26e-14 | 3.06e-12 → 3.06e-12 | 1.13e-13 → 1.13e-13 |
| Second derivative gap to finite differences | 3.45e-9 → 3.45e-9 | 8.78e-7 → 8.78e-7 | 1.24e-8 → 1.24e-8 |
| Fast exact D, ms/eval | 1.482 → 1.534 | 1.664 → 1.621 | 1.600 → 1.516 |
| Hermite-1(M), K=9, candidate count / max relative gap † | 11 / 1.86e-8 → same | 15 / 4.17e-7 → same | 12 / 5.46e-5 → same |
| Hermite-2(M), K=9, candidate count / max relative gap † | 11 / 8.15e-9 → same | 15 / 1.57e-5 → same | 12 / 1.68e-6 → same |

† Disposable evidence. At equal K=9 on C, value AAA(S) Window-1 gap was 4.72e-3 → 4.72e-3 and Hermite-2(M) 5.91e-8 → 5.91e-8, about 7.99e4-fold. With 33 samples over eight windows, value AAA(S) gave 8.31e-4 → 8.31e-4, Hermite-1(M) 2.58e-7 → 2.58e-7 and Hermite-2(M) 3.95e-9 → 3.95e-9, about 3.22e3- and 2.10e5-fold. The reproduced H candidate count is 38/38 for either order under the original scan and matching rule.

| Additional §7 R controls, external → rerun | A | B | C |
|---|---:|---:|---:|
| Global K=6 one-sided / two-sided max S gap | 1.38e-4 / 1.01e-6 → same | 4.53e-3 / 3.87e-5 → same | 4.60e-4 / 1.09e-6 → same |
| Matter rank-one fit error / fluid nodes | 4.86e-16 / 1592 → same | 1.00e-15 / 1543 → same | 1.00e-15 / 1543 → same |
| Sub-band Q-DEIM node range / projection error | 48–53 / 4.0–4.2e-15 → same | 50–55 / 3.7–4.3e-15 → same | 51–58 / 2.2–3.7e-15 → same |
| Sub-band reduced orders | 105/108 → same | 108/108 → same | 108/108 → same |
| Sub-band evaluation, ms | 0.531/0.552 → 0.551/0.540 | 0.580/0.590 → 0.560/0.581 | 0.563/0.600 → 0.589/0.970 |

§7 lists 50–58 Q-DEIM nodes. The raw range is 48–58 (3.1–3.8% of 1543). The C pole-hull endpoint and clearance were −2.148546 and 0.0151 externally, versus −2.1485459972 and 0.0150951114 in the production setup. The contour below tests the nearest grid pole, whose distance can differ. [Clearance probe](logs/hull-clearance.out)

| Additional §7 H comparisons †, external → rerun (max / W1 for AAA, max S → M for H) | AAA(S) | AAA(M) | H1 | H2 |
|---|---:|---:|---:|---:|
| A global 9 | 1.19e-3 / 9.51e-7 | 1.92e-3 / 1.81e-6 | 1.24e-6 → 1.07e-6 | 5.21e-7 → 4.86e-7 |
| A windowed 33 | 8.90e-5 / 1.34e-7 | 2.97e-5 / 1.08e-7 | 1.98e-8 → 8.61e-9 | 8.70e-11 → 1.22e-10 |
| B global 9 | 1.30e-2 / 3.85e-4 | 1.04e-2 / 5.98e-5 | 1.75e-5 → 2.27e-5 | 6.56e-6 → 2.83e-6 |
| B windowed 33 | 2.37e-4 / 8.48e-5 | 1.18e-4 / 7.07e-6 | 4.31e-8 → 2.82e-8 | 1.18e-10 → 3.58e-10 |
| C global 9 | 4.72e-3 / 4.72e-3 | 9.90e-4 / 1.51e-4 | 7.67e-5 → 3.87e-6 | 7.28e-7 → 1.44e-7 |
| C windowed 17 | 3.76e-2 / 3.76e-2 | 4.39e-3 / 2.56e-3 | 1.91e-3 → 1.75e-4 | 1.88e-4 → 2.00e-5 |
| C windowed 33 | 8.31e-4 / 8.31e-4 | 4.35e-5 / 4.35e-5 | 2.57e-6 → 2.58e-7 | 2.19e-8 → 3.95e-9 |

† Every value in this table is identical external and rerun at printed precision. The arrow in H columns marks the S-to-M comparison. Global K=9 C H1(M) W1 improves 1.22e3-fold over value AAA(S), while the external headline’s 3.28e4 uses the H2 maximum. The K=17 value AAA(S) C candidate gap was 5.90e-5 in both runs, 35.1× H2(M) K=9. The simple-pole K=49 controls were 1.09e-12 / 2.40e-12 / 2.53e-11 (A/B/C), identical.

## Source audit

ROM, dump and analysis refer to the preserved external files. Production line numbers are from the uninstrumented export. [ROM](originals/il_exp4_rom.f90) · [Dump](originals/il_exp4_dump.f90) · [Disposable analysis](originals/il_exp4_analyze.py) · [Survey settings and certify](originals/qnm_mode_mod.f90#L929)

| Component | Production inputs and implementation boundary |
|---|---|
| Setup and Gram | Both harnesses call `prepare_potential_qnm(2,401,8,8,1,...)` (ROM 1523, dump 689). The production setup supplies geometry, surface weights, trial jets, Gram and coefficient tables (`potential_qnm_mod.f90:36–61,476,841`). R uses production `smallest_qnm_eigenvalue` with that Gram (ROM 1677). H scales by its diagonal then solves an ordinary eigenproblem of G⁻¹S (analysis 337–340, 375–388). |
| Assembly and closure | Both read production `vacuum_terms`, `matter_terms`, `rhs_terms`, `grid_poles`, `quad_poles` and `weak_terms`. Both reimplement operator packing, frequency assembly and the real 2M factorization (ROM 183–609, dump 137–494). Production admits every point before assembling or factoring (`potential_qnm_mod.f90:554–585,1171–1185`). |
| Projection and model | Both reuse production `helicity_field_jets`, volume, trial jets and stencil weights. They reimplement Schur projection and derivative solves (ROM 681–829, dump 535–649). R fits 98 scalar-frequency samples per sub-band with Q-DEIM and a 1e-13 Gram-basis cutoff (ROM 955–981,1238–1244). H uses a column-scaled confluent Loewner SVD (analysis 248–333). |
| Root leakage and filtering | R's Lobatto training nodes depend on interval endpoints (ROM 1627–1632), and H's on the experimental grid (dump 721–737). R fixes a held-out point 9.59e-5 from the first C reference and one 1.49e-3 from the first A reference (ROM 1557–1563, reference files line 1). Both score references by nearest candidate independently, with a 1e-2 relative cutoff (ROM 1700–1723, analysis 540–551). Candidate scan screens are \|μ\| < 1e-3 for R and 1e-2 for H (ROM 1687, analysis 363), followed by 1e-4 and 1e-3 absolute deduplication. |
| Certification | R runs three Halley iterations per reference and counts the first relative step ≤1e-10, using max(\|ω\|,1) after stepping. The reference is used for gap statistics (ROM 1311–1320). H never certifies and adds a 25-node Hermite model of D for its candidate scan (analysis 511–538). Production `certify` uses its own slope, rcond refusal, locality, cache and floor policy, then counts nodes from the accepted full-order eigenvector (`qnm_mode_mod.f90:929–987,1395–1406`). |

## Production survey comparison

Baseline is `survey_potential_background` (`src/qnm/potential/potential_qnm_mod.f90:129–186`). All methods use production trial selection, admission, Gram, reflection map and eight-window certification. Each replacement supplies the scan candidates and the model values for the two finite-difference slope calls that production `certify` requires. The step numerator, rcond check, accepted eigenvector and node counts come from full-order pencils. The `certify` body is byte-identical. R reuses endpoint Lobatto Hermite snapshots and Q-DEIM. H uses global Hermite-2 at K=9 and adds exact Cowling D. The scan keeps the published amplitude screens as candidate filters. Matching is one-to-one after certification, requires both ray node counts, and uses the production relative duplicate tolerance of 1e-8 or twice the larger reported floor if higher. Reference root files are absent from these runs. [Certification diff](logs/certification-hook.diff) · [Baseline wrapper diff](logs/background-hook.diff) · [Certify identity](logs/reuse-and-certify.txt)

Wall spans the production survey call and includes trial setup, model construction, scan and final certification. C reuses B's setup for all three methods. Equilibrium generation precedes the surveys and is shared. The baseline's sample LUs include its fallback samples. Each R band charges six snapshots plus one midpoint LU for row equilibration. Small reduced-matrix factorizations are included in wall. Certification counts are actual metric LUs at the production call sites, excluding exact cache hits and including failed attempts. Fallback counts are windows out of eight.

| Band | Method | Found/missed/extra | Sample LUs | Cert LUs (1/2/3 LUs per root) | Fallback | Total LUs | Setup / offline / scan, s | Wall, s (speedup) | Max certified gap |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| A | Baseline | 11/0/0 | 33 | 21 (1/10/0) | 0 | 54 | 3.71 / — / — | 60.53 | — |
| A | R 3+3 | 11/0/0 | 7 | 16 (6/5/0) | 0 | 23 | 3.72 / 7.04 / 0.30 | 31.01 (1.95×) | 9.58e-10 |
| A | H 9 | 11/0/0 | 9 | 20 (2/9/0) | 0 | 29 | 3.68 / 4.24 / 0.73 | 33.10 (1.83×) | 8.96e-10 |
| B | Baseline | 15/0/0 | 43 | 24 (6/9/0) | 1 | 67 | 4.43 / — / — | 71.51 | — |
| B | R 3+3 | 15/0/0 | 7 | 22 (8/7/0) | 0 | 29 | 4.42 / 8.09 / 0.33 | 39.67 (1.80×) | 7.64e-10 |
| B | H 9 | 15/0/0 | 9 | 29 (2/12/1) | 0 | 38 | 4.38 / 5.44 / 0.77 | 46.20 (1.55×) | 9.94e-10 |
| C | Baseline | 12/0/0 | 41 | 20 (4/8/0) | 1 | 61 | 0 / — / — | 60.77 | — |
| C | R 3+3 | 12/0/0 | 7 | 18 (6/6/0) | 0 | 25 | 0 / 7.64 / 0.32 | 29.74 (2.04×) | 1.09e-9 |
| C | H 9 | 12/0/0 | 9 | 21 (3/9/0) | 0 | 30 | 0 / 5.54 / 0.76 | 34.88 (1.74×) | 6.11e-10 |

No extra floor-measurement LUs or incomplete windows. All retained roots used a 1e-10 relative step tolerance. R used 56 certification LUs and H used 70, against 65 for the baseline. H used five more certification LUs. Its savings came from replacing the baseline sampling. [Raw survey](logs/benchmark.out) · [Root and LU reconciliation](logs/bench-summary.out)

## Attacks

### 4a. Sample starvation on C

| Method | Candidates | Found/missed/extra | Fallback windows | Sample / cert / floor LUs | Total LUs | Wall, s |
|---|---:|---:|---|---:|---:|---:|
| R 2+2 | 12 | 12/0/0 | W2 | 12 / 28 / 0 | 40 | 54.65 |
| H 5 | 12 | 12/0/0 | 0 | 5 / 33 / 5 | 43 | 56.46 |

R's 12 sample LUs include five for the model and seven for native fallback. Production refused its W2 proposal at Re ω ≈ 4.25635 after one full-order evaluation and recovered the root. Its candidate gap was 7.14e-4, compared with the production locality radius 5.84e-4. The model's Q-DEIM scalar training residuals still lay below 4.6e-15 and did not flag W2. The independent S check flagged W2, W3, W6 and W7 at the production held-out reference level of 1e-5. W2 was 1.11e-5. That check was outside the timed survey and used 24 held-out frequencies from the reproduced dump.

H's training residual rose from 6.53e-8 to 3.44e-4. It is a global value and does not locate a window. The independent S check exceeded 1e-5 in W1, W6, W7 and W8. Production needed four certification LUs and five additional floor-stencil LUs for the C endpoint root. It ultimately accepted that root at 1e-10. Neither run lost a baseline root, so detection of a missing proposal remains unverified. [Raw attacks](logs/attacks.out) · [Root and LU reconciliation](logs/comparison-complete.out)

Attack census (1/2/3/4 LUs per returned root) was 1/10/1/0 for R and 0/4/7/1 for H. The raw trace subtracted the floor counter from the certification delta even though production keeps it separately. The reconciliation restores the delta using the emitted floor count and charges floor LUs in the total (`qnm_mode_mod.f90:645,1349,1365,1442`). The primary A–C runs had zero floor LUs, so their trace counts were unaffected.

### 4b. Endpoint root and closest pair

Baseline C's nearest root has Re ω = 2.2887368688 and Im ω = 0.0060567758, a real-frequency distance of 0.1250957602 from the admitted edge. The closest B pair has separation 0.3710005479 in the complex plane. Errors below compare the initial candidate with its production baseline root.

| Root | R abs / rel gap | R cert LUs | H abs / rel gap | H cert LUs |
|---|---:|---:|---:|---:|
| C endpoint root | 2.11e-9 / 9.21e-10 | 2 | 3.84e-6 / 1.68e-6 | 2 |
| B, Re ω = 8.2090521918 | 2.33e-10 / 2.84e-11 | 1 | 6.64e-9 / 8.09e-10 | 2 |
| B, Re ω = 8.5800527395 | 4.50e-13 / 5.25e-14 | 1 | 1.60e-7 / 1.86e-8 | 2 |

Each trace begins at the matching surrogate proposal. Baseline maximum adjacent spacings are 1.47940, 1.07137 and 1.14035 for A, B and C. [Full precision traces](logs/bench-summary.out)

### 4c. Conditioning and observed errors

R’s `κ₂(WᴴV)` at 3+3 was 1.07e4 / 4.16e4 on A, 2.04e3 / 2.77e4 on B and 8.91e4 / 6.11e3 on C (ascending signed frequency within each band). C at 2+2 gave 3.90e3 / 1.65e3. Its worst unscaled held-out S gap fell from 1.50e-5 to 6.49e-7. At 3+3 the eight C window errors span 2.64e-9 to 6.49e-7. The two sample levels give an attained error, with no evidence of an asymptotic floor. The near-roundoff Q-DEIM fit residual describes the coefficient interpolation only.

H's selected column-equilibrated SVD condition at K=9 was 2.94e12 / 1.29e7 / 3.56e8 on A/B/C. The C ladder uses the 49-node dump and exact sampled D, with a diagonally Gram-scaled Frobenius error over the same 24 holdouts. The best measured error was 1.15e-10 at K=17 and increased to 6.51e-9 at K=49. Each condition describes the chosen support set.

| H samples | Loewner κ₂ | Max held-out S gap |
|---:|---:|---:|
| 5 | 2.91e4 | 2.62e-4 |
| 9 | 3.56e8 | 1.44e-7 |
| 17 | 4.31e11 | 1.15e-10 |
| 25 | 4.83e11 | 1.94e-10 |
| 49 | 4.77e10 | 6.51e-9 |

### 4d. Complex contour at the nearest grid node pole

`setup%grid_poles(3,188,8) = -1.2968358666` in node coordinates gives signed ω = −2.1467664969 after the local time-factor and rotation shift (`potential_qnm_mod.f90:956–960`). This grid pole is 0.0168746116 from the admitted C edge. The closest distinct grid or quadrature pole is 5.21e-5 away, and no quadrature pole coincides. The production coefficient evaluator matched the public route exactly at a control point. The public route also admitted the upper complex point of the outer ring. All 24 contour solves succeeded, with minimum rcond 6.19e-7.

| Radius | Max ‖S‖F | Max ‖R‖F | Max ‖H‖F | Residue norm S / R / H | Max rel S gap R / H |
|---:|---:|---:|---:|---:|---:|
| 1.042e-5 | 3364.355 | 1.061e6 | 3364.356 | 2.86e-7 / 8.82e-4 / 9.70e-13 | 315 / 9.85e-6 |
| 2.605e-6 | 3364.302 | 9.173e5 | 3364.303 | 2.65e-7 / 8.52e-4 / 1.62e-17 | 273 / 7.64e-5 |
| 6.513e-7 | 3364.288 | 8.870e5 | 3364.290 | 5.27e-11 / 8.63e-4 / 1.55e-18 | 264 / 6.39e-5 |

Eight points per ring. The full-order norm barely changed as the radius shrank by 16×, and its contour residue estimate fell to 5.27e-11. The evidence supports a removable pole in full S at this grid node. H tracked S there. R extrapolation showed a persistent nonzero contour moment and errors over 260× the true pencil norm, consistent with a spurious singular contribution. This result concerns the tested grid pole. It leaves quadrature poles and other grid poles open. [Contour log](logs/attacks.out)

### 4e. Second rotating background

At axis 0.80, direct m=2 on [0.3,11.5], baseline returned 17 roots. R and H each gave 17/0/0 found/missed/extra with production certification. [Reconciliation](logs/comparison-complete.out)

## Resources and scope

All build and run commands used the one-job suite lock, single-threaded BLAS and OpenMP, a 30 min per-run timeout and a 10 GiB RSS watchdog. First run of each class also used `/usr/bin/time -l`. Before and after counters are in the resource files. Walls are single loaded-host measurements. [Runner](locked-run.sh) · [Resources](logs/benchmark.resources)

| Job | Peak RSS estimate / measured, GiB | Wall / CPU, s |
|---|---:|---:|
| Release build | 2.0 / 0.33 | 25.93 / 35.29 |
| Unchanged R reproduction | 3.5 / 5.93 | 157.94 / 156.08 |
| Dump | 2.5 / 2.72 | 240.13 / 238.13 |
| Disposable H analysis | 2.0 / 0.72 | 12.38 / 12.31 |
| Production comparison | 7.0 / 5.73 | 407.76 / 405.80 |
| Attacks including axis 0.80 | 7.5 / 4.35 | 328.59 / 326.33 |

Peak measured RSS was 5.93 GiB. It exceeded the initial R estimate, so later R jobs used the measured result to size the budget. Process swaps and host swap-outs during the measured jobs were zero. Wall above is the whole command, which can include equilibrium preparation and diagnostics. [Benchmark resources](logs/benchmark.resources) · [Attack resources](logs/attacks.resources)

The scratch Fortran entry points `find_candidates`, `build_projection`, `fit_subband`, `build_hermite`, `model_pencil`, `model_eigenvalue`, `scan_model` and `polish_model_candidate` wrap the ROM’s snapshot, basis, affine assembly and scan and the dump’s jets and Cowling evaluator. The C++ `fit_hermite2_pencil`, `loewner_rows`, `loewner_weights` and evaluation port the existing confluent algebra (`il_exp4_analyze.py:248–333`). Production `aaa_fit` (`qnm_mode_mod.f90:1581`) handles values and simple poles. `spectral_condition` uses the same LAPACK SVD as AAA for the nonsymmetric dual pairing, where the existing Gram conditioner (`qnm_mode_mod.f90:162–183`) assumes a Hermitian Gram. The contour calls the existing coefficient-form path. [Reuse search](logs/reuse-and-certify.txt) · [Bench wrappers](benchmark_models.f90) · [Hermite port](hermite_loewner.cpp) · [Attacks](attack_diagnostics.f90)

The driver adds `initialize_benchmark_star`, `compare_background` and `run_survey` around the experiment's star setup and production survey. Attack wrappers `load_pencils`, `held_out_errors`, `loewner_condition_ladder`, `pole_contour` and `full_form` reuse the dumped jets, the model evaluator and `evaluate_potential_form` (`potential_qnm_mod.f90:1108`). The log parser's `read_log`, `certificate`, `match_roots` and `attack_root` reconcile emitted records. Production's `roots_match` (`qnm_mode_mod.f90:1003`) is a many-to-one frequency check and has no node-count or certification-record inputs.

## Scope limits

The prior one-sided trial used a global nonrotating band and reached 9.4e-7 against its 1e-9 pencil-error bar (`records/qnm/il_phase3b.md:5–13`). Here the verdict uses production root acceptance and survey wall. The experiment does not establish the 1e-9 matrix-error bar over a whole band. No tracked edits, commits, branches or worktrees. No Wolfram or changes to EOS inputs. Hermite-1, windowed H and simple-pole H controls were reproduced as disposable evidence and have no production wall or certification claims.

The checkout advanced to `f3db9a7` during the measurements, including IL coefficient-form certification commit `86a47a3`. All timings and counts above use the fixed `8c56ca6` export. The later solver revision is outside this measurement.
