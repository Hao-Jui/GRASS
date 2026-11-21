# m=0 displacement Schur pencil derivatives

## Step 0 · Native survey payoff, 2026-11-21

Exactly two surveys at `2b5200da09d36901b524e79f3486292a03b82320`, outgoing Lorenz, 401×8 QNM grid and 401×21 equilibrium grid, uniform rotation, central energy density `2.0e15 g/cm^3`, equilibrium tolerance `1e-12`. Both use the production band `[0.3, 11.536535939662851]` (`src/core/analysis_mod.f90:362`, `src/core/miscellaneous_mod.f90:10`). The axis 0.80 fixture uses `neutral_N1_K100` and reproduces the archived `Omega_e = 0.73813158121807376` and `M/Msun = 1.7587066938908680` at printed precision (`records/qnm/qnm_survey_profile.md:3–7`, `profile/baseline-rotating.log`).

| Case | Selected trials | Samples | Sample / cert / fallback / floor LUs | Total LUs | Certified roots | Incomplete windows |
|---|---:|---:|---:|---:|---:|---:|
| SLy_SRq, axis 1.00 | (8,0) | 41 | 41 / 11 / 0 / 0 | 52 | 6 | 0 |
| N1_K100, axis 0.80 | (5,2) | 49 | 49 / 53 / 0 / 0 | 102 | 32 | 0 |

| Case | Setup (s) | Sampling (s) | Certification (s) | Other (s) | Survey (s) | Nine baseline samples (s) | Gain bound |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| SLy_SRq, axis 1.00 | 4.433431 | 29.374967 | 12.019742 | 0.054595 | 45.882735 | 6.448163 | 1.998731× |
| N1_K100, axis 0.80 | 4.517656 | 37.501961 | 57.603557 | 1.543279 | 101.166453 | 6.888115 | 1.433915× |

Both bounds exceed 1.3×. The Step 0 deferral criterion does not fire. The bound is `T / (T - Ts + 9*Ts/N)` with `Ts` the real-band sampling callback wall and `N` the number of real-band sample calls. It holds the remaining measured wall fixed and charges nine samples at the baseline mean. Derivative and shared-model costs are unmeasured.

Both surveys returned status 0 with zero fallback windows and zero floor and ray calls. SLy_SRq returned the two extra roots `3.438027761924 + 0.054767459904i` and `3.615214919584 - 0.056878551303i` with pole/equator counts `0/0`, consistent with `records/qnm/qnm_srq_extra_roots.md:17`.

In the scratch driver, `timed_prepare` and `timed_evaluate` delegate to `prepare_survey_trial` and `evaluate_survey_trial` (`src/qnm/quasiradial/displacement_qnm_mod.f90:1134,1156`), following the prior driver's `phase_callbacks.inc` (`records/qnm/qnm_cert_projection.md:205–223`). The driver uses the same settings, ray policy, and returned-root filter as `survey_displacement_background` (`src/qnm/quasiradial/displacement_qnm_mod.f90:139–168`). Unchecked closure calls are samples, checked calls certify, and calls with an explicit trial slot measure the floor. The rational stage accounts for its first `result%rational_samples` unchecked calls before any fallback. The driver reconciled the callback calls and LUs with the survey and floor totals (`src/qnm/qnm_mode_mod.f90:619–679,1062–1069,1324–1365,1439–1442`). Survey wall excludes equilibrium construction. Other wall is the remaining engine time after the timed callbacks.

Scratch `/tmp/grass-disp-derivative.8BiqzI`, Release GNU Fortran 15.2.0, Accelerate, FFTW 3.3.10. `diff -qr src <scratch>/tree/src` reported only the CI panel copy. EOS copies match the source inputs byte for byte. The first scratch driver link attempt imported `dif` from the wrong module; the retry imports it from `src/theory/spin_workspace_mod.f90:10`. Neither survey had run at that point.

```sh
git archive 2b5200d | tar -x -C "$scratch/tree"
cp "$scratch/tree/tests/CI/para_panel.f90" "$scratch/tree/src/para_panel.f90"
cd "$scratch"
/bin/bash locked-run.sh build 0.8 /bin/bash build.sh
/bin/bash locked-run.sh link 0.3 /bin/bash link.sh
cd tree
/bin/bash ../locked-run.sh sphere 3.0 ../payoff ../inputs/sphere.nml
/bin/bash ../locked-run.sh rotating 3.0 ../payoff ../inputs/rotating.nml
```

Build and survey commands used the shared lock, `/usr/bin/time -l`, and a 10 GiB RSS watchdog, with one BLAS thread and `-j 2` for the build. Whole-process wall/CPU was `46.17/45.81 s` and `101.39/100.88 s`, with peak RSS `1.981/2.293 GiB`. Both processes exited 0 and recorded zero swaps; host swap counters were unchanged during both surveys. `logs/{sphere,rotating}.out` retain the `RESULT`, `LUS`, `WALL`, and `BOUND` lines and all roots. `logs/{sphere,rotating}.resources` retain the lock and memory records.

Steps 1–3, model runs, and CTests were outside this turn.

## Step 0′ · Native survey after surface moments, 2026-11-21

Exactly two surveys from the unmodified archive of `214a538bfdc7916a257ebe56985e87baf91a1a2e`. Settings, background inputs, and timing harness match Step 0. Scratch `/tmp/grass-disp-214a538.44lcH8` used the commands above with `git archive 214a538`. The owner withdrew the wall stop and speed bars on 2026-11-21. Gain bounds remain baseline estimates.

| Case | Trials | Samples | Sample / cert / fallback / floor LUs | Total LUs | Roots | Incomplete |
|---|---:|---:|---:|---:|---:|---:|
| SLy_SRq, axis 1.00 | (8,0) | 43 | 43 / 10 / 0 / 0 | 53 | 6 | 0 |
| N1_K100, axis 0.80 | (5,2) | 49 | 49 / 54 / 0 / 0 | 103 | 32 | 0 |

| Case | Setup (s) | Sampling (s) | Certification (s) | Other (s) | Survey (s) | Nine samples (s) | Gain bound |
|---|---:|---:|---:|---:|---:|---:|---:|
| SLy_SRq, axis 1.00 | 4.555180 | 30.382497 | 10.483645 | 0.054419 | 45.475741 | 6.359127 | 2.119847× |
| N1_K100, axis 0.80 | 4.701518 | 36.862363 | 57.236860 | 1.437460 | 100.238201 | 6.770638 | 1.428984× |

The sorted pole/equator sequences match Step 0. SLy_SRq's two extra 0/0 roots moved to `3.512256538407 − 0.039543710280i` and `3.550732085484 + 0.020627949677i`. Total LUs increased by one per case and measured wall changed by −0.407 s and −0.928 s. Whole-process wall/CPU was 45.82/45.63 s and 100.45/100.37 s. Peak RSS was 2.118 and 2.285 GiB with no process swaps and unchanged host swap counters. `logs/{sphere,rotating}.out` report status 0 and no fallback, floor, or ray calls.

## Step 1 · Outgoing Schur pencil λ derivatives

With `lambda = i*omega`, write `A U = B` and `S = D0 + lambda^2 G + C U`. The unscaled right-hand sides are `B′−A′U` and `B″−2A′U′−A″U`, using the existing scaled factor in both solves. The product rule gives `S′ = 2 lambda G + C′U + CU′` and `S″ = 2G + C″U + 2C′U′ + CU″`. The same block coefficients give `A′=A1+2 lambda A2` and `A″=2 A2`. The RHS uses the grid phase with sign + in the exponential for `1/chi`, including the exterior rows selected by `setup%density_moment`. The projection uses the quadrature phase with sign − for `chi` and the native scatter weights. The independent derivation audit checked the opposite signs, centre row, exterior density-moment rows, shared stencil reuse, and `d/dlambda = (1/i) d/domega`. The watchdog run of `wolfram/qnm_displacement_derivatives.wl` printed `DISPLACEMENT_DERIVATIVES {True, True, True, True, True, True, True, True}` and exited 0.

Optional `pencil_dlambda` and `pencil_dlambda2` use the outgoing coefficient form. On the Cowling path they give `2 lambda G` and `2G` with zero metric LUs. A second-order-only request computes the first solution derivative internally. Full-pencil requests on the incoming or pointwise routes return `NEUTRAL_BAD_INPUT`.

### Reuse and call sites

`rg -n -i 'call (prepare_displacement_qnm|evaluate_displacement_qnm|apply_displacement_grid_phase|displacement_projection_matrix|displacement_projection_derivatives|solve_block_system|quadratic_block_value|prepare_displacement_projection|subtract_block_product)\(' src tests -g '*.f90'`, and the phase search `rg -n "outgoing_(factor|phase_argument)" src/qnm`. The first-derivative Schur precedent is the existing IL evaluation at `src/qnm/potential/potential_qnm_mod.f90:1273–1291`. The displacement calculation keeps its own metric-source and projection phase factors. New bodies:

- `subtract_block_product` at `src/perturbation/perturbation_grid_mod.f90:631` lifts the original residual BLAS operations at `214a538:src/perturbation/perturbation_grid_mod.f90:618–629` for the derivative right-hand sides.
- `displacement_projection_derivatives` at `src/qnm/quasiradial/displacement_qnm_mod.f90:582` forms local first and second phase jets and calls the unchanged phase and scatter body at `214a538:src/qnm/quasiradial/displacement_qnm_mod.f90:536–566`. The value body accepts affine columns, so the derivative routine supplies a local column evaluated at the current frequency.
- `zeroMatrix` in `wolfram/qnm_displacement_derivatives.wl:29` checks the eight exact identities entrywise. The nearest check is `wolfram/verify_il_qnm_derivative.wls:30–31`, which simplifies rational first derivatives. The displacement check also covers distinct exponential phases. Search `rg -n "PossibleZeroQ|zeroMatrix|AllTrue" wolfram`.

Call sites in the landing source, with only the displacement module path abbreviated:

| Routine | Call sites |
|---|---|
| `prepare_displacement_qnm` | `displacement_qnm_mod.f90:1277`; `tests/qnm/test_displacement_qnm.f90:132,272,273,317,322,327,331`; `tests/qnm/test_m0_rotating_qnm.f90:133,209,214,220,224,229`; `tests/qnm/test_qnm_sampled_roots.f90:74`; `tests/qnm/test_qnm_band_survey.f90:307,327` |
| `evaluate_displacement_qnm` | `displacement_qnm_mod.f90:1197,1211,1330,1336`; `tests/qnm/test_displacement_qnm.f90:151,220,256,274,275,294,308,310,314,319,324,329,332`; `tests/qnm/test_m0_rotating_qnm.f90:206,211,216,222,225,231`; `tests/qnm/test_qnm_band_survey.f90:329` |
| `prepare_displacement_projection` | `displacement_qnm_mod.f90:708,1283` |
| `apply_displacement_grid_phase` | `displacement_qnm_mod.f90:729,774,782` |
| `displacement_projection_matrix` | `displacement_qnm_mod.f90:613,616,813` |
| `solve_block_system` | `displacement_qnm_mod.f90:763,776,785`; `src/qnm/potential/potential_qnm_mod.f90:636,1239,1242,1283`; `tests/qnm/test_qnm_block_sweep.f90:60`; `tests/qnm/test_qnm_band_survey.f90:384` |
| `quadratic_block_value` | `displacement_qnm_mod.f90:749,772`; `src/qnm/qnm_tensor_grid_mod.f90:522`; `src/qnm/potential/potential_qnm_mod.f90:1195`; `tests/qnm/test_qnm_block_sweep.f90:96` |
| `subtract_block_product` | `displacement_qnm_mod.f90:775,783,784`; `src/perturbation/perturbation_grid_mod.f90:618` |
| `displacement_projection_derivatives` | `displacement_qnm_mod.f90:818` |

### Verification

The scratch driver `inputs/derivative_check.F90` prepares the two Step 0′ equilibria and trial sets once per process. It compares the matrix jets with the fourth-order centred stencil at offsets `(-2,-1,+1,+2)*h` in real ω. The stencil uses weights `(1,-8,8,-1)/(12*i*h)`. It differences full S for first order and analytic S′ for second order, dividing the Frobenius difference by the analytic matrix norm. The near-root frequencies use a real offset of `1e-5` from the certified nodeless F on each background.

```sh
cd /tmp/grass-disp-214a538.44lcH8
/bin/bash locked-run.sh candidate-build 0.8 /bin/bash candidate-build.sh
/bin/bash locked-run.sh link-checks 0.7 /bin/bash link-checks.sh
/bin/bash checks-sequence.sh parity
/bin/bash checks-sequence.sh identity
```

`parity` links the same driver against the base and candidate archives. The numerical reference overlay exposes the existing affine cache and stencil to the external driver by one visibility declaration. The wrong overlay additionally replaces the two explicit `outgoing_phase_argument` calls for derivative orders with zero phase slope in the cached RHS and projection. Both variants keep the value-level outgoing factor and the metric operator polynomial.

Relative Frobenius errors are first / second derivative in each cell. The bars are 1e-8 / 1e-7.

| Fixture | ω | h = 1e-3 | h = 3e-4 | h = 1e-4 | h = 3e-5 | Phase slopes removed |
|---|---|---:|---:|---:|---:|---:|
| sphere | 1.406072381-0.000183469i | 2.69e-10 / 5.5e-11 | 8.22e-10 / 8.78e-11 | 1.8e-09 / 1.65e-10 | 5.52e-09 / 8.67e-10 | 0.305 / 0.0565 |
| sphere | 2.250000000+0.000000000i | 8.98e-11 / 1.13e-10 | 4.44e-10 / 2.64e-10 | 1.46e-09 / 1.64e-09 | 6.9e-09 / 3.76e-09 | 0.197 / 0.119 |
| sphere | 4.250000000-0.020000000i | 1.75e-10 / 2.45e-10 | 4.31e-10 / 8.67e-10 | 8.51e-10 / 9.28e-10 | 7.08e-09 / 5.75e-09 | 0.101 / 0.198 |
| rotating | 0.599854964-0.000002674i | 1.7e-10 / 5.3e-12 | 3.06e-10 / 3.62e-11 | 1.36e-09 / 7.91e-11 | 5.05e-09 / 3.03e-10 | 0.47 / 0.0516 |
| rotating | 2.100000000+0.000000000i | 1.26e-10 / 5.38e-11 | 2.31e-10 / 2.02e-10 | 6.69e-10 / 3.88e-10 | 2.87e-09 / 1.98e-09 | 0.135 / 0.102 |
| rotating | 4.125000000+0.025000000i | 3.17e-10 / 4.12e-10 | 1.07e-09 / 1.16e-09 | 2.67e-09 / 4.12e-09 | 5.72e-09 / 5.97e-09 | 0.0768 / 0.0856 |

At `h=1e-3` the maxima are `3.169e-10` for S′ and `4.12e-10` for S″. All 24 frequency/step pairs pass both bars. Both models printed `OPTIONAL PASS first-only second-only cached-LU incoming pointwise zero NaN Inf`. Full fresh evaluations used one LU. The cached second-order-only call used zero additional LUs and matched the joint request. The wrong variant preserves S at all six points and has minimum relative errors `0.07678` for S′ and `0.05158` for S″, both above the `1e-3` falsifier.

### Default-output parity

`cmp` passed for both base/candidate streams from the Release archives in `logs/parity-landing-compare.out`. Each stream contains the trial Gram matrix and condition, the three native sample matrices and eigenvalues, a checked legacy coefficient evaluation (pencil, value, metric, coefficients, residuals, condition, isolation, counts), and a Cowling evaluation. SHA-256 is `b98293fae16958902a3f22ae3e979770cf77bbb49a96b50491dd9ca71427618a` for SLy_SRq and `cc90b3021763bd1bd90316cc024b298de19bdc90d446350ba422197caa5926d0` for the rotating case.

The initial comparison found spherical low-order differences. `stage-check.sh` isolated them to the evaluated polynomial blocks and the affine projection at `4.25 − 0.02i`. The RHS, solved columns, direct pencil seed, and band residual matrix matched at the checked stages. The landing restores the value Horner expressions and scatter body (`qnm_tensor_grid_mod.f90:542`, `displacement_qnm_mod.f90:549`). A replay from byte-identical pencils and eigenvectors reproduced the checked reduced-residual difference. Separating its scalar norm evaluations recovered the baseline (`displacement_qnm_mod.f90:901`). After those changes, one rotating reconstructed component differed by one ULP. The scratch link capture in `link-capture.sh` matched the uninstrumented output streams and found the rotating solver RHS and returned columns identical. Moving solved-array ownership immediately after the successful solve recovered byte parity on both backgrounds (`displacement_qnm_mod.f90:769`, `logs/metric-orderings.out`). The clean Release comparison repeated that result.

`/bin/bash verify-landing.sh` in the Step 0′ scratch directory rebuilt the landing candidate and ran final parity and identity checks with the same timed 10 GiB lock wrapper.

The final identity runs took 50.01/49.61 s and 56.96/56.65 s wall/CPU for SLy_SRq and N1_K100. Peak RSS was 2.567 and 2.887 GiB. Raw step and wrong-variant rows are in `logs/{identity,wrong}-{sphere,rotating}.out`.

## Step 2 · Cowling split

D comes from the existing `evaluate_displacement_qnm(..., cowling=.true.)` quadrature path. The reference metric-only pencil is the affine evaluator with its seed `D0 + lambda**2*G` set to zero in a scratch object, so the native BLAS call returns the independently accumulated `C U`. The comparison uses `||S-D-CU||_F / ||CU||_F`.

| Fixture | ω | Relative gap |
|---|---:|---:|
| SLy_SRq | 1.406072381 − 0.000183469i | 1.51919770e-14 |
| SLy_SRq | 2.25 | 2.74758759e-14 |
| N1_K100, axis 0.80 | 4.125 + 0.025i | 8.25482395e-15 |

All three pass the `1e-12` bar. Native S and the metric-only evaluation each used one LU per point. D used zero LUs and its derivative outputs matched `2 lambda G` and `2G` at every point.

```sh
cd /tmp/grass-disp-214a538.44lcH8
/bin/bash checks-sequence.sh split
```

The comparison driver and scratch-only overlay are generated by `link-checks.sh`. The `logs/{split,metric}-{sphere,rotating}.out` outputs report the comparisons and the paired `.resources` files retain the timed lock records.

## Step 3 · Shared Hermite survey

The detached rebase from `b986b03` onto `3d3d6b3` applied both commits without conflicts. The real-band callback supplies unscaled `S`, its two lambda derivatives and the Cowling split `D = D0 + lambda**2 G` from the selected trial. Cowling reuses the affine stiffness, with derivatives `2 lambda G` and `2G`. Training uses the outgoing solver with one LU and the shared engine's Gram scaling. The exact-only callback bypasses metric allocation and QZ.

The trial activation used the native window rule on the rays, then re-ran the whole survey natively when a ray root was found to preserve the real-band roots as well. The shared body applies its `1e-5` training residual threshold and reports the equilibrated Loewner condition. Production keeps the native entry point because both stable-case completeness gates failed. The adapter remains available to explicit callback callers.

Scratch `/tmp/grass-disp-hermite.yM0ffX`, Release GNU Fortran 15.2, Accelerate, FFTW. The two archives used a copied CI panel and the same Release flags. The three 401×8 surveys used the Step 0′ band and equilibrium settings. The unstable case used a spherical `neutral_N1_K100` model at `2.616481053e15 g/cm³`. The first baseline launch exited before the survey in `sphere_mod.f90:217`, missing the scratch `Cont` directory. `base-sphere-layout.out` retains that failure. Both scratch exports then received `Cont` and `Res`.

| Case | Native → model roots | Found / missed / extra | Max matched relative gap | Model certificates | Incomplete windows |
|---|---:|---:|---:|---:|---:|
| SLy_SRq | 6 → 5 | 5/1/0 | 7.31982627e-11 | 5/5 | 0 |
| N1_K100 axis 0.80 | 32 → 24 | 24/8/0 | 1.30062717e-10 | 24/24 | 1 |
| Unstable N1_K100, native replay | 7 → 7 | 7/0/0 | 0, bitwise | 7/7 | 0 |

Each match uses both node counts and relative complex-frequency gap at most `1e-8`. SLy_SRq's native pair is `3.512256538407 − 0.039543710280i` and `3.550732085484 + 0.020627949678i`, both 0/0. The model retained the second and silently missed the first. A certification refusal would have set the fallback flag before the native window survey (`qnm_mode_mod.f90:1397–1405`). Zero fallback windows rules that out. The H1 guard found no unmatched candidate in the same case. These logs do not isolate interpolation from candidate scanning or polishing. All eight rotating misses lie in the flagged window `[0.3, 1.704566992458]`.

| Case | Sample / cert / fallback / floor LUs, base → model | Setup s | Sampling s | Certification s | Floor s | Survey s |
|---|---|---:|---:|---:|---:|---:|
| SLy_SRq | 43/10/0/0 → 9/12/0/5 | 4.664 → 4.650 | 30.676 → 8.839 | 10.683 → 12.426 | 0 → 3.529 | 46.081 → 29.466 |
| N1_K100 axis 0.80 | 49/54/0/0 → 9/47/0/0 | 4.854 → 4.774 | 37.536 → 10.684 | 58.428 → 51.859 | 0 → 0 | 102.288 → 67.797 |

Both fits used eight support nodes, with zero fallback windows out of eight. The selected sets were `(8,0)` (9 columns) and `(5,2)` (32 columns).

| Case | Training relative residual | Equilibrated Loewner condition | Held-out relative gap for S |
|---|---:|---:|---:|
| SLy_SRq | 1.18971147e-6 | 2.63479915e9 | 2.81829427e-6 |
| N1_K100 axis 0.80 | 2.99031494e-7 | 2.13431929e9 | 1.75679130e-5 |

Held-out gaps come from certificate evaluations. The exact-only calls used zero LUs (904 and 1395 calls). The unstable comparison matched the raw complex roots and both node counts bitwise via `ROOT_BITS`, including both imaginary rays. Replay used the native 61 LUs after a 35-LU model attempt. Baseline, replay alone and full model plus replay took 53.475, 53.102 and 88.928 s. Survey times exclude equilibrium construction and include engine overhead. Normal model runs used at most 2.69 GiB RSS.

The starved SLy_SRq run used (K=3). Training residual `0.477602` and condition `225.956` sent all eight windows to the native window rule. It returned four certified roots, missed both extra roots, and marked `[3.109133984916,3.811417481145]` incomplete. It used 3/11/66/0 LUs and took 66.948 s. The native reference uses the rational band stage before window fallback.

The axis-0.80 scratch guard attack withheld `9.347417515912 + 8.62714078e-7i` before certification. Native pin `9.347417523472 + 8.61127287e-7i`, nodes 4/6. The guard marked window 7, `[8.727401954747,10.131968947205]`, in addition to the original incomplete window. The other 23 nominal model roots matched bitwise. The result stayed `NEUTRAL_BRANCH_LOST`, with 54 LUs versus 56 nominal and 65.970 s.

The targeted batch passed all six rows and two fixtures in 153.39 s. In `test_qnm_band_survey` (201×6) the model returned the native F root with matching node counts and no fallback. With (K=3) and the existing test-only `forced_tolerance` used as the training threshold, the residual was `3.889047e-10`. The fit refused, and its only window recovered the certified F root natively. Both IL sentinels (`test_potential_qnm_survey` and `test_qnm_sampled_roots`) matched stdout byte for byte after removing timing fields.

Search `rg -n 'survey.*split|pencil_only|fallback_settings' src/qnm tests/qnm`. New `evaluate_displacement_survey_split` (`displacement_qnm_mod.f90:1362`) follows IL's `evaluate_potential_survey_split` (`potential_qnm_mod.f90:358`) and calls the displacement evaluator for its two paths. New `check_displacement_split` (`test_qnm_band_survey.f90:303`) follows the algebraic split/refusal probe (`test_qnm_sampled_roots.f90:67–79`) with the displacement F root and its two node counts.

Reproduction commands and outputs live in the scratch directory. `bash baseline.sh` and `bash candidate.sh` run the survey and CTest batches. `bash guard-sequence.sh` runs the scratch withheld-proposal overlay. `compare.rb` and `compare-sentinels.rb` extract the gates. Each survey and each CTest row ran once per requested variant through `locked-run.sh`. The tested adapter and test changes match the committed versions. The scratch caller switch was dropped from the commit following the missing-root measurements. The full CTest suite, 45-column surveys, timing repeats, and Lorenz-closure accuracy work were outside this run.
