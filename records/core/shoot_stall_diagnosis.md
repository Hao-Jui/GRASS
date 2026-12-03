# Fixed-J shoot stall at 401 × 41

**Cause.** At the sampled angular-momentum maximum (largest trial J = 0.258938960, near axis ratio 0.6108462), `src/core/shoot_solver_1d_r_ratio_mod.f90:84–98` kept solving Armijo trial equilibria. Four searches used all 15 trials. `src/utilities/shoot_mod.f90:311–317` reset the Jacobian and retried the same base after exhaustion. Each rejected trial still converged as an equilibrium. This samples the local peak and does not certify a global maximum.
Candidates before measurement were relaxation-cap/no-Omega exits, duplicated trial points from the clamp, and small residual improvements resetting the stall count. Per-trial coordinates, relaxation status and counter values distinguish them. All 124 trial coordinates were distinct within their respective searches, all trial returns were finite with Omega, and none hit the cap. The searches started with capped ±0.1 logit steps and halved through distinct points.

**Reproduction.** HEAD `0b691188c8761ced85401f6d22d0c1f309487fd3`. The sweep convention `2.5e14*14^(i/48)`, formatted as `%.14e`, gives index 10 = `4.33228164578280e+14`, printed as `4.332281646E+14`. Target file `1 0.75`.
`cmake -S . -B scratch/build -DCMAKE_BUILD_TYPE=Release`, then `cmake --build scratch/build --target grass -j 4` under the suite lock.
`zsh scratch/with_suite_lock.sh /usr/bin/time -l env GFORTRAN_UNBUFFERED_PRECONNECTED=1 GRASS_E_CENTER=4.33228164578280e+14 /Users/horay/ptmp/GRASS.wt/shoot_stall/scratch/build/grass`
`diff -u scratch/reference_errors.dat scratch/reproduced_errors.dat` and the same diff against `scratch/instrumented_errors.dat` were empty (18 residuals and iteration counts). Both exits were 1 with `Shooting stalled (er= 2.862E+00)`. Baseline wall 131.95 s, timed trace wall 141.87 s, reference wall 145.89 s.

**Wall seconds by call site**, counted with `system_clock` inside each rotation solve and around each TOV pass.
| Solve | Stalled count / s | Converged count / s |
|---|---:|---:|
| TOV seed passes, `src/core/sphere_mod.f90:47–48` | 3 / 0.047 | 3 / 0.042 |
| Starting rotation solve, `src/core/starting_model_mod.f90:77` | 1 / 0.970 | 1 / 0.748 |
| Printed residual, `src/utilities/shoot_mod.f90:388` | 18 / 11.394 | 5 / 1.961 |
| Jacobian perturbations, `src/core/shoot_solver_1d_r_ratio_mod.f90:148–149` | 12 / 11.330 | 2 / 1.144 |
| Armijo trials, `src/core/shoot_solver_1d_r_ratio_mod.f90:87` | 124 / 100.833 | 3 / 1.587 |
| Unconditional return to base, same file line 98 | 17 / 12.926 | 3 / 1.552 |
| Final output solve, `src/utilities/shoot_mod.f90:205` | 0 / 0 | 1 / 0.073 |
| Timed sums / process wall / remaining wall | 137.500 / 141.870 / 4.370 (3.08%) | 7.106 / 7.430 / 0.324 (4.37%) |

The trial and return-to-base solves took 113.760 s (80.2% of trace wall). The reference's 23.611 s printed CPU includes the Jacobians, leaving about 121 s of process CPU outside those timers (143.63 user + 0.75 sys). Exact historical per-site times are unavailable. The traced process was 2.8% faster than the reference.

**Stalled trials by printed step.** The signed logit step for trial `k` is `d/2^(k-1)`, so the table specifies every trial length. Iterations and wall seconds are in trial order. Every trial converged to the equilibrium tolerance, with zero cap, non-finite and no-Omega exits. “Exhaust” means Armijo rejected all trials.
| Step | Stall count | Trials / result | d | Relaxation iterations | Wall seconds by trial |
|---:|---:|---|---:|---|---|
| 1 | 0 | 1 accept | -0.1 | 39 | 0.847 |
| 2 | 0 | 1 accept | -0.1 | 40 | 0.887 |
| 3 | 0 | 1 accept | -0.1 | 41 | 0.873 |
| 4 | 0 | 1 accept | -0.1 | 44 | 0.929 |
| 5 | 0 | 1 accept | -0.1 | 45 | 0.939 |
| 6 | 0 | 1 accept | -0.1 | 43 | 0.845 |
| 7 | 0 | 2 accept | -0.1 | 44/45 | 0.868/1.385 |
| 8 | 0 | 15 exhaust | -0.1 | 44/43/42/41/40/34/33/33/32/31/30/26/23/19/17 | 0.901/0.860/0.848/0.853/1.232/1.074/1.047/1.039/1.009/0.982/0.946/0.827/0.738/0.622/0.561 |
| 9 | 1 | 6 accept | +0.1 | 43/39/41/41/40/34 | 0.944/0.838/0.840/0.838/0.865/0.700 |
| 10 | 0 | 15 exhaust | +0.1 | 43/41/41/41/40/34/33/33/32/31/30/26/23/19/17 | 0.891/0.880/0.835/0.848/0.826/0.699/0.686/0.708/0.699/0.680/0.660/0.573/0.517/0.433/0.388 |
| 11 | 1 | 7 accept | -0.1 | 44/43/42/41/40/34/33 | 0.914/0.878/0.854/1.009/1.157/0.975/1.052 |
| 12 | 2 | 15 exhaust | -0.1 | 44/43/42/41/40/34/33/33/32/31/30/26/23/19/17 | 0.765/0.761/0.761/0.735/1.109/0.978/0.959/0.963/0.927/0.990/0.944/0.819/0.731/0.625/0.556 |
| 13 | 3 | 8 accept | +0.1 | 43/34/41/41/40/34/33/33 | 0.788/0.654/0.798/0.797/0.767/0.656/0.621/0.637 |
| 14 | 4 | 14 accept | +0.1 | 43/40/41/41/40/34/33/33/32/31/30/26/23/19 | 0.834/0.768/0.781/0.797/0.780/0.655/0.643/0.631/0.616/0.595/0.559/0.500/0.449/0.378 |
| 15 | 5 | 10 accept | -0.1 | 44/43/42/41/40/34/33/33/32/31 | 0.821/0.792/0.746/0.922/1.135/0.964/0.985/1.073/1.058/0.949 |
| 16 | 6 | 15 exhaust | -0.1 | 44/43/42/41/40/34/33/33/32/31/30/26/23/19/17 | 0.813/0.817/0.797/0.915/1.161/1.003/0.989/1.070/1.073/1.024/0.922/0.804/0.715/0.604/0.532 |
| 17 | 7 | 11 accept | +0.1 | 43/40/41/41/40/34/33/33/32/31/30 | 0.786/0.754/0.817/0.769/0.760/0.640/0.629/0.607/0.604/0.588/0.571 |
| 18 | 8 | 0 | — | — | — |

**Exit rules.** The caller searches only for `er > 1e-4`. `src/core/shoot_solver_1d_r_ratio_mod.f90:58–98` tries at most 15 values of alpha starting at 1. It accepts when `0.5*F_trial^2 <= 0.5*F_base^2 + 1e-4*alpha*slope0`, with `slope0=F_base*J_est*d` or `-abs(F_base*d)` if no estimate or a non-descent estimate. On rejection it halves alpha and leaves the trial fields as the seed for the next solve. A step below `1e-12` returns success without a trial. A normal search always re-solves the base. On exhaustion it reports failure, and the caller discards the proposed step, resets Newton state and cycles. The equilibrium cap is fatal at 2001 iterations (`src/theory/rotation_solver_mod.f90:167–176`).
`src/utilities/shoot_mod.f90:90–91,165–174` resets the stall count only for `er < er_best*(1-1e-6)`. Otherwise it increments and stops at 8, before another search. The last reset was step 10 (drop 1.026e-5). The final drop from the stored best 2.8619161786 was 2.15e-6, below the required 2.86e-6. Across steps 14–18 the net slope was −1.04e-8 per printed step. Armijo still accepted small moves, including step 14 at alpha = 1/8192. Rebuilds explain 83 = 2 + 40 + 41 and 100 = 19 + 40 + 41 iterations in the printed rows.

**Converging control.** Same target and seed, `GRASS_E_CENTER=6.5e14` (1.50×), exit 0 and final printed residual `7.391828E-09`. Trials per step were 1/1/1/0/0. All three accepted at alpha = 1, signed logit steps +0.32618245/−0.03019120/+0.00232823, 31/30/24 relaxation iterations and 0.586/0.556/0.445 s. Mean trial wall was 0.529 s versus 0.813 s stalled. The final output solve printed J = 0.999999993.

**Proposal.** For the fixed-J axis-ratio route, stop on the second exhausted search since the last stall-counter reset, giving the refreshed Jacobian a chance. Here that would stop after step 12 and skip 48.37 measured seconds of later trials and base restores. A reachable branch may need several relinearizations across a flat residual region. Stopping after the first exhaustion would already discard the measured improvement at step 10. Savings are a trace estimate.
`line_search_rp` has one call site, `src/utilities/shoot_mod.f90:312`, shared by the fixed-J and fixed-chi axis-ratio routes. The stall rule is in `shoot_single` for all three shooting modes. Its production calls are `src/utilities/shoot_mod.f90:45,58` and `src/utilities/constantJ_mod.f90:27`. The test call is `tests/qnm/test_potential_qnm.f90:921`, and archived direct calls are `records/qnm/il_block_lu_evidence/measure.f90:159`, `records/qnm/il_block_lu_impl_evidence/capture_driver.f90:172`, and `records/qnm/il_math_study_evidence/il_study.f90:97`.
Evidence: [stalled trace](instrumented_stall.log), [stalled timings](instrumented_stall.tsv), [control trace](instrumented_converged.log), [control timings](instrumented_converged.tsv). Temporary instrumentation reverted.
