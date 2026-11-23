# One-node block LU on assembled QNM pencils

_2026-11-22 · GRASS `afcade7` · Measurement only._

---

## Method

Release `grass_ci_lib` supplied the operator, row scales, RHS and projection. In-memory capture at `solve_block_system` checked the replayed scaled entries and scales. The archive solver and Dirac eigensolver object text survived symbol renaming byte for byte.
The three-node kernels were extracted verbatim from `src/perturbation/perturbation_grid_mod.f90:883–976`. At N1 sphere 1.2 they reproduced `S`, `S'`, `S''` bitwise with one LU and identical `rcond=6.293217565263174e-7`. [Known answer](il_block_lu_evidence/known.log)

All cases use 401 × 8, MDIV 41. N1 has K = 100 and central energy 2.0e15. MPA1_SR has `M_b=2.00000087` solar masses, `Omega_e=0.54200663`. IL uses m = +2 and Im ω = 1e-4 Re ω unless stated. Static Dirac has λ = 0.
Matched timings use the reference scaled RHS in each set. Production replay for the projected one-node derivatives uses that variant's own preceding solutions.

| Route and trials | RHS per set | Solve sets per LU |
|---|---:|---|
| IL (8,1), pointwise or coefficient | 18 | 1 for S, 2 with S′, 3 with S″ |
| Displacement (5,2) | 32 | 1 for S, 2 with S′, 3 with S″ |
| Meridional Dirac (8,2) | 47 | 1 static metric solve |

The landed survey requests three sets while training Hermite, two with IL exact-slope certification outside training, and one for ordinary out-of-training displacement. Certification checks rcond. Exact Cowling needs zero LUs. `src/qnm/qnm_mode_mod.f90:725–762,1136–1137`, `potential_qnm_mod.f90:149,1006–1012,1782–1829`, `displacement_qnm_mod.f90:161–163,798–821`, `dirac_qnm_mod.f90:379–387`.

The landed endpoints group nodes 1–7 and 395–401 for reach 6. Interior blocks hold three nodes for reach 3. The one-node rows retain boundary couplings and one-sided fill. Each layout pivots within its diagonal block. `src/qnm/qnm_tensor_grid_mod.f90:252–285,430–469`, `src/core/ope_eq_mod.f90:243–276` and scratch `repack_nodes`.

## Measurements

Five interleaved repeats, alternating order. Timing excludes copying, scaling, packing, residuals and projection. Speed is the ratio of three-node to one-node median seconds, then the median across RHS sets for solves.
Residuals (scaled Frobenius) and solution gaps (max norm) are maxima over RHS sets. Pencil gaps are relative to the reference max norm, with a paired max for Dirac (K,M). Eigenvalue gaps are relative to the reference eigenvalue nearest zero. Logs include absolute eigenvalue gaps, separate Dirac matrices and both derivatives. [Evidence](il_block_lu_evidence) · [Stage minima and medians](il_block_lu_evidence/timings.tsv)

| Model | ω or Re ω | LU / solve speedup | Residual 3 / 1 | Solution gap | Pencil gap | Eigenvalue gap | rcond 3 / 1 |
|---|---:|---:|---:|---:|---:|---:|---:|
| IL N1 sphere | 1.2 | 1.45 / 1.04 | 5.51e-13 / 2.64e-13 | 2.16e-13 | 4.47e-16 | 4.43e-13 | 6.29e-7 / 6.29e-7 |
| IL N1 sphere | 3.5 | 1.45 / 1.04 | 3.99e-12 / 3.84e-12 | 4.38e-13 | 8.76e-16 | 2.10e-13 | 4.89e-7 / 4.89e-7 |
| IL N1 sphere | 10.5 | 1.45 / 1.04 | 2.69e-11 / 2.02e-10 | 1.03e-11 | 8.79e-15 | 5.97e-13 | 5.01e-7 / 5.01e-7 |
| IL MPA1 0.88 | 1.2 | 1.43 / 1.04 | 5.47e-13 / 1.45e-12 | 2.98e-13 | 5.22e-16 | 1.38e-13 | 6.19e-7 / 6.19e-7 |
| IL MPA1 0.88 | 3.5 | 1.47 / 1.03 | 1.09e-10 / 2.18e-11 | 5.81e-12 | 2.23e-15 | 1.73e-13 | 3.69e-7 / 3.69e-7 |
| IL MPA1 0.88 | 10.5 | 1.40 / 1.02 | 3.73e-11 / 7.47e-11 | 7.90e-12 | 1.34e-13 | 1.18e-13 | 7.06e-7 / 7.06e-7 |
| IL MPA1 0.88 | −1.96423+0.00540i | 1.46 / 1.10 | 3.70e-13 / 1.84e-13 | 8.91e-14 | 1.12e-15 | 4.34e-8 | 6.46e-7 / 6.46e-7 |
| IL MPA1 0.88 | −2 | 1.38 / 1.02 | 3.82e-13 / 2.47e-13 | 9.21e-14 | 1.03e-15 | 7.81e-13 | 6.50e-7 / 6.50e-7 |
| Disp. N1 0.80 | 0.39175 | 1.46 / 0.98 | 3.07e-12 / 1.97e-12 | 9.40e-13 | 2.70e-14 | 3.50e-8 | 4.89e-7 / 4.89e-7 |
| Disp. N1 0.80 | 3.8 | 1.42 / 0.98 | 3.23e-10 / 7.46e-11 | 1.18e-11 | 7.10e-14 | 3.08e-13 | 1.77e-7 / 1.77e-7 |
| Disp. N1 0.80 | 9.63086 | 1.49 / 0.98 | 2.98e-11 / 8.97e-11 | 4.62e-12 | 1.10e-13 | 9.37e-7 | 7.45e-7 / 7.45e-7 |
| Dirac N1 0.80 | static | 1.43 / 1.03 | 6.70e-13 / 4.06e-13 | 3.27e-14 | 1.49e-15 | 3.37e-10 | 1.55e-10 / 1.55e-10 |

All 12 pencils returned status 0. Both layouts supply the production real-embedded 1-norm DLACN2 estimate with
5–11 inverse applications per call. The relative rcond gap is at most 3.10e-12. Loaded median seconds (3 / 1) span
0.188–0.421 / 0.171–0.387 for IL and displacement and 0.0482 / 0.0302 for Dirac, with a separate norm pass of
about 0.011 s or 0.0025 s for Dirac. Dirac production skips the estimate. All Dirac nodal counts matched.
The MPA1 near-pole no-pivot control completed. Base residual was 1.90e-13 and gap from three-node solution
7.44e-14, close to the pivoted measurements. The control at this anchor did not expose a pivoting failure.

## Projected cost

Projected reduction sums each stage's baseline batch seconds × count × (1 − 1/speedup), using the median speedup over the measured frequencies. Surveys use the landed loaded walls (MPA1 sums both signs), with prior measured stage costs per batch reweighted by current counts. Estimated LU wall shares are 33.4%, 33.3% and 32.0% for IL sphere, MPA1 and displacement. Projection assumes direct assembly into the layout and the same evaluation counts. [Current walls and LUs](il_mixed_skip_evidence/G5.log) · [IL stage costs](il_math_study.md#11-one-survey) · [Displacement stage costs](qnm_survey_profile.md#-measured-wall-split)

| Job | LU / solve sets / condition checks | Saving per job | Saving per root |
|---|---:|---:|---:|
| IL N1 survey, 11 roots | 27 / 63–81 / 18 | 5.88–5.93 s (12.0–12.1%) | 0.53–0.54 s |
| IL MPA1 both signs, 18 roots | 52 / 130–156 / 26 | 11.10–11.17 s (11.1–11.2%) | 0.62 s |
| Displacement survey, 32 roots | 93 / 199 / 82 | 18.42 s (11.4%) | 0.58 s |
| Meridional Dirac spectrum, 40 in band | 1 / 1 / 0 | 0.041 s (2.4%) | 0.0010 s |
| IL N1 seeded root | 4 / 7 / 1 | 0.83 s (12.8% solver, 7.7% with setup) | 0.83 s |

Survey per-root times are amortised. IL bounds allow two or three sets per certification. The missing displacement set/check counts and Dirac solve wall were measured with the original solver. Displacement reproduced the 32 roots, 93 LUs and two incomplete windows at 141.68 s loaded (13.0% projected on that wall). Dirac baseline was 1.680 s with 7.8% in LU. [Displacement census](il_block_lu_evidence/displacement-census.log) · [Dirac census](il_block_lu_evidence/dirac-census.log) · [Seeded root baseline](il_math_study.md#12-one-seeded-root)

## Shared callers and numerical gates

`rg -n 'call solve_block_system\(' src tests records/qnm -g '*.f90'` located the production IL pointwise and
coefficient routes (`potential_qnm_mod.f90:1010,1782,1785,1809,1828`), displacement pointwise and coefficient
(`displacement_qnm_mod.f90:798,811,820`), and radial/meridional Dirac (`dirac_qnm_mod.f90:379–387`).
Direct tests are `test_qnm_block_sweep.f90:67` and the arbitrary two-DOF block at `test_qnm_band_survey.f90:515–519`.
The archived IL bench also calls it (`il_algorithm_evidence/il_bench_mod.f90:138,296–309,1015,1390–1400,1490`).
The radial Dirac layout has the same radial partition with a different node width and was outside the measured cohort.
A generic block-banded body can represent both partitions and the standalone test block. A route-specific one-node
switch would require retaining the landed partition elsewhere.

Byte comparisons in earlier lanes cover the axis-0.80 `DIRAC_F` row and the 16 QNM/coupled stdout or properties
sentinels (including IL, displacement, Dirac, block and survey rows). The neutral m0 and background GR byte
sentinels have independent routes. [Dirac row](il_mixed_skip_evidence/G4.log) · [16 pairs](qnm_rotating_dirac_stage1.md#sentinel-comparisons) · [Neutral sentinels](il_mixed_skip_evidence/G6-sentinels.log)
The 1e-12 relative Frobenius pencil bars in `test_potential_qnm.f90:220–223`, `test_displacement_qnm.f90:294–295`
and `test_qnm_band_survey.f90:468–470` are within 10× of the corresponding route's worst max-norm layout gap.
The norms and comparisons differ. Root trajectories, byte parity and those CI rows with the candidate remain unmeasured.
The highest residual ratio was **7.50×** at N1 sphere 10.5 (set 2, 2.02e-10 versus 2.69e-11).
Nine sets exceed the analogous `2*reference+1e-14` screen in `test_qnm_block_sweep.f90:76–79`
(the test itself compares against the scalar-band solver). Keep deferred. A one-body replacement needs the residual
screen and the routed root/byte checks to pass. Current stage shares remain below the standing 90% LU reopening bar.

## Reproduction

```sh
git rev-parse HEAD  # input afcade7eb4c739be9cfbb7a8e8a864c6aa8b66b8
evidence=records/qnm/il_block_lu_evidence
zsh "$evidence/locked.zsh" build > "$evidence/build.log" 2>&1
zsh "$evidence/locked.zsh" measure known sphere mpa1 displacement dirac > "$evidence/link.log" 2>&1
zsh "$evidence/locked.zsh" measure dirac-census displacement-census >> "$evidence/link.log" 2>&1
awk -f "$evidence/summarize.awk" "$evidence"/{sphere,mpa1,displacement,dirac}.log > "$evidence/timings.tsv"
```

The launcher uses the suite lock, build-generated N1 EOS and local MPA1_SR (md5 `3f4045ae10275f3d3e6e3c17954d6672`). It fixes two fixture exits by creating `Cont/` (`src/core/sphere_mod.f90:217`) and linking the table (`src/core/eos_mod.f90:63–65`).
Peak benchmark RSS was 4.85 GB, above the initial estimate and below the 10 GiB stop. The census peaked at 4.09 GB. Per-process swaps were zero. The run logs give loaded wall and CPU.

Scratch functions only. The reuse search was `rg -n 'factor_block_tridiagonal|apply_block_inverse|subtract_block_product|dlacn2|[Bb]lock.*(band|sweep)' src tests records/qnm`.
`repack_nodes/factor_nodes/apply_nodes` extend `il_math_study_evidence/block_kernel_bench.f90:60–94` for end rows,
unequal widths, batched RHS and adjoints. The fixed-width random-operator body cannot represent these endpoints.
`reset_observer/observe_solve/observe_eigen/scale_rhs/save_operator/check_replay/compare_layouts` capture and replay at the
existing solver and eigensolver boundaries. `embedded_norm/estimate_condition/inverse/relative_residual/wall` use the
production algorithms at `perturbation_grid_mod.f90:798–845,857–879` and the benchmark's `system_clock`.
`prepare_background/fix_baryon_mass/get_pencil/check_known/measure_frequency/measure_dirac/count_production/same_bits/pencil_gap`
orchestrate existing callbacks and reuse the backgrounds of `il_math_study_evidence/il_study.f90:38–54,76–105`
and `tests/qnm/test_dirac_qnm.f90:337–356`.
