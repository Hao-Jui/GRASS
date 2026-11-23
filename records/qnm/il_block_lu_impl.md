# One-node QNM block sweep

Base `330547ebd25750f8c2a441ae03ff851acad181a1`. Production commit `bf439afe51f906451e0a290c0d20d9257f14fe58`.
Each occupied radial node owns one block. Interior rows carry three neighbours on each side. The three rows at each end retain the seven-node one-sided spans, including Schur fill.
The production sweep pivots within each diagonal block. It retains the real-embedded 1-norm condition estimate, adjoint solves, row scaling and sample-factor reuse.

## Callers and storage

| Route | Sweep and partition sites |
|---|---|
| IL pointwise and coefficient, including both derivative RHS | `src/qnm/potential/potential_qnm_mod.f90:1008,1014,1384,1786,1789,1813,1832` |
| Displacement pointwise and coefficient, including both derivative RHS | `src/qnm/quasiradial/displacement_qnm_mod.f90:296,770,798,811,820` |
| Radial and meridional Dirac | `src/qnm/quasiradial/dirac_qnm_mod.f90:273,275,387` |
| Vacuum band comparison and synthetic two-DOF condition probe | `tests/qnm/test_qnm_block_sweep.f90:43,67`, `tests/qnm/test_qnm_band_survey.f90:519` |
| Archived IL bench at its recorded revision | `records/qnm/il_algorithm_evidence/il_bench_mod.f90:138,296–309,1015,1390–1400,1490` |

Factor tiles at 401 × 8, complex values at 16 bytes each. Pivots and RHS storage are invariant under repartitioning.

| Route | RHS | Block rows, tiles | Factor value bytes, base → final | Pivot bytes | One RHS batch bytes |
|---|---:|---|---:|---:|---:|
| IL | 18 | 131 → 401, 391 → 2807 | 371,530,256 → 286,424,336 | 128,004 | 9,216,288 |
| Displacement | 32 | 131 → 401, 391 → 2807 | 371,576,464 → 286,447,504 | 128,012 | 16,385,536 |
| Meridional Dirac | 47 | 131 → 401, 391 → 2807 | 92,911,504 → 71,620,624 | 64,012 | 12,034,256 |
| Radial Dirac | varies | 131 → 401, 391 → 2807 | 525,168 → 404,208 | 4,812 | 19,248 per RHS |

The payload excludes descriptors, work arrays and any retained unfactored matrix. A residual request can retain one extra matrix of the same value size.

`rg -n 'call (solve_block_system|qnm_radial_blocks|qnm_field_radial_blocks)\(' src tests records/qnm -g '*.f90'` finds the callers.
`rg -n 'factor_(block|nodes)|apply_(block_inverse|nodes)|repack_nodes|subtract_block_product' src tests records/qnm -g '*.f90'` finds the existing bodies.
`factor_block_banded` replaces `factor_block_tridiagonal` in place at `src/perturbation/perturbation_grid_mod.f90:866`.
The production elimination and adjoint reuse the one-node algorithms at `records/qnm/il_block_lu_evidence/node_blocks.f90:88,141`; the archived driver uses a separate layout and scratch repacking.
The change extends `solve_block_system`, `subtract_block_product` and `apply_block_inverse` in `src/perturbation/perturbation_grid_mod.f90:722,846,908`.
`qnm_field_radial_blocks`, `assemble_qnm_field_band`, `block_row_scale`, `quadratic_block_terms`, and `quadratic_block_value` reuse the same entry and storage path in `src/qnm/qnm_tensor_grid_mod.f90:263,323,566,590,645`.
The packed scale pass absorbs the former `add_row_scale` at base `qnm_tensor_grid_mod.f90:588`. The entry writer inside the assembler uses slab offsets.
`block_row` owns the packed storage at `src/perturbation/perturbation_grid_mod.f90:36`. The wrong-partition and coefficient-form fixture follows the layout at `tests/qnm/test_qnm_block_sweep.f90:87,106,131`.

## G1 scalar-band reference

The base Release sweep supplied the operator, scales, exact input and output for each batch. Capture verifies that every omitted old tile is zero. Final Release solves replay the input using one factor per operator.
The scalar-band reference is `solve_band_system` used by `test_qnm_block_sweep.f90:65`, with the same real embedding, row scales and partial pivoting. Solution gaps use the complex max norm relative to the band solution. All residuals use the scaled Frobenius norm against the captured operator.
The 12 measurement operators and four rapid operators use SDIV 401 and MDIV 41. The axis 0.591875 rapid comparison uses the archived stage-5 MDIV 21 f-mode frequencies at 10 and 12 angular nodes (`HANDOFF.md:5200–5238`) and each MDIV 41 setup's upper pole-hull edge plus 0.02. [G1 data](il_block_lu_impl_evidence/G1.log)

The largest base-to-final relative rcond move was 3.097e-12 where both native paths estimated it. Native Dirac skips the estimate.
All 46 RHS sets passed both bars. Worst relative gap was 1.001e-11, with a 1e-9 bar. Ratios above three all occurred at N1 sphere, ω = 10.5 + 0.00105i.

| RHS set | Base gap | Final gap | Ratio | Final rcond |
|---:|---:|---:|---:|---:|
| 1 | 4.594e-13 | 3.015e-12 | 6.564 | 5.010e-7 |
| 2 | 1.306e-12 | 9.780e-12 | 7.491 | 5.010e-7 |
| 3 | 1.657e-12 | 1.001e-11 | 6.037 | 5.010e-7 |

The no-pivot control passed all 12 rapid RHS sets. Its worst ratio was 2.155 at the 12-node f-mode anchor, set 3. The reachable G1 cases did not exercise block-confined pivoting.

## G2 projected pencils and G3 Dirac spectrum

The eleven native IL and displacement pencils S met 5e-13. The maximum was 1.33949e-13 at MPA1, Re ω = 10.5.
At four frequencies, the separate derivative comparison exceeded 5e-13. Its worst S′ and S″ gaps were 2.071e-12 and 8.764e-11, both at displacement Re ω = 9.63086.
Dirac K, M and paired gaps were 1.488e-15, 1.686e-14 and 1.488e-15. [Native pencils and derivative gaps](il_block_lu_impl_evidence/G2.log)

The N1 axis 0.80 row has 40 in-band Dirac eigenvalues with unchanged node classes.
The largest relative move in ω² was 1.753e-9 (8.764e-10 in ω), at index 7, with ω² moving from 0.30867886038379827 to 0.30867886092487223.
All absolute Im ω gaps were zero. The rotating spectrum test checks block residual and F continuation at `tests/qnm/test_dirac_qnm.f90:198,259`. Its 1e-12 frequency agreement assertion at line 232 applies to spherical monopoles. Using that scale as an auxiliary comparator flags 35 rotating ω² moves. [Dirac row](il_block_lu_impl_evidence/dirac.log)

## G3 survey roots

Real gaps are relative to |ω_base|. Imaginary gaps are absolute. Root classes are the two node counts. The displacement comparison uses the complex relative gap and the sum of the two certification estimates.

| Survey | Roots, base → final | Worst real gap | Worst Im gap |
|---|---:|---:|---:|
| IL N1 sphere | 11 → 11 | 3.849e-14 | 1.212e-14 |
| IL MPA1 axis 0.88, m = +2 | 10 → 10 | 2.445e-13 | 1.723e-13 |
| IL MPA1 axis 0.88, m = −2 | 8 → 8 | 2.950e-14 | 1.322e-13 |
| IL SLy_SRq sphere | 7 → 7 | 1.531e-13 | 4.318e-13 |
| Displacement N1 axis 0.80 | 32 → 32 | 1.084e-10 | 1.407e-10 |

All root classes matched. The IL real gaps passed 1e-11. The displacement maximum complex relative gap was 1.094e-10.
One displacement certificate comparison missed. Class (0,0) moved from 1.71591570170170993 + 8.98780222916917412e-4 i to 1.71591570170160401 + 8.98780222924423560e-4 i. The 6.188e-14 relative gap is 3.236× the 1.913e-14 estimate sum (8.685e-15 + 1.044e-14).
Both runs had status 5 and flagged [0.3, 1.70456699245785637]. The base alone flagged [3.10913398491571247, 4.51370097737356879]. [Exact roots, flags, costs and timings](il_block_lu_impl_evidence/surveys.log)

## G4 loaded survey cost

Scratch Release builds placed two system-clock calls around the factor kernel. MPA1 uses the run mode that omits the independent reflection probe. Its survey wall sums both signed branches.

| Survey | LU count | LU seconds per call | Survey wall s | Process CPU s | Peak RSS B |
|---|---:|---:|---:|---:|---:|
| N1 sphere | 27 → 27 | 0.6317 → 0.4718 | 50.649 → 47.004 | 50.41 → 45.73 | 847,609,856 → 709,591,040 |
| MPA1 both signs | 52 → 52 | 0.6353 → 0.4442 | 97.430 → 88.946 | 98.57 → 87.77 | 857,587,712 → 763,379,712 |
| SLy_SRq sphere | 23 → 23 | 0.6159 → 0.4353 | 43.567 → 40.266 | 43.64 → 40.41 | 856,539,136 → 771,162,112 |
| Displacement | 93 → 71 | 0.6333 → 0.4341 | 161.239 → 126.804 | 160.95 → 126.20 | 2,187,247,616 → 1,757,577,216 |

Loaded survey wall savings were 3.64 s, 8.48 s and 34.43 s for N1, MPA1 and displacement, against the earlier projections of 5.9 s, 11.1 s and 18.4 s.

## G5 serial CTest and sentinels

All 23 selected entries passed, including the output-directory fixture. The sweep and grid entries were `test_qnm_tensor_grid`, `test_qnm_block_sweep`, `test_qnm_sampled_roots`, `test_qnm_band_survey` and `test_displacement_survey_loewner`.
The IL entries were `test_potential_qnm`, `test_potential_qnm_survey`, `test_potential_qnm_survey_rational` and `test_potential_qnm_rotating`.
The displacement and Dirac entries were `test_displacement_qnm`, `test_m0_rotating_qnm` and `test_dirac_qnm` with the standard, `_loose`, `_unstable` and `_spectrum` inputs.
The integration entries were `test_quasiradial_block`, `test_quasiradial_block_rotating`, `test_nonradial_block`, `test_nonradial_block_rotating` and `test_nonradial_block_off`.
The independent sentinels matched byte for byte: `test_gr_uniform` properties (1,400 B) and the radial/axisymmetric neutral `test_m0_rotating` rows with CPU times removed (7,767 B).
The first final GR sentinel missed its scratch MPA1 EOS link at `src/core/eos_mod.f90:63–65`. The retry passed with the tracked table linked read-only. Base CTest passed 4/4. [CTest output and hashes](il_block_lu_impl_evidence/ctest.log)

## Screen, pins and rulings

The original CI screen at `tests/qnm/test_qnm_block_sweep.f90:77` passed. All CTest pins and tolerances were retained.

| CI vacuum RHS columns | Base residual | Final residual | Bar |
|---:|---:|---:|---:|
| 3 | 5.993e-16 | 4.245e-16 | 1.1352e-14 |
| 1 | 8.442e-16 | 5.988e-16 | 1.19304e-14 |
| 0 | 0 | 0 | 1e-14 |

On the 401 × 8 and rapid G1 operators the same formula flagged 20 base and 21 final sets, 19 in common. The reference here is the scalar band solution in the common residual calculation.

| Operator / RHS set | Base residual | Final residual | Current bar |
|---|---:|---:|---:|
| sphere-2 / 2 | 2.003555e-12 | 2.337799e-12 | 1.195343e-12 |
| sphere-2 / 3 | 3.987332e-12 | 3.841695e-12 | 1.692131e-12 |
| sphere-3 / 1 | 1.852787e-11 | 1.151101e-10 | 3.778672e-12 |
| sphere-3 / 2 | 2.692077e-11 | 2.018073e-10 | 3.409663e-12 |
| sphere-3 / 3 | 1.985969e-11 | 1.319597e-10 | 2.340881e-12 |
| mpa1-1 / 2 | 5.139706e-13 | 1.451243e-12 | 9.135265e-13 |
| mpa1-1 / 3 | 5.384351e-13 | 1.234526e-12 | 8.573981e-13 |
| mpa1-2 / 1 | 1.630344e-11 | 7.035874e-12 | 2.084734e-12 |
| mpa1-2 / 2 | 5.936792e-11 | 1.884905e-11 | 5.181771e-12 |
| mpa1-2 / 3 | 1.089566e-10 | 2.183323e-11 | 7.824557e-12 |
| mpa1-3 / 1 | 3.726660e-11 | 7.465423e-11 | 5.110070e-12 |
| mpa1-3 / 2 | 3.185844e-11 | 4.689008e-11 | 3.366157e-12 |
| mpa1-3 / 3 | 2.641262e-11 | 3.973767e-11 | 2.571615e-12 |
| displacement-2 / 1 | 8.366001e-11 | 2.058628e-11 | 1.005298e-11 |
| displacement-2 / 2 | 2.600809e-10 | 7.455379e-11 | 1.279659e-11 |
| displacement-2 / 3 | 3.231920e-10 | 5.488081e-11 | 7.288579e-12 |
| displacement-3 / 1 | 2.977745e-11 | 8.972399e-11 | 1.308256e-11 |
| displacement-3 / 2 | 2.360565e-11 | 7.879975e-11 | 5.469491e-12 |
| displacement-3 / 3 | 1.867139e-11 | 6.094113e-11 | 3.116227e-12 |
| rapid12-1 / 1 | 2.744111e-12 | 6.685344e-13 | 1.586856e-12 |
| rapid12-1 / 2 | 1.238111e-11 | 4.274275e-12 | 2.207890e-12 |
| rapid12-1 / 3 | 1.479988e-11 | 3.665756e-12 | 2.800518e-12 |

For a 401 × 8 stress check, propose `r <= 2*r_band + 4e-10` to detect an incorrect operator or solve while admitting observed residual amplification. The largest excess over twice the band residual was 3.159e-10 on base and 1.984e-10 on final.
Dropping the reach-six tile (401,395) from N1 sphere at 10.5, RHS 1, still factored with status 0. Against the intact operator its scaled residual was 3.079, above the proposed 4.016e-10 bar. [Corruption test](il_block_lu_impl_evidence/G1.log)
For displacement, retain the sum-of-certificates bar and hold acceptance of the (0,0) deviation. For the rotating Dirac row, use the existing residual and F-continuation checks if the measured 1.753e-9 ω² move is acceptable. Use S for the projected-pencil bar and record the separate derivative moves.

## Resources and scope

The loaded-host runs used the shared suite lock, two build workers, one test job and one BLAS thread. Peak process RSS was 6,415,024,128 B on the 12-node hull band reference, below 10 GiB, with zero process swaps there. [Exact commands, CPU, walls, peak RSS and EOS hashes](il_block_lu_impl_evidence/resources.log)
Prepare `scratch/{base_src,driver,logs,run-base,run-final}` with `Cont`, `Res`, `Dat` and `eos` in each run directory. Link the four EOS inputs by the recorded hashes, extract `git archive 330547e` into `scratch/base_src`, and copy the evidence sources and launchers to `scratch/driver`.
From the lane root, run `build-both.zsh`, `prepare-capture.zsh`, `sphere-replay.zsh`, `campaign-replay.zsh` and `finish-gates.zsh` with `zsh`. The evidence observer adapts `il_block_lu_evidence/observe.f90:67,80,156`; replay uses the existing band solve and `subtract_block_product`. `corrupt.f90` reuses that residual calculation and the production sweep.
Derivative and displacement deviations remain open. The screen proposal, reference updates, a rotating Dirac frequency pin, and changes to the other lane or `HANDOFF.md` were outside the landed change. Raw operators, builds and timing instrument objects are retained only in scratch.
