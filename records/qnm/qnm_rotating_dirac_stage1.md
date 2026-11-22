# Rotating Dirac stage I

_2026-11-21–22, detached lane from `1e13ffd5eeb38e488649a74a513481870c417df0`. Scope and bars follow the [design](qnm_rotating_dirac_design.md)._

## Solver and checks

At zero spin, monopole trials use the landed three-field radial solve. All other inputs use five fields on every Gauss ray. The metric profiles share the radial block assembly, with real entries and one factorisation for all right-hand sides through the existing complex-storage LU. The existing real `DGGEV` wrapper returns both trial eigenvectors on the five-field path. The pencil is $K u=\omega^2(G+M_\beta)u$.

The spectrum driver measures against the three-field path with the same sampled background. It identifies the spherical monopoles by the kinetic Gram and continues F by maximum absolute, normalised overlap in the current background's Gram. The three family fractions are squared norms of orthogonal projections onto the individual trial families, divided by the full squared norm. At finite rotation those families can overlap. The radial-momentum RMS uses the landed fluid mask $0.05<r/r_e<0.95$, radial and Gauss angular weights, and the local sum of absolute projected Ricci, stress, and projector-variation contributions as scale. The common factor of $\lambda$ cancels in the ratio. The solver clock covers metric profiles, the weak projection and eigenpairs including root sorting. Residual reconstruction, equilibrium and setup are timed only in the process wall.

The retired assertions were `rotation refused` and `non-monopole trials refused`. The new assertions are `rotating setup used five fields` and `non-monopole spherical setup used five fields`, each checking successful solution and the assembled field count. `refused setup refused`, the scalar-tensor refusal and the other landed assertions are retained.

## Reuse and callers

`rg -n 'call (assemble_qnm_metric_band|qnm_radial_blocks|real_generalized_eigenpairs)|qnm_unknown_index\(' src tests` traced the shared arithmetic to the pointwise and coefficient displacement paths, the IL paths, Dirac, the continuation eigenproblem and the tensor/block tests. The grid's `helicity_frame_jets` and `jet_matmul` supply the cylindrical shift jets. The production module adds no procedure.

- `measure_dirac_spectrum`. `rg -n 'mode_overlap|prepare_displacement_qnm|cheb_std_base|call dposv' src tests` found background preparation and F continuation in `tests/qnm/test_m0_rotating_qnm.f90:120-133,159-181`, the fit in `tests/qnm/test_potential_qnm.f90:825-830` and the kinetic solve via `dposv` in `src/perturbation/f_mode_continuation_mod.f90:57-61`. The test reuses the preparation, Chebyshev routines and `dposv` and measures all band families in the current trial space.
- `assert_dirac_parity`. `rg -n 'coefficient form|A0.*A1|linearized_ricci' src/qnm tests/qnm` found assembled frequency-coefficient reconstruction in `tests/qnm/test_qnm_block_sweep.f90:117-134`. The new assertion checks the forbidden parity blocks at $\lambda=-1,0,1,2$ for every unit coefficient jet of the five fields and a displacement source, at the node nearest $r/r_e=0.5$ on Gauss ray 4 of the 0.998 model. It calls the production jet and projector bodies before the frequency divisions.

## Reproduction

Release and `tests/CI/para_panel.f90`, in isolated new and `1e13ffd` baseline builds, each built with `-j 2`. The maximal run used `cb1432e` and the radial-momentum run used `fb2f1bf`. The selected runs held `/tmp/GRASS-suite.lock.d` and used single-threaded BLAS. `neutral_polytrope_table` and `create_output_dirs` provided the fixtures. SLy_SRq table SHA-256 `7b3478128ac365f4792a64cb7f9e7147c3cf6daeadaf6baf1f7e65fc2b93df48`.

```sh
cmake -S . -B build-test/dirac-stage1 -DCMAKE_BUILD_TYPE=Release \
  -DGRASS_PARAMETER_PANEL="$PWD/tests/CI/para_panel.f90"
cmake --build build-test/dirac-stage1 -j 2 --target test_dirac_qnm neutral_polytrope_table
ctest --test-dir build-test/dirac-stage1 -R '^(neutral_polytrope_table|create_output_dirs)$'
/usr/bin/time -l build-test/dirac-stage1/tests/test_dirac_qnm tests/qnm/dirac_qnm_spectrum.nml spectrum
/usr/bin/time -l build-test/dirac-stage1/tests/test_dirac_qnm tests/qnm/dirac_qnm_sly.nml spectrum
```

The MDIV 41 equilibria have 401 radial nodes and 8 perturbation rays, $e_c=2\times10^{15}$ g/cm³, and trials `(8,2)`. Each rotating background starts from the same converged spherical state. The N1 continuity number is the relative error in the quadratic intercept of $\operatorname{Re}\omega_F^2$ at $1-\mathrm{axis}=0$. The slope is the least-squares log–log slope through the first three spinning models.

[M] In the first parity run `DIRAC_PARITY` was `9.7614901042319957e-04`. At axis 0.998 the unit cylindrical radial-shift value gave a Hamiltonian contribution `2.4403725260579989e-04` at $\lambda=1$, unchanged with matter removed, four times as large at $\lambda=2$, and zero at $\lambda=0$. The spatial inverse assignment was overwriting the azimuthal normal terms of the Hamiltonian projector and its variation. Adding the spatial inverse terms on the five-field path corrects the projection.

## Measurements

[M] `maximal` imposes the unprojected maximal-slicing row. Its N1 slope of `0.020944934941498985` triggered the §9 fallback. `radial_momentum` is the one fallback run, imposing $\langle R_K\rangle+R_r-\langle R_r\rangle$ at each interior node, where $R_r$ is divided by $\lambda$ and brackets denote the Gauss mean. The outer maximal row is retained. The same mean projector applies to the matter source.

| Check | Bar | Maximal | Radial momentum |
|---|---:|---:|---:|
| [M] T1, SLy F–H3 max relative gap | ≤1e-12 | 1.853e-13 pass | 1.995e-13 pass |
| [M] T1, N1 F/H1 max relative gap | ≤1e-12 | 5.334e-13 pass | 5.691e-13 pass |
| [M] T1, N1 F² intercept error | ≤1e-6 | 4.613803e-6 fail | 4.610251e-6 fail |
| [M] W1, max scaled parity defect | ≤64ε | 7.105427e-15 pass | 7.105427e-15 pass |
| [M] Largest metric block residual | ≤1e-10 | 1.109e-12 pass | 7.351e-13 pass |
| [M] F radial-momentum residual slope | 1.8–2.2 | 0.020945 fail | 0.001178 fail |

[M] Both N1 commands exited 1 (`26 passed, 2 failed`) on `quadratic zero-spin intercept agrees` and `F radial momentum residual scales quadratically`. Both SLy commands exited 0 (`18 passed, 0 failed`). The fallback's spherical F radial-momentum RMS is `3.7332690766548216e-06` for N1 and `7.6727873362022692e-06` for SLy. The N1 value is comparable to each measured rotating ladder residual. These data establish a finite zero-spin residual on the sampled background. They leave the source of that residual and of the intercept error unresolved.

[M] The band is $\operatorname{Re}\omega\ge0.3$ in code units up to the exclusive upper edge of 15000 Hz. The TSV preserves all 188 band rows, root indices sorted by $\omega^2$, trial Gram fractions, momentum RMS, metric block residual and solve wall. All band roots have zero imaginary part in both runs. The N1 summary below gives the continued F in code units and the number of band roots in each closure. [Band measurements](qnm_rotating_dirac_stage1.tsv)

| Axis | Ω_e | Roots in each | F maximal | F radial momentum | F RMS maximal / fallback | Wall maximal / fallback (s) |
|---|---:|---:|---:|---:|---:|---:|
| [M] 0.998 | 0.07712674 | 18 | 0.724061693 | 0.724061686 | 4.8171e-6 / 3.6505e-6 | 1.673 / 1.701 |
| [M] 0.995 | 0.12182070 | 18 | 0.722166330 | 0.722166324 | 4.8629e-6 / 3.6515e-6 | 1.678 / 1.699 |
| [M] 0.990 | 0.17197507 | 18 | 0.719017996 | 0.719018021 | 4.8988e-6 / 3.6540e-6 | 1.663 / 1.696 |
| [M] 0.800 | 0.73830408 | 40 | 0.601516269 | 0.601526728 | 7.8553e-5 / 1.3277e-5 | 1.657 / 1.686 |

[M] The band has one tracked F per axis and closure. Its kinetic Gram fractions `(l=0,l=2,l=4)` at axis 0.80 are `(0.973373,0.100064,0.023179)` for maximal and `(0.973394,0.100036,0.023167)` for radial momentum. The minimum consecutive F overlap is 0.98655 (maximal) and 0.98656 (radial momentum), each at axis 0.80. N1/SLy process walls were 18.00/2.58 s (maximal) and 19.86/4.32 s (radial momentum). The latter measured spherical momentum as well. Peak RSS was 308,838,400 bytes across both measurements and 487,948,288 bytes for the measured rebuild. Per-process swaps were zero and the host swapout counter was 164360 before and after each measurement.

## Sentinel comparisons

[M] At `fb2f1bf`, all 16 baseline/current pairs exited 0. `cmp -s` used `Cont/properties.dat` for the two `test_quasiradial_block` rows and stdout for the other tests, removing only timing fields and the Dirac assertion count. The 14 byte-identical pairs were both quasi-radial block rows, all three landed Dirac modes, `test_m0_rotating_qnm`, `test_displacement_qnm`, `test_displacement_survey_loewner`, `test_potential_qnm`, both IL surveys, `test_qnm_sampled_roots`, `test_qnm_tensor_grid`, and `test_qnm_block_sweep`.

[M] `test_qnm_band_survey` and `test_potential_qnm_rotating` passed their existing tolerances, but missed the stricter bitwise requirement. The displacement H2 imaginary component changed from `-3.61890677076559e-06` to `-3.61890677132636e-06`. The rotating IL imaginary component changed from `3.4345858779650e-04` to `3.4345858779793e-04`. Some residual diagnostics also differed. The first comparison kept the test namelists, equations and tolerances fixed. The suite used 1,428,324,352 bytes peak RSS, with host swapouts `164360 → 164360`.

[M] With the band-survey background fixed, `cmp operator-old.bin operator-current.bin` exited 0 on Gram, partition and coefficient terms for the first five and every fifth displacement block. Both files had SHA-256 `7b8f4ed12d798be3fc4fdfaf4adaec383f19630a1deea40196ddd04d8bf567a6`. At fixed frequency the displacement Gram and F pencil were also byte-identical. At the H1 and H2 anchors, each projected pencil had five differing double-precision components, with maxima `3.4694469519536142e-18` and `1.7347234759768071e-17`. The rotating IL Gram, pencil and local eigenvalue were byte-identical at the old root, and repeating the original binary reproduced its printed root and residuals exactly.

[M] A scratch build restored the original ten-by-ten local stencil stride in `assemble_qnm_metric_band`. `cmp pencil-displacement-old.bin stride-pencil.bin` still reported the first differing byte at offset 2097. The rotating IL run still printed `3.4345858779793e-04` and the same changed residuals. This rules out that local storage change as a sufficient cause or remedy. The instrumented projected-pencil probe peaked at 567,181,312 bytes and the host swapout counter stayed at 164360 throughout both probes.

## Compatibility fix

[M] Scratch rollback of `jet_matmul` visibility, `assemble_qnm_metric_band`, `qnm_unknown_index`, `qnm_radial_blocks`, `real_generalized_eigenpairs`, and the later angular projection, one at a time with current caller signatures, left the same displacement pencil mismatch at byte 2097 and the same IL numerical differences. Restoring the `powers(2,10)` declaration alone at the caller boundary of `qnm_unknown_index` and recompiling its callers restored both full numerical logs and the displacement anchor pencils byte-for-byte. The caller objects were built from unchanged sources. The assumed-shape argument added in `49184fc` changed their generated arithmetic, including inlining of the displacement projection. The exact first differing floating-point instruction was not isolated.

The explicit ten-field `qnm_unknown_index` interface delegates to the common variable-field body `qnm_field_unknown_index`. `rg -n 'qnm_unknown_index|index.*(powers|radial|coefficient)' src/qnm tests/qnm` found `qnm_unknown_index` in `qnm_tensor_grid_mod.f90:232` at `fb2f1bf`; its former body serves the new entry point and the wrapper, with one index calculation. The five-field Dirac route and shared assembly call that body directly.

[M] The normal Release rebuild made all 16 original/current comparisons byte-identical after removing timing fields. All test exits were 0. In particular the H2 and IL imaginary components returned to `-3.61890677076559e-06` and `3.4345858779650e-04` respectively. Peak RSS was 1,428,226,048 bytes and host swapouts stayed at 164360.

After the maximal and fallback continuity and slope misses and the two sentinel differences, the owner reopened the lane for repair and resolution tests. Production dispatch, Stage II, flux, classification, the other lane's files and the full label suite were outside scope. The `(8,1)` trials were never triggered. The dispatcher's W1–W4 and W10 identity results supplied the symbolic checks.

## Near-spherical jump

[M] At axis 0.9999 the first driver run entered the parity check after setup refusal and faulted at the grid-radius load (`test_dirac_qnm.f90:295` after the guard). `update_angular_velocity` sets $\Omega_e=0$ when $1-\mathrm{axis}<10^{-3}$ (`spin_updates_mod.f90:99,107–109`). The setup rejects that spin-axis pair (`displacement_qnm_mod.f90:218`). The driver now checks status before reading the grid and reports both refused setups. The normal run exited 1 with two `DIRAC_SETUP ... status 1` lines. At 0.9999 the normal equilibrium gave $M=1.624276477490\,M_\odot$, isotropic $R_e=9.413864855030$ km, $\Omega_e=0$ and 37 iterations. The 0.9995 equilibrium likewise had $\Omega_e=0$, with 40 iterations. Neither has an admitted F root.

[M] A scratch equilibrium build replaced only `< TOLERANCE_SPHERICAL` by `< epsilon(r_ratio)` in `spin_updates_mod.f90:107`, matching the existing alpha branch criterion in `rotation_solver_mod.f90:106`. It used the same $10^{-12}$ equilibrium convergence tolerance and the radial-momentum closure. Axis-1 equilibrium and mode values matched the normal binary. Columns below give isotropic $R_e$ and the full-spin momentum residual.

| Axis | $M/M_\odot$ | $R_e$ (km) | $\Omega_e$ | Iterations | $\omega_F$ | Momentum RMS |
|---|---:|---:|---:|---:|---:|---:|
| [M] 1 | 1.624276552110 | 9.412930283924 | 0 | 37 | 0.725326223502 | 3.733269077e-6 |
| [M] 0.9999 | 1.624334742452 | 9.413325834352 | 0.017251627 | 45 | 0.725264258347 | 3.648773885e-6 |
| [M] 0.9995 | 1.624564623201 | 9.414915127037 | 0.038581410 | 42 | 0.725010968083 | 3.649165207e-6 |

[M] From 0.9995 to 0.9999 the frequency change relative to axis 1 shrank by a factor 5.09. The RMS gap remained $8.41\times10^{-8}$ to $8.45\times10^{-8}$. The two-point linear intercept in $1-\mathrm{axis}$ gives a signed relative $F^2$ gap $+3.70\times10^{-6}$ and RMS $3.648676\times10^{-6}$. The persistent RMS offset supports a difference at the exactly spherical equilibrium branch, which imposes $2\alpha=\gamma-\rho$ while the rotating branch integrates $\alpha$. The run does not isolate that alpha update as the cause. The scratch jump test exited 0 (`19 passed, 0 failed`), used 308,625,408 bytes peak RSS and produced zero swapouts.

## Background refinement at 401 perturbation nodes

The driver expands the equilibrium grid as `refinement*(SDIV-1)+1`, as in `src/main.f90`, and passes the original `SDIV` to the perturbation setup. The new series use the radial-momentum closure. The matched cost of measuring both closures was not established below twice the cost of one closure. The TSV adds the tracked F and equilibrium properties per axis. [M] With the changed driver, `strict`, `loose` and `unstable` again matched the original output with the assertion count removed (14, 6 and 6 passed). Refinement inputs `0` and `2147483647` were refused before allocation. Reproduce with a namelist from `dirac_qnm_spectrum.nml` and the same Release driver.

```sh
sed -E -e "s/SDIV=401/SDIV=$nodes, background_refinement=$factor/" \
  -e "s/axis_ladder=.*/axis_ladder=$axes/" tests/qnm/dirac_qnm_spectrum.nml > /tmp/dirac-convergence.nml
/usr/bin/time -l build-test/dirac-stage1/tests/test_dirac_qnm /tmp/dirac-convergence.nml spectrum
```

Use `axes='0.998,0.995,0.990'` for the refinement runs and `axes='0.9999,0.9995'` for the jump. For the scratch jump, rebuild only `spin_updates_mod` with the branch criterion given above and relink the same test. The driver generates axis 1 before the supplied rotating axes.

| Refinement | Equilibrium nodes | Relative F² intercept error | RMS axis 1 | RMS 0.998 | RMS 0.995 | RMS 0.990 | Log slope |
|---|---:|---:|---:|---:|---:|---:|---:|
| [M] 1 | 401 | 4.610251e-6 | 3.733269e-6 | 3.650467e-6 | 3.651533e-6 | 3.654004e-6 | +0.001178 |
| [M] 2 | 801 | 7.132952e-6 | 2.802088e-6 | 7.108944e-6 | 7.126863e-6 | 7.156999e-6 | +0.008239 |
| [M] 4 | 1601 | 2.620743e-6 | 3.510122e-7 | 1.001747e-6 | 1.002320e-6 | 9.869391e-7 | −0.017494 |

[M] The intercept error grew 1.55× then fell 2.72×, missing the prescribed 3× decreases. The dispatcher obtained original F² intercepts `0.526100558` and `0.526100451` with $1-\mathrm{axis}$ and $\Omega_e^2$, a difference of about $2.0\times10^{-7}$ relative. The refinement-4 slope missed [1.8, 2.2]. Spherical RMS decreased 1.33× then 7.98×. The refinement-4 rotating RMS was 2.81–2.86× spherical, outside the factor-of-two condition. Both refinements passed the block residual bar (maxima `7.311e-13`, `7.261e-13`) and parity check (`1.421e-14` at `64ε`, `3.553e-15`). The spherical F single-/five-field gap rose from `5.995e-14` to `4.571e-12`, above `1e-12` at refinement 4. H1 passed at both. Process walls were 16.62 s and 17.53 s with peak RSS 324,763,648 bytes and zero swapouts.

## Perturbation-grid diagnostic at refinement 4

| Perturbation / equilibrium nodes | Relative F² intercept error | RMS axis 1 | RMS 0.998 | RMS 0.995 | RMS 0.990 | Log slope |
|---|---:|---:|---:|---:|---:|---:|
| [M] 201 / 801 | 6.344518e-6 | 1.860743e-6 | 6.461140e-6 | 6.484332e-6 | 6.527912e-6 | +0.012544 |
| [M] 401 / 1601 | 2.620743e-6 | 3.510122e-7 | 1.001747e-6 | 1.002320e-6 | 9.869391e-7 | −0.017494 |
| [M] 801 / 3201 | 1.383637e-5 | 7.793222e-8 | 8.026728e-6 | 7.889147e-6 | 7.602826e-6 | −0.065942 |

[M] The spherical RMS fell 5.30× then 4.50×. The rotating RMS fell to the 401-node point and rose 7.70–8.01× at 801 nodes. At fixed factor 4 both grids change, so this comparison leaves a pure perturbation-resolution scaling unresolved. Both additional runs passed parity and the block residual bar (maxima `2.246e-13` and `2.192e-12`). The 201-node spherical F gap was `1.668e-13` and the 801-node gap was `1.054e-11`. H1 passed throughout. Process walls were 8.95 and 38.20 s. Peak RSS was 654,458,880 bytes and host swapouts stayed at 164360.

## Default equilibrium stopping tolerance

The prior spectrum driver set `FIX2='neutral'` and already used `neutral_equilibrium_tol=1e-12` with a relative field-change check (`rotation_solver_mod.f90:48–50,125–129`). The matched scratch comparison set `FIX2='chi_goal'` in the driver to select the default relative radius-change criterion, and retained the exact-sphere `spin_updates_mod` change above in both binaries. The scratch driver timed each `rotation_solver` call, interpolated fields at the surface pole with the equilibrium's `interp` and compactified pole coordinate, and fit F² on the last three of `axis_ladder=0.9999,0.9995,0.998,0.995,0.990`. It checked finite final `dif` against the tolerance used by that binary. Same Release flags, refinement 1 and R1 closure. The only tight-versus-loose source diff was at `src/theory/rotation_solver_mod.f90:49`.

```diff
-  convergence_tol=1.e-7_wp
+  convergence_tol=1e-11_wp
```

[M] All six equilibria converged at each tolerance. `DIRAC_CONTINUITY` gave relative intercept errors `3.8668076865e-5` and `4.4880873926e-6` (F² intercepts `0.526081126330` and `0.526100491674`). Equilibrium walls summed over the six calls were 0.140725 s and 0.228931 s, including 0.023092 s and 0.046914 s at axis 1. The processes took 22.66 s and 23.29 s with 308,903,936 bytes maximum RSS and zero swapouts. Iterations, $M$, $R_e$, F, RMS, fields, final radius change and per-model walls are in `equilibrium_tolerance` rows of the TSV.

[M] Define the jump as the signed two-point intercept from 0.9999 and 0.9995 minus the axis-1 value. At `1e-7` it was $\Delta M=-6.009\times10^{-6}\,M_\odot$, $\Delta R_e=-1.184\times10^{-5}$ km, $\Delta F=-9.350\times10^{-7}$ and $\Delta\mathrm{RMS}=-1.052\times10^{-6}$. At `1e-11` the jumps were $+7.201\times10^{-7}\,M_\odot$, $-1.773\times10^{-6}$ km, $+1.357\times10^{-6}$ and $-8.460\times10^{-8}$. Tight jumps in $(\rho,\gamma,\alpha)$ were $(-2.973\times10^{-7},-1.030\times10^{-8},+1.435\times10^{-7})$ at the centre and $(-2.937\times10^{-7},-1.393\times10^{-8},+1.399\times10^{-7})$ at the pole. The TSV also retains `omg`, whose leading spin dependence is proportional to $\sqrt{1-\mathrm{axis}}$.

[M] The slow-ladder slopes were 0.16013 and 0.00344. The block residual stayed below `7.44e-13`. The tight scratch parity probe at 0.9999 measured `2.842e-14` against `64ε`. That is a different probe point from the registered 0.998 test. The registered refinement-1 spherical F gap remains `5.691e-13`; the refinement-4 gap `4.571e-12` is a resolution diagnostic.

The tighter default stopping tolerance reduced the RMS jump but left a relative F jump of $+1.871\times10^{-6}$ and missed the $10^{-6}$ continuity bar. The same-order defect in the earlier neutral-mode run and the tight default run leaves the spherical equilibrium path as the next candidate. R1 remains the landing candidate. The scratch changes stayed out of tracked code.

## Fast ladder at the default tolerance

[M] The default-radius scratch driver ran once with `strict_tolerance=1e-7`, refinement 1 and `axis_ladder=0.95,0.90,0.85,0.80`, linking the production spin cutoff. At axes 0.95/0.90/0.85/0.80, $\Omega_e$ was 0.382456/0.536196/0.649158/0.738302 and F momentum RMS in units of $10^{-6}$ was 4.9465/8.5355/10.7435/13.2265. The consecutive log slopes $\log(\mathrm{RMS}_2/\mathrm{RMS}_1)/\log(\Omega_{e,2}/\Omega_{e,1})$ were **1.61458** and **1.20346**, both below [1.8, 2.2]. At 0.80, F was 0.601535415. The block residual peaked at `7.205e-13`. The process wall was 20.03 s (0.154391 s in equilibrium), peak RSS 308,772,864 bytes with no swapouts. The driver exited 1 on its existing slow-ladder intercept and three-point slope assertions. The requested verdict uses the two pairwise slopes above.

## Jump under background refinement

[M] The default-radius scratch driver linked the exact-sphere cutoff for `axis_ladder=0.9999,0.9995`, keeping 401 perturbation nodes. Refinement 1 reuses the matched `1e-7` points above. At refinements 1/2/4, the two-point extrapolated jumps were $\Delta M=(-6.009,-6.599,-6.748)\times10^{-6}\,M_\odot$, $\Delta R_e=(-11.84,-10.77,-10.50)\times10^{-6}$ km and $\Delta F=(-0.935,-46.48,-167.71)\times10^{-6}$. The near-constant $M$ and $R_e$ offsets are consistent with an exact-sphericity equilibrium path. The F offset grew ~179× and shows neither a fourfold decrease nor a constant jump, so the source of its refinement dependence remains unresolved at the default tolerance. The production cutoff is `src/theory/spin_updates_mod.f90:99,107–109` ($|r_\mathrm{ratio}-1|<10^{-3}$ sets $\Omega_e=0$). The two new runs each passed 19 assertions and took 12.11/12.73 s, peak RSS 324,747,264 bytes and zero swapouts.

## Landing (2026-11-22, owner: "Land stage I")

The R1 closure lands with two bars missed: zero-spin continuity (F² intercept) and the radial-momentum slope. Neither assertion or bar was edited. `dirac_qnm_spectrum.nml` still evaluates both and exits 1. CTest `test_dirac_qnm_spectrum` uses `dirac_qnm_five_field.nml` (axes 0.998 and 0.80), which runs every other assertion of that case and, having two spinning models, does not evaluate the two missed bars. The axis-1 jump candidate is the branch at `src/theory/rotation_solver_mod.f90:106` (imposed rigid rotation at exact sphericity, integrated alpha otherwise), untested.
[M] Harvest onto dev e775996 (IL surface package, Non-radial block): the assumed-shape `powers` and added optional arguments of `qnm_radial_blocks` and `assemble_qnm_metric_band` changed the machine code of the untouched caller `potential_qnm_mod`, moving the IL Loewner surveys in their last digits. Fixed-shape wrappers over `qnm_field_radial_blocks` and `assemble_qnm_field_band` restore identical caller code and, over 24 reach rows, 30 of 31 compared outputs bitwise (timings aside); the one difference is the Dirac assertion count, 16 to 14, from the two retired refusals.
