# Centre-row residuals on spherical backgrounds

2026-11-21. Scratch worktree at dispatch `6d15c70`. Native centre rows miss the interior order comparison. The candidate fails to establish fourth order, so the Lorenz ladder stays gated.

Both backgrounds use uniform GR, axis 1, equilibrium tolerance $10^{-12}$, $e_c=2\times10^{15}\,\mathrm{g\,cm^{-3}}$, MDIV 41 and eight perturbation rays. Each 3201 donor fixes radius and mass across all receivers. The N1 donor is the exact existing error-split snapshot. [M] SLy_SRq 3201 equilibrium converged with `dif=5.928046378760893e-13` using the same EOS table (MD5 `ce6cc60a31ca995b20888d2f55ba76ce`). [Donor procedure](background_error_split.md#L5-L14)

## T1. Manufactured metric rows

At $m=0$ with positive reflection parity, one physical helicity coefficient at a time is $C_k=y^\ell(1+64y^2)^{-2}P_\ell^q(\mu)/\max_j |P_\ell^q(\mu_j)|$ with $y=r/r_e$, $\ell=q+p+2a$ and $a=0,\ldots,7$. This spans all 80 component/mode inputs. The unknown is $u=C/\chi$ with $\lambda=i(1.4052383153480703-2.6573730147280124\times10^{-6}i)$. The optional displacement matter block is algebraic in the same input value at matched nodes, so it cancels in the truncation difference. [Matter block](../../src/qnm/quasiradial/displacement_qnm_mod.f90#L351-L381)

The coarse and fine assembled rows use identical background jets at each comparison point. The 3201 reference indices are $1+(i-1)(16,8,4)$ for 201/401/801. Node 1 uses the exact homogeneous centre condition and has only three rows. Only matrices covering the required native stencil supports were allocated. All shared radii, rays, value jets and analytic reference rows agreed exactly. Analytic radial jets use the same angular matrices and the same pointwise row coefficients. Wolfram returned `CENTRE_MANUFACTURED_JETS {True, True, True, True}`. [M] An independent associated-Legendre derivative check on all 80 probes gave scaled angular jet errors of `5.240e-15` and `2.209e-14` for first and second derivatives.

The table gives the maximum of $|A_hu-A_{3201}u|$ over all output rows and inputs at each node in code units. The TSV gives maxima and order by output component and maxima by input harmonic. The uncertainty envelope adds $|A_{3201}u-A_{\rm analytic}u|$ and $16\epsilon$ times the summed magnitudes of the two matrix products. The latter is a roundoff indicator. Slopes are $\log_2(E_h/E_{h/2})$. The maximizing input or row can change between grids.

| EOS | Node | [M] 201 / 401 / 801 | [M] Orders |
|---|---:|---|---|
| N1_K100 | 1 | 7.986e-5 / 2.140e-6 / 5.605e-8 | 5.22 / 5.25 |
| | 2 | 6.110e-4 / 6.156e-5 / 2.900e-6 | 3.31 / 4.41 |
| | 3 | 1.651e-4 / 1.049e-5 / 4.075e-7 | 3.98 / 4.69 |
| | 4 | 7.894e-4 / 1.063e-5 / 8.555e-7 | 6.21 / 3.64 |
| | 5 | 9.996e-4 / 4.962e-6 / 5.581e-7 | 7.65 / 3.15 |
| | 6 | 9.649e-4 / 8.618e-6 / 3.099e-7 | 6.81 / 4.80 |
| | 7 | 7.917e-4 / 1.261e-5 / 1.842e-7 | 5.97 / 6.10 |
| SLy_SRq | 1 | 1.036e-4 / 2.792e-6 / 7.327e-8 | 5.21 / 5.25 |
| | 2 | 7.551e-4 / 7.589e-5 / 3.563e-6 | 3.31 / 4.41 |
| | 3 | 2.034e-4 / 1.296e-5 / 5.061e-7 | 3.97 / 4.68 |
| | 4 | 9.742e-4 / 1.303e-5 / 1.086e-6 | 6.22 / 3.58 |
| | 5 | 1.235e-3 / 6.131e-6 / 6.899e-7 | 7.65 / 3.15 |
| | 6 | 1.192e-3 / 1.062e-5 / 3.667e-7 | 6.81 / 4.86 |
| | 7 | 9.777e-4 / 1.557e-5 / 2.248e-7 | 5.97 / 6.11 |

[M] The 401 node-2/node-4 ratios are 5.79 and 5.83 and the node-3 ratios are 0.99 and 0.99. The 201→401 order intervals for both EOSs are 3.28–3.34 at node 2, 3.86–4.08 at node 3 and 6.12–6.32 at node 4. That pair fails the order condition and leaves the proposed mechanism viable. The 401→801 intervals overlap the interior interval. T1 establishes slower manufactured truncation at nodes 2 and 3 over the resolved pair. Its relationship to the earlier first-order Lorenz peak remains unverified.

## T2. Background jets

Native coarse-grid jets and native 3201 jets use the same donor field values. The table gives the maximum over four fields and eight rays of the first and second physical radial derivative differences. The TSV also gives each of the other four jet channels and both jet magnitudes. The channel order is value, $r$, $\theta$, $rr$, $r\theta$, $\theta\theta$, and the field order is `gama,rho,alpha,ww`.

| EOS | Node | [M] $r$, 201 / 401 / 801 | [M] $rr$, 201 / 401 / 801 |
|---|---:|---|---|
| N1_K100 | 1 | 2.488e-2 / 2.483e-2 / 2.464e-2 | 1.031e3 / 1.031e3 / 1.029e3 |
| | 2 | 4.234e-6 / 9.647e-6 / 5.228e-4 | 1.495e-2 / 7.616e-2 / 9.841 |
| | 3 | 8.385e-7 / 1.689e-6 / 6.799e-6 | 1.393e-3 / 5.988e-3 / 5.043e-2 |
| SLy_SRq | 1 | 3.415e-2 / 3.423e-2 / 3.418e-2 | 1.850e3 / 1.851e3 / 1.850e3 |
| | 2 | 8.390e-6 / 1.679e-5 / 6.513e-4 | 3.877e-2 / 1.557e-1 / 1.590e1 |
| | 3 | 1.662e-6 / 3.347e-6 / 6.644e-6 | 3.622e-3 / 1.469e-2 / 5.838e-2 |

[M] On the spherical donors the native 3201 `rho` centre derivative magnitudes are $2.4905\times10^{-2}$ and $3.4004\times10^{-2}$, where evenness prescribes zero. T2 measures disagreement with the sampled fine-grid jets, whose centre accuracy is unverified.

## Shared code and reproduction

- Lorenz tensor rows and jets `qnm_tensor_grid_mod.f90:40,341–352,366–390` reached by `displacement_qnm_mod.f90:223,331,774`. IL shares those rows and jets at `potential_qnm_mod.f90:505,746,1375`. Its frequency derivative also uses the centre phase term at lines 1398–1403.
- Stationary neutral and static tide share the radial and background jets via `stationary_f_mode_mod.f90:111,470`, with their own metric assembly at lines 167 and 504. Axisymmetric neutral also prepares the shared jets at `axisymmetric_neutral_mod.f90:158–161`. The common matrices and jets are in `perturbation_grid_mod.f90:359–389`.

Reusable scratch evidence and commands live in `/private/tmp/grass-centre-rows.dUXUOCMV`. From there run `bash locked-run.sh centre-native-build bash build-native.sh`, then `bash locked-run.sh centre-native-n1 ./measure_native n1 /private/tmp/grass-error-split.rBvpNg/snapshots/n1-3201.bin` and `bash locked-run.sh centre-native-sly ./measure_native sly sly-3201.bin`. `node reduce.mjs native` builds the TSV from the two logs. [M] Both runs had `HOST_SWAPOUT_DELTA 0`, with peak RSS 198.2 MiB each. The profiles cover only the tensor metric operator. [M] The wrong-size 1601 donor was refused with exit 1 and `ERROR STOP snapshot grid dimensions`.

No project functions added. Scratch `measure_rows` adapts `window_residual` (`tests/qnm/test_qnm_tensor_grid.f90:239`) to a frozen-donor, mode-by-mode comparison. The assembly and product use `assemble_qnm_metric_band` and `subtract_block_product`. Reuse search `rg -n 'plgndr|angular_derivative_matrices|field_jets|barycentric_diff_matrices|window_residual|subtract_block_product' src tests/qnm`.

## Candidate mode-space rows

The scratch candidate uses all seven radii in block 1 for the monopole and six positive radii for each higher mode. In each mode the interpolant acts on the quotient by the leading radial power in the squared radius scaled to the block. First and second derivatives act on the physical field with the existing outgoing-phase transform. The centre row ties the retained monopole value to its even extrapolate. T2 uses the same projected derivatives without phase. The angular inverse and all supported polynomial moments passed assertions. Wolfram returned `CENTRE_MODE_SPACE_JETS {True, True, True, True}`. [M] The assembled T1 summaries and individual samples at nodes 4–7 matched the native logs byte for byte.

| EOS | Node | [M] Candidate T1 at 201 / 401 / 801 | [M] Apparent slopes |
|---|---:|---|---|
| N1_K100 | 1 | 7.998e-9 / 3.891e-12 / 1.619e-13 | 11.01 / 4.59 |
| | 2 | 1.078e-7 / 2.582e-8 / 5.709e-8 | 2.06 / −1.14 |
| | 3 | 9.938e-7 / 5.322e-6 / 1.378e-5 | −2.42 / −1.37 |
| SLy_SRq | 1 | 1.047e-8 / 5.055e-12 / 3.804e-13 | 11.02 / 3.73 |
| | 2 | 1.358e-7 / 3.221e-8 / 6.377e-8 | 2.08 / −0.99 |
| | 3 | 1.277e-6 / 8.059e-6 / 2.704e-5 | −2.66 / −1.75 |

[M] Node 2 clears the 401 magnitude bar with upper-envelope to lower-interior ratios of 0.098 and 0.099. Node 3 has raw ratios 0.50 and 0.62, with corresponding envelope ratios 20.35 and 21.09. The node-3 magnitude bar is unresolved. Both EOSs and both grid pairs lack a resolved fourth-order rate at nodes 2 and 3, so the candidate does not clear T1 and the fixed-mode Lorenz ladder was not run.

[M] At node 3 on 801, the error against the centred fine row is 1.38e-5 and 2.70e-5. On those same rows the fine-reference error against analytic jets is 6.48e-9 and 5.56e-9. The assembled candidate terms give roundoff indicators of 6.78e-4 and 9.81e-4. The candidate map weights inner-shell contributions by powers of the radius ratio. The largest such factor at node 3 is approximately 6.7e4. These measurements locate the limiting arithmetic on the candidate side. Reopen when an alternative preserves regular exactness with sufficiently small term magnitudes to resolve the order bar. At the measured 401 residuals, fourth order would require the 801 residuals to be at most 3.33e-7 and 5.04e-7.

| EOS | Node | [M] Candidate T2 radial first derivative, 201 / 401 / 801 | [M] Radial second derivative |
|---|---:|---|---|
| N1_K100 | 1 | 2.490e-2 / 2.490e-2 / 2.490e-2 | 1.031e3 / 1.031e3 / 1.032e3 |
| | 2 | 3.039e-5 / 6.026e-5 / 6.247e-4 | 3.122e-2 / 1.265e-1 / 1.014e1 |
| | 3 | 2.492e-5 / 4.883e-5 / 9.633e-5 | 6.412e-3 / 2.285e-2 / 8.592e-2 |
| SLy_SRq | 1 | 3.400e-2 / 3.400e-2 / 3.400e-2 | 1.850e3 / 1.850e3 / 1.849e3 |
| | 2 | 6.600e-5 / 1.194e-4 / 5.720e-4 | 8.095e-2 / 3.281e-1 / 1.568e1 |
| | 3 | 5.608e-5 / 9.677e-5 / 1.909e-4 | 2.035e-2 / 6.835e-2 / 2.247e-1 |

[M] All 24 candidate first radial background derivatives at the origin were zero. For the other monitored jet channels see the TSV. The candidate enforces spherical centre parity on the jets, and the comparison remains limited by the native 3201 centre jet discrepancy. T2 alone leaves the cause of the fixed-mode Lorenz peak open.

From the scratch path above run `node instrument.mjs <dispatch-worktree>/src/qnm/qnm_tensor_grid_mod.f90`, then `bash locked-run.sh centre-candidate-build bash build-candidate.sh`. The matching `centre-candidate-n1` and `centre-candidate-sly` commands reuse the native donor arguments with `./measure_candidate`. `node reduce.mjs native candidate` reproduces the TSV. [M] Candidate peak RSS 198.2 MiB and `HOST_SWAPOUT_DELTA 0` on both EOSs.

Scratch functions added in this step are `regular_radial_weights` (nearest `barycentric_diff_matrices`, `spectral_hub_mod.f90:188`, with power-weighting and chain rule added), `regular_maps` (nearest `angular_derivative_matrices`, `perturbation_grid_mod.f90:395`, which differentiates but does not project and apply mode-specific radial weights), and `regular_background_jets` (nearest `field_jets`, `perturbation_grid_mod.f90:754`, whose radial stencil is ray-diagonal). Search `rg -n 'plgndr|barycentric_(weights|diff_matrices)|angular_derivative_matrices|field_jets|dgesv' src`. The angular check calls existing functions from a scratch program.
