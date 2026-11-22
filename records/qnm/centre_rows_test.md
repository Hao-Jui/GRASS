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

## Centre-only equilibrium check, 2026-11-21

### C1. Green rows

The scratch overlay applies the archived power-weight treatment on six panels ending at node 7, the reach of the one-sided stencil. The first seven outputs splice those panels to the existing Gill–Miller quadrature restricted to the exterior interval. The native split supplies all later outputs. The archived forward cubic stencil on the sixth panel reads through node 9. The same cardinal quadrature uses the native Bessel kernels on the massive scalar route. Source derivatives and reconstruction are native in C1.

| Gaussian SDIV | [M] Max abs. error, nodes 1–7, native → product | [M] Node 1, native → product | [M] Identical exterior samples |
|---:|---:|---:|---:|
| 65 | 3.20e-5 → 1.06e-10 | 1.41e-11 → 1.06e-10 | 348 |
| 129 | 7.90e-6 → 2.65e-12 | 5.65e-14 → 2.65e-12 | 732 |
| 257 | 1.96e-6 → 4.50e-14 | 1.67e-16 → 4.50e-14 | 1,500 |
| 513 | 4.88e-7 → 5.00e-16 | 2.22e-16 → 5.00e-16 | 3,036 |

[M] Gaussian errors fall at each of nodes 2–7. Node 1 misses the pointwise improvement check on all four grids. The native monopole centre is the unsplit whole-domain outer integral, which already evaluates this Gaussian accurately. All six checked kernel/mode columns are bitwise native beyond node 7, using 17-significant-digit output round-tripped to binary64. No swapouts.

Scratch `/private/tmp/grass-centre-rows.dUXUOCMV/green-centre`. Run `bash ../locked-run.sh green-centre-build ./build.sh`, `bash ../locked-run.sh green-centre-c1 ./kernel.sh`, then `ruby check-kernel.rb`. The Gaussian reference and kernel driver are from the archived product probe. TSV C1 rows contain pointwise errors and exterior sample counts.

Search `rg -n 'checked_product_panel|cumulative_green_integrals|barycentric_terms|bessel_even_tables|compute_effective_d01gaf_weights' src records/core/green_split_product.patch`. Scratch `compute_centre_product_weights` cuts the archived `compute_radial_product_weights` (patch line 288) at the seam and reuses `spin_workspace_mod.f90:142` for the exterior. `centre_product_power` uses the archived `green_product` recurrence (patch line 137) with an exterior seam value. `centre_product_bessel` extends the raw-nodal Bessel body (`spin_integration_mod.f90:362`) using the archived `checked_product_panel` (patch line 339) and `toolkit_mod.f90:641`.

### C2. Spherical backgrounds

Each sequence has MDIV 41, Legendre collocation, $e_c=2\times10^{15}$ g cm$^{-3}$ and equilibrium tolerance $10^{-12}$. Reused strict native snapshots at 401/801/1601/3201 and ran native 97. Product + parity applies the audit's reflected ghost at node 2 and sets source derivatives to zero at node 1 (`spin_integration_mod.f90:66–69`, `spin_derivatives_mod.f90:42–43`). Both variants leave the reconstruction at `spin_integration_mod.f90:390–411` in place.

| EOS | [M] Max centre abs. `rho_r`, 801 / 1601 / 3201, native | [M] Product | [M] Product + parity |
|---|---|---|---|
| N1_K100 | 1.001e-1 / 4.989e-2 / 2.490e-2 | 5.883e-4 / 2.901e-4 / 1.440e-4 | 5.881e-4 / 2.900e-4 / 1.440e-4 |
| SLy_SRq | 1.367e-1 / 6.812e-2 / 3.400e-2 | 1.332e-3 / 6.565e-4 / 3.259e-4 | 1.331e-3 / 6.564e-4 / 3.259e-4 |

[M] Both native orders are 1.005 and 1.002. Product orders are 1.020–1.021 and 1.010, nearly identical with parity. The 3201 reductions are 173× for N1 and 104× for SLy (marginal for SLy).

| EOS | [M] Native node-2 max abs. $\Delta rr$, 201 / 401 / 801 | [M] Product | [M] Product + parity |
|---|---|---|---|
| N1_K100 | 1.50e-2 / 7.62e-2 / 9.84 | 3.80e-2 / 2.15 / 1.70 | 3.81e-2 / 2.15 / 1.70 |
| SLy_SRq | 3.88e-2 / 1.56e-1 / 15.90 | 5.23e-2 / 3.26 / 5.19 | 5.23e-2 / 3.26 / 5.19 |

[M] Node-2 first-derivative errors with parity are 1.20e-5 / 1.77e-4 / 5.50e-4 for N1 and 1.41e-5 / 2.04e-4 / 8.04e-4 for SLy. The growth condition fails for (i) despite its large effect on the centre derivative. Parity (ii) changes the derivative by at most 0.011% at 3201 and leaves the jet growth. Reconstruction (iii) remains untested. The centred donor row for coarse node 2 at 801 uses donor nodes 2–8 and crosses the product seam. The TSV gives all six jet differences at nodes 1–3, with coarse/fine magnitudes for the radial rho jets in `lower/upper`.

| EOS / SDIV | [M] Native $M/M_\odot$, $R$ (km) | [M] Product $M$, $R$ | [M] Product + parity $M$, $R$ |
|---|---|---|---|
| N1 / 97 | 1.6238717813, 11.9599804282 | 1.6239881188, 11.9591386207 | 1.6239881227, 11.9591385670 |
| SLy / 97 | 1.9908943248, 10.4255933156 | 1.9910883416, 10.4252664739 | 1.9910883540, 10.4252664353 |
| N1 / 401 | 1.6242765521, 11.9640586860 | 1.6242793840, 11.9640089833 | 1.6242793840, 11.9640089821 |
| SLy / 401 | 1.9887321990, 10.4285768319 | 1.9887389046, 10.4285516252 | 1.9887389047, 10.4285516246 |

Reproduce from the C1 scratch directory with `bash ../locked-run.sh green-centre-c2 ./c2.sh` and `bash ../locked-run.sh green-centre-c2-parity ./c2-parity.sh`, then `ruby reduce-c2.rb native product parity`. T2 calls the previous `prepare_qnm_grid` / `field_jets` and exact nested restriction. Search `rg -n 'deriv_s_sub|field_jets|impose_centre_parity' src /tmp/grass-radial-audit.VCDb3zxh/measure/variant_patch.rb`. The only additional subroutine is the unchanged archive `impose_centre_parity` at line 23 of that variant script. [M] Peak process-tree RSS 98 MiB and zero swapouts.

### C3. Fixed SLy_SRq Lorenz replay

Ported the archive's A4 location pass, `scan.f90`, `checks.inc` and private-symbol access script to dispatch `33bbd16` (identical `src` and `tests` to the worktree base). The driver uses MDIV 41 and eight perturbation rays. Dropped unused imports from the replay, kept the archived 801 vector and $\omega=1.4052383153480703-2.6573730147280124\times10^{-6}i$. The fixed variant is product + parity. The refined Gauss–Legendre entry preserves the native three-argument interface around the archived quadrature body (`spectral_hub_mod.f90:55`). [M] Gaussian errors and the exterior bitwise checks reproduced after this harness correction. All 20 product/parity snapshots and their jet logs were byte-identical.

| Background | [M] Lorenz ratio, 201 / 401 / 801 | [M] Peak node | [M] Pairwise orders |
|---|---|---|---|
| Native | 1.315585e-2 / 6.520794e-3 / 3.246191e-3 | 2 / 2 / 2 | 1.013 / 1.006 |
| Product + parity | 2.689136e-3 / 1.306766e-3 / 6.331271e-4 | 8 / 8 / 8 | 1.041 / 1.045 |

[M] The peak leaves node 2 and moves to the first native row after the product interval. The ratio is 4.89–5.13× smaller. Both order pairs miss 1.8, so the perturbation bar fails. Peak RSS 1.23 GiB and zero swapouts. No reconstruction change, standalone parity ladder, product-only ladder, or frequency solve.
Run `bash ../locked-run.sh green-centre-c3-build ./build-replay.sh parity` and `./ladder.sh parity` in the scratch directory, then `ruby reduce-c3.rb native parity`. TSV ratio rows carry peak constraint, solve residual, peak ray and vector norm in the last four columns. The replay adds no solver functions. The scratch entry `gauss_legendre_refined` reuses the patch's optional-refinement implementation (line 388, same search as C1 plus `rg -n 'subroutine gauss_legendre|call gauss_legendre' src`).
