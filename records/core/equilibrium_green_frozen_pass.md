# Frozen equilibrium pass with one Green reconstruction per cell

_2026-11-25 · GRASS `d0ad26ae1387b30e6ca92e1b088db83a8d18e259` · Scratch measurement_

**NOT FUND.** B1 and B3 pass. B2 misses on both EOS tables. At 401, the limiting regions are the central bulk for rho and gama and interior knot panels for alpha. B4 passes as a report-only check.

## State and rules

Divisor-10,000 TOV maps, GR, sphere, Ω=0, LMAX=10, $s_{\rm pwr}=1$, $s_{\max}=0.999999999$, 41 Gauss–Lobatto angles. MPA1_SR uses $e_c=8.6622797046284025\times10^{14}$ g/cm³ and $H_c=0.28463780163929542$. SLy_SR uses $e_c=10^{15}$ g/cm³, $H_c=0.24537068927042213$, and $M=1.41084\,M_\odot$ in GRASS units. [D1/D2](../qnm/m0_fixed_point.md#d1--tov-surface-cutoff) · [TOV logs](../../build-test/green_pass/logs/)

Only the rho monopole and gama $n=1$ change. Alpha uses $(\mathrm{gama}-\mathrm{rho})/2$. The centred cubic retains $r^2$ in the kernel in wet and centre cells. In wholly dry cells selected by the unclamped first integral it reconstructs the bounded, non-matter source sampled by the native rule, with $dr/r$ moments. A dry-cell stencil can sample the non-matter part at a wet node. Variant T applies the bounded form only to the final cell. The directional run retains the archived stencils and nodal closure. [Design](equilibrium_green_design.md#scheme-one-reconstruction-per-cell-exact-kernel) · [Frozen map](../../src/theory/rotation_solver_mod.f90#L249) · [Directional patch](green_split_product.patch#L143)

Defect means `max(abs(target-input))/max(abs(input))`. H is the direct return from the production Hamiltonian diagnostic with frozen matter. The TSV gives the full precision, maximum nodes, adjacent cells, ray indices, and timings. [Diagnostic](../../src/core/constraint_mod.f90#L79) · [TSV](equilibrium_green_frozen_pass.tsv)

## K0 and K1

K0 **pass**, retained because the native path is unchanged. Native MPA1_SR 1601×41 gives $1.9488586069880\times10^{-6}$, $1.1496878341769\times10^{-6}$, $2.1485997518894\times10^{-6}$ in rho/gama/alpha. The continuation preserved all native and directional matrix diagnostics apart from timings. [K0](../../build-test/green_pass/logs/K0.log)

K1 **marginal pass**. The analytic $S(r)=e^{-r^2}$ check uses the bounded form from the grid midpoint. With $R=r(s_{\max})$, the exact potentials are $\sqrt{\pi}\,\mathrm{erf}(r)/(4r)-e^{-R^2}/2$ and $(1-e^{-r^2})/(2r^2)-e^{-R^2}/2$. Orders are 3.99855 / 3.99964 (rho) and 3.99855 / 3.99964 (gama) against 3.8. [K1 logs](../../build-test/green_pass/logs/exterior/K1-summary.txt)

The original Gaussian check exposed a moment tolerance miss on cell 99, power 1. For a constant source the stock 16/32-point errors were $7.29\times10^{-15}$ and $1.68\times10^{-14}$. Archived refined nodes and weights gave $3.17\times10^{-16}$ and zero at printed precision at the same orders while retaining the native Gauss interface. [Stock weights](../../src/tool/spectral_hub_mod.f90#L73) · [Discriminator](../../build-test/green_pass/logs/K1-diagnose.log)

## Exterior-rule matrix

Each entry is relative rho / gama / alpha defect followed by H. T is report-only.

| EOS | SDIV | Native | H native | Scheme | H scheme | Directional | H directional | T | H T | H exact TOV |
| --- | ---: | --- | ---: | --- | ---: | --- | ---: | --- | ---: | ---: |
| MPA1_SR | 101 | 0.001008 / 0.0002891 / 0.001108 | 0.008297 | 6.784e-07 / 1.068e-06 / 8.206e-07 | 0.00459 | 0.001949 / 7.62e-05 / 0.002149 | 131.6 | 9.957e-07 / 1.069e-06 / 1.093e-06 | 0.00459 | 0.004577 |
| MPA1_SR | 201 | 0.0002171 / 6.991e-05 / 0.0002386 | 0.0008302 | 8.912e-08 / 3.97e-08 / 1.013e-07 | 0.0002592 | 0.0003942 / 1.036e-05 / 0.0004326 | 29.98 | 2.016e-07 / 3.975e-08 / 2.215e-07 | 0.0002592 | 0.0002588 |
| MPA1_SR | 401 | 4.554e-05 / 1.749e-05 / 5.004e-05 | 7.299e-05 | 4.31e-08 / 7.026e-08 / 4.088e-08 | 2.33e-05 | 8.126e-05 / 7.041e-07 / 8.923e-05 | 7.539 | 4.501e-08 / 7.025e-08 / 4.945e-08 | 2.33e-05 | 2.329e-05 |
| SLy_SR | 101 | 0.0006342 / 0.0002901 / 0.0006858 | 0.004454 | 6.867e-07 / 9.05e-07 / 7.898e-07 | 0.00201 | 0.001269 / 6.201e-05 / 0.001369 | 61.12 | 7.794e-07 / 9.053e-07 / 8.416e-07 | 0.00201 | 0.002005 |
| SLy_SR | 201 | 0.0001675 / 7.138e-05 / 0.000181 | 0.0004198 | 4.373e-08 / 4.265e-08 / 4.999e-08 | 0.0001172 | 0.0002976 / 7.158e-06 / 0.0003213 | 11.09 | 1.641e-07 / 4.267e-08 / 1.773e-07 | 0.0001172 | 0.0001171 |
| SLy_SR | 401 | 3.118e-05 / 1.779e-05 / 3.369e-05 | 3.821e-05 | 1.806e-08 / 2.619e-08 / 1.757e-08 | 1.123e-05 | 5.769e-05 / 4.75e-07 / 6.23e-05 | 4.112 | 3.656e-08 / 2.618e-08 / 3.95e-08 | 1.123e-05 | 1.123e-05 |

Pairwise orders use log₂ of the coarse/fine defect ratio for 101→201 and 201→401.

| EOS | Rule | rho | gama | alpha |
| --- | --- | ---: | ---: | ---: |
| MPA1_SR | native | 2.2144 / 2.2531 | 2.0482 / 1.9994 | 2.2156 / 2.2530 |
| MPA1_SR | scheme | 2.9285 / 1.0480 | 4.7497 / -0.8234 | 3.0176 / 1.3096 |
| SLy_SR | native | 1.9212 / 2.4253 | 2.0231 / 2.0043 | 1.9220 / 2.4254 |
| SLy_SR | scheme | 3.9728 / 1.2761 | 4.4073 / 0.7038 | 3.9819 / 1.5086 |

- **B1 pass.** Scheme/native at 401 is 0.0009464 / 0.004018 / 0.0008169 (MPA1_SR) and 0.0005792 / 0.001472 / 0.0005214 (SLy_SR) against 0.01.
- **B2 fail.** MPA1_SR rho and alpha miss on both halvings. MPA1_SR gama and all three SLy_SR fields miss on the second halving. At 101 and 201 the rho and alpha maxima lie at the surface-tail cells on both tables.
- **B3 pass.** Scheme/native H on SLy_SR is 0.4513 / 0.2792 / 0.2939 against 2. **B4 pass.** Directional/native H is 1.372e4 / 2.640e4 / 1.076e5 on those grids.

The nested 201→401 rho moment changes at common nodes nearest the 401 maxima give largest panel shares of 49% (MPA1_SR) and 48% (SLy_SR) of the sum of absolute panel changes. The terminal panel contributes $2.28\times10^{-10}$ and $1.48\times10^{-10}$ to those changes in absolute field units. No isolated cell accounts for the observed change. [Panel comparison](../../build-test/green_pass/logs/exterior/rho-panels.txt)

MPA1_SR gama shifts from node 96 at 201 ($3.97\times10^{-8}$ relative) to node 2 at 401 ($7.03\times10^{-8}$), and the absolute defect at the same $s=0.0025$ grows only from $6.42\times10^{-9}$ to $6.89\times10^{-9}$ at 801 (node 3), consistent with a mapped-TOV reference floor given the $7.81\times10^{-9}$ enthalpy mismatch and the archived native centre defects of $6.99\times10^{-9}$ and $6.92\times10^{-9}$. [801 log](../../build-test/green_pass/logs/exterior/MPA1_SR-801-scheme.log) · [D3](../qnm/m0_fixed_point.md#d3--3201--41)

## Superseded matrix — original bare source in exterior cells

The original MPA1_SR 401 rho defect came from cell 400. Its suffix was 1.98735281615 and the reduced centre defect was 1.98735268479. The exterior-rule matrix supersedes this table and its decision. [Original cell log](../../build-test/green_pass/logs/MPA1_SR-401-region.log)

| EOS | SDIV | Native defect | H native | Scheme defect | H scheme | Directional defect | H directional | H exact TOV |
| --- | ---: | --- | ---: | --- | ---: | --- | ---: | ---: |
| MPA1_SR | 101 | 0.001008 / 0.0002891 / 0.001108 | 0.008297 | 158 / 5.463e-07 / 173.6 | 39.31 | 0.001949 / 7.62e-05 / 0.002149 | 131.6 | 0.004577 |
| MPA1_SR | 201 | 0.0002171 / 6.991e-05 / 0.0002386 | 0.0008302 | 17.42 / 3.625e-08 / 19.14 | 39.3 | 0.0003942 / 1.036e-05 / 0.0004326 | 29.98 | 0.0002588 |
| MPA1_SR | 401 | 4.554e-05 / 1.749e-05 / 5.004e-05 | 7.299e-05 | 2.044 / 7.028e-08 / 2.246 | 28.89 | 8.126e-05 / 7.041e-07 / 8.923e-05 | 7.539 | 2.329e-05 |
| SLy_SR | 101 | 0.0006342 / 0.0002901 / 0.0006858 | 0.004454 | 125.3 / 6.683e-07 / 135.4 | 38.22 | 0.001269 / 6.201e-05 / 0.001369 | 61.12 | 0.002005 |
| SLy_SR | 201 | 0.0001675 / 7.138e-05 / 0.000181 | 0.0004198 | 13.83 / 4.107e-08 / 14.95 | 38.21 | 0.0002976 / 7.158e-06 / 0.0003213 | 11.09 | 0.0001171 |
| SLy_SR | 401 | 3.118e-05 / 1.779e-05 / 3.369e-05 | 3.821e-05 | 1.624 / 2.62e-08 / 1.755 | 20.72 | 5.769e-05 / 4.75e-07 / 6.23e-05 | 4.112 | 1.123e-05 |

## Rebuild, reuse and cost

The archived D1/D2 harness and divisor-10,000 mapper are under scratch. With the CI archive built from the detached HEAD, run `bash with-lock.sh bash fixed_point/build/build-product.sh`, `bash run_k1.sh logs/exterior`, `bash run_matrix.sh`, `bash run_matrix.sh gama-floor`, `ruby compare_rho_panels.rb`, and `ruby summarize.rb` from the scratch root. The prior TOV profiles and EOS hashes are retained there. [Plan](../../build-test/green_pass/SCOPE.md) · [Patch](equilibrium_green_frozen_pass.patch)

Reuse search was `rg -n 'surface_product_quadrature|surface_power_moments|lagrange_monomials|gama_projection_weights|green_rho|green_multipole|gauss_legendre' src records/core/green_split_product.patch`. The continuation adds no Fortran procedures and extends the existing `compute_radial_product_weights` and `checked_product_panel`. The original scratch pass adds `spherical_green_targets` and `check_smooth_green` and adapts `green_product`, `compute_radial_product_weights`, `checked_product_panel`, `gauss_legendre_rule` and `gauss_legendre_refined` from the existing and archived bodies. [Green body](green_split_product.patch#L143) · [Moments](green_split_product.patch#L288) · [Cardinals](../../src/tool/toolkit_mod.f90#L296)

Copied `surface_product_quadrature`, `lagrange_monomials` and `surface_power_moments` into the scratch integration module to avoid the layer cycle. Local `crossing`, `knot_residual`, `add_crust_panel` and `tail_products` adapt the original panel logic. Local `add_products` applies equilibrium source factors and Green kernels to the condensed weights. [Nearest panel body](../../src/perturbation/perturbation_grid_mod.f90#L258)

Continuation pass walls in ms, single thread, were native 0.925–2.743, scheme 64.400–68.750, directional 1.300–3.365, T 64.856–69.273. Monitored process-wall sum was 6.010 s, peak RSS 210.4 MiB (build), sampled process-tree peak 212.6 MiB. Swapouts stayed at 455253. [Resource logs](../../build-test/green_pass/logs/exterior/)

Unchecked scope includes rotation, equilibrium iteration, other Green routes under the scheme, and the full suite.

## Dispatcher note (2026-11-25)

The NOT FUND label follows the pre-registered order bar B2 only. The second-pair orders (201 -> 401) are taken
where the scheme's defects (2e-8 to 7e-8) have reached the mapped-TOV reference floor shown for gama (absolute
6.4e-9 at 401, 6.9e-9 at 801, same node), so they do not measure the scheme; that floor is shown for gama only,
not for rho and alpha. First-pair orders are 2.93 to 4.75. The decision-relevant numbers: scheme defect is 1/400
to 1/1700 of native at every grid on both tables, the scheme at 101 nodes (7e-7 to 1.1e-6) is below native at
1601 (1.9e-6, 1.2e-6, 2.1e-6), and its Hamiltonian norm equals that of the exact TOV state to three digits.
The first table (superseded) failed through the terminal compactified cell: the design's r^2-in-kernel form is
not usable in cells outside the star; the bounded native combination is used there.
