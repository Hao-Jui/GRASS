# Fixed-mode Lorenz violation in SLy_SRq

Evidence: local archive `~/.celephais/archive/grass_lorenz_violation_audit_20261121.tar.zst` (31 files, 3.57 MB, md5 `1c11e37c19d7fd7abf7ad5da667e26e0`); `lorenz/` paths below are relative to its root.

2026-11-21. Dispatch HEAD `b06571696dba15accee5c714e3e2942c4e9bbcce`. Measurements used scratch NEW `214a538` and its existing CI library. Main advanced to `35e04145afd25af4bbd71c3ae1e173b427c10e5d` during the lane. The intervening neutral change affects `stationary_response`, outside this displacement route. The displacement, reduced-row and tensor-grid sources match the archive. The metric-norm routines match within the mode-module diff.

SLy_SRq at \(e_c=2\times10^{15}\) g/cm³, spherical, MDIV 21, equilibrium tolerance \(10^{-12}\), eight QNM rays and trials (8,0). Kept the A4 801 displacement right vector and \(\omega=1.4052383153480703-2.6573730147280124\times10^{-6}i\) fixed. Recovered one native local metric per grid. Frozen right-vector norm 1.0061666988317770 on all grids. Production gauge and norm use `src/qnm/qnm_metric_rows_mod.f90:63,72` and `src/qnm/qnm_mode_mod.f90:2143–2167`.

## M1. Peak and radial profile

\(s=r/(r+R_e)\) is the production compact coordinate. The tables also give \(r/R_e\) separately. The measurement applies the production diagonal metric scaling to \(C_a\) and uses the largest scaled component of \(\nabla h\). Ray 1 is closest to the equator, \(\mu=0.09501251\), and ray 8 closest to the pole, \(\mu=0.98940093\). The \(i=2\) gauge norm varies by at most \(1.42\times10^{-9}\) relatively across the rays, so the reported maximizing ray carries no resolved angular preference.

| SDIV | Lorenz ratio | \(C\) peak \(i,j\) | \(s;\ r/R_e\) | \(\max\|C\|\) | Gradient peak \(i,j\) | \(s;\ r/R_e\) | \(\max\|\nabla h\|\) |
|---:|---:|---|---|---:|---|---|---:|
| 201 | 1.315521005e-2 | 2, 1 | 0.00500, 0.0050251 | 4.935392e-1 | 49, 7 | 0.24000, 0.3157895 | 37.516635 |
| 401 | 6.520693340e-3 | 2, 5 | 0.00250, 0.0025063 | 2.444417e-1 | 96, 8 | 0.23750, 0.3114754 | 37.487077 |
| 801 | 3.245935922e-3 | 2, 3 | 0.00125, 0.0012516 | 1.215511e-1 | 192, 4 | 0.23875, 0.3136289 | 37.447164 |

All three known ratios reproduced to the quoted digits and within \(3.5\times10^{-13}\) absolute of the exact A4 log values. The two orders inferred from the Lorenz ratio are both 1.01. The centre peak is at the first off-centre row with its radius halving at each refinement. At \(i=2\), the radial component contributes more than 99.9% of the squared norm on all three grids.

Below, each entry is max, RMS over nodes and rays with equal sample weight. Orders are \(\log_2(E_h/E_{h/2})\). The surface band spans three compact grid spacings on either side of each fitted cutoff, \(s_*\simeq0.5\). Centre and interior use \(r/R_e<0.05\) and \(0.05\le r/R_e\le0.95\) outside that band. The fluid shoulder covers the remaining wet nodes and the exterior starts on the dry side beyond the band.

| Region | 201 max, RMS | 401 max, RMS | 801 max, RMS | Max orders | RMS orders |
|---|---|---|---|---|---|
| Centre | 4.935e-1, 1.731e-1 | 2.444e-1, 5.935e-2 | 1.216e-1, 2.072e-2 | 1.01, 1.01 | 1.54, 1.52 |
| Interior | 2.990e-2, 2.044e-2 | 1.681e-2, 1.174e-2 | 3.464e-3, 1.742e-3 | 0.83, 2.28 | 0.80, 2.75 |
| Surface | 3.189e-2, 2.957e-2 | 1.742e-2, 1.701e-2 | 1.092e-3, 9.043e-4 | 0.87, 4.00 | 0.80, 4.23 |
| Exterior | 2.895e-2, 1.331e-2 | 1.671e-2, 7.614e-3 | 8.050e-4, 3.340e-4 | 0.79, 4.38 | 0.81, 4.51 |
| Fluid shoulder | — | 1.705e-2, 1.695e-2 | 1.099e-3, 1.069e-3 | —, 3.96 | —, 3.99 |

Full polar and equatorial profiles, plus the other six rays and complex gauge components, are in `lorenz/gauge-201.tsv`, `lorenz/gauge-401.tsv` and `lorenz/gauge-801.tsv`. Selected samples give \(\|C\|\) at the two rays. Both resolve the same radial structure.

| SDIV | \(i\) | \(s\) | Equatorial | Polar |
|---:|---:|---:|---:|---:|
| 201 | 2 | 0.00500 | 4.9354e-1 | 4.9354e-1 |
| 201 | 3 | 0.01000 | 5.4510e-2 | 5.4510e-2 |
| 201 | 4 | 0.01500 | 1.2902e-1 | 1.2902e-1 |
| 201 | 7 | 0.03000 | 1.4289e-2 | 1.4289e-2 |
| 201 | 101 | 0.50000 | 2.8765e-2 | 2.8765e-2 |
| 201 | 200 | 0.99500 | 1.3257e-4 | 1.3257e-4 |
| 401 | 2 | 0.00250 | 2.4444e-1 | 2.4444e-1 |
| 401 | 3 | 0.00500 | 2.5545e-2 | 2.5545e-2 |
| 401 | 4 | 0.00750 | 6.3776e-2 | 6.3776e-2 |
| 401 | 7 | 0.01500 | 8.3626e-3 | 8.3626e-3 |
| 401 | 201 | 0.50000 | 1.7124e-2 | 1.7124e-2 |
| 401 | 400 | 0.99750 | 3.7251e-5 | 3.7251e-5 |
| 801 | 2 | 0.00125 | 1.2155e-1 | 1.2155e-1 |
| 801 | 3 | 0.00250 | 1.1562e-2 | 1.1562e-2 |
| 801 | 4 | 0.00375 | 3.1411e-2 | 3.1411e-2 |
| 801 | 7 | 0.00750 | 1.0386e-3 | 1.0386e-3 |
| 801 | 401 | 0.50000 | 8.2183e-4 | 8.2183e-4 |
| 801 | 800 | 0.99875 | 5.6768e-7 | 5.6768e-7 |

## M2. Conservation of the assembled stress

Replayed the phased RHS at the fixed right vector, inverted the production helicity projection, and added the metric-dependent stress represented on the matrix LHS (`src/qnm/quasiradial/displacement_qnm_mod.f90:342–415`, `src/qnm/qnm_tensor_grid_mod.f90:61–130`). The largest absolute helicity reprojection difference was \(7.11\times10^{-15}\). Trace-reversed back to \(T^a{}_b\) including the inverse-metric variation. The divergence includes \(\partial_a\delta T^a{}_b+\Gamma^a{}_{ac}\delta T^c{}_b-\Gamma^c{}_{ab}\delta T^a{}_c+\delta\Gamma^a{}_{ac}T^c{}_b-\delta\Gamma^c{}_{ab}T^a{}_c\). Time derivative uses \(\lambda=i\omega\), the radial derivative fits seven physical rows in \(s\), and the angular derivative uses the production parity matrices. Norms use the same covector scaling as M1. Near the surface the differentiated nodal samples test the same finite-grid conservation measure for both sources.

The comparison uses A4's exact nodal EOS replay (zero density moments) with the **same** local metric. Maxima and RMS are over the same two regions and all eight rays. “Difference” is the norm of the divergence difference, with complex components subtracted before taking the norm.

| SDIV | Region | Assembled peak \(i,j\) | \(r/R_e\) | Assembled max, RMS | Nodal EOS max, RMS | Difference max, RMS |
|---:|---|---|---:|---|---|---|
| 201 | Centre | 3, 5 | 0.010101 | 2.1488e+0, 8.1052e-1 | 2.1490e+0, 8.2259e-1 | 2.8852e-1, 1.4575e-1 |
| 201 | Surface | 102, 7 | 1.020202 | 3.3114e+0, 1.8167e+0 | 3.1486e+1, 1.6683e+1 | 3.0248e+1, 1.6163e+1 |
| 401 | Centre | 3, 2 | 0.005025 | 1.0805e+0, 2.9526e-1 | 1.0805e+0, 3.2886e-1 | 3.2285e-1, 1.5225e-1 |
| 401 | Surface | 202, 7 | 1.010050 | 2.5014e+0, 1.2990e+0 | 3.2790e+1, 1.9315e+1 | 3.2697e+1, 1.9171e+1 |
| 801 | Centre | 3, 4 | 0.002506 | 5.4128e-1, 1.4150e-1 | 5.4129e-1, 1.9884e-1 | 3.2289e-1, 1.4744e-1 |
| 801 | Surface | 399, 7 | 0.990050 | 1.4703e+0, 8.3325e-1 | 3.7005e+1, 1.8254e+1 | 3.5535e+1, 1.7875e+1 |

Centre divergence peaks one node outside the gauge peak, at \(i=3\), and drops by factors 1.99 and 2.00. Using the nodal EOS response changes that maximum by \(1.11\times10^{-4}\), \(2.75\times10^{-5}\), and \(6.86\times10^{-6}\) relatively. The larger divergence among the two tested regions is at the surface on all grids. There the native moments reduce the peak relative to the nodal EOS replay by factors 9.51, 13.11 and 25.17. Within the surface band, divergence and \(C\) peak on the same radial row. The overall gauge maximum stays in the centre.

All-ray divergence and stencil profiles for these two bands are in `lorenz/checks-201.tsv`, `lorenz/checks-401.tsv` and `lorenz/checks-801.tsv`. Columns include assembled complex divergence components. For equatorial and polar rays, the \(i=3\) centre peaks round to the same values on each grid in the table. At the common surface row nearest \(s=0.5\), both ray values round to 2.4103, 1.9059 and 0.29339 respectively.

## M3. Same metric, different radial derivative

Native classification reuses the metric assembly's radial and angular derivative rules (`src/qnm/qnm_mode_mod.f90:2068–2097`, `src/qnm/qnm_tensor_grid_mod.f90:378–390`). Replaced only the radial first derivative of each regular helicity coefficient by a nine-point barycentric stencil, keeping the physical factor and its analytic jets, angular jets, background and metric coefficients fixed. The denominator remains the M1 production maximum. The nine-point centre maxima stay at \(i=2\).

| SDIV | Centre max, RMS with nine points | Centre max factor | Centre ratio with nine points | Surface max, RMS with nine points | Surface max factor |
|---:|---|---:|---:|---|---:|
| 201 | 7.2686e-1, 2.4947e-1 | 1.4728 | 1.93745e-2 | 3.1902e-2, 2.9599e-2 | 1.0004 |
| 401 | 3.5877e-1, 8.4963e-2 | 1.4677 | 9.57062e-3 | 1.7402e-2, 1.7019e-2 | 0.9988 |
| 801 | 1.7814e-1, 2.9722e-2 | 1.4655 | 4.75702e-3 | 1.0812e-3, 9.0343e-4 | 0.9901 |

The centre peak grows by 46.6–47.3%. The surface maximum changes by at most 1.0%. K4's stipulated tenfold drop does not occur.

## M4. Relevance to the F ladder

The 401 gauge maximum at \(r/R_e=0.0025063\) sits far inside the surface density-response term associated with the \(6.3\times10^{-4}\) complex F error, so the observed gauge peak and that A4 term have distinct locations. `records/qnm/qnm_surface_solver_audit.md:124`.

## Candidate readings

| Candidate | Verdict and discriminator |
|---|---|
| K1 surface | Excluded as the location of the max-norm floor. At 401 the centre gauge maximum is 14.0 times the surface maximum. Switching to the nodal EOS response for the stress measurement barely changes the centre divergence peak and raises the surface peak 13.1 times. This fixed-metric measurement leaves any nonlocal response to the surface source unresolved. `src/qnm/quasiradial/displacement_qnm_mod.f90:399–415,997–1006`. |
| K2 centre | Best-supported location. The \(i=2\) peak is first order and persists with the independent radial stencil. The centre regularity rows and the first off-centre metric jets are the implicated interface. These data do not separate the regularity equations, one-sided metric jets and the donor's central background jets. `src/qnm/qnm_tensor_grid_mod.f90:341–352,366–390`, `src/core/ope_eq_mod.f90:243–249,257–263`, `src/perturbation/perturbation_grid_mod.f90:375–391`. |
| K3 outer boundary | Excluded as the peak location. At \(n_s-1\), the polar and equatorial gauge norms are \(1.326\times10^{-4},3.725\times10^{-5},5.677\times10^{-7}\) on 201/401/801. The outer closure was held fixed. `src/qnm/qnm_tensor_grid_mod.f90:353–363`. |
| K4 diagnostic stencil | Excluded by the stipulated test. Native evaluation and assembly share the jets, and substituting the nine-point radial derivative grows the centre maximum. `src/qnm/qnm_mode_mod.f90:2068–2097,2143–2167`, `src/qnm/qnm_tensor_grid_mod.f90:378–390`. |
| K5 matter equations | A residual is present in the replayed stress. Its centre maximum is at \(i=3\) and survives the zero-moment comparison. Causation remains unresolved. The fixed-vector Euler rows are projected on fitted quadrature and the diagnostic divergence is pointwise on metric rows. Their difference cannot establish an inconsistent closure from this fixed-mode replay alone. `src/qnm/quasiradial/displacement_qnm_mod.f90:439–455,977–1006`. |

## Reproduction and resources

From the scratch root, run `bash lorenz/run.sh build`, `bash lorenz/run.sh location`, then `bash lorenz/run.sh checks 1 3`. The wrapper takes `/tmp/GRASS-suite.lock.d` and times each invocation with `/usr/bin/time -l`. `LORENZ_INPUT` reports metric relative residuals \(3.790\times10^{-12},1.329\times10^{-11},5.112\times10^{-11}\). `LORENZ_PEAK_C` and `LORENZ_CHECK` are recorded in `lorenz/location.launch.log` and `lorenz/checks.launch.log`.

| Job class | SDIV | Wall s | CPU s (user+sys) | Peak RSS MiB |
|---|---:|---:|---:|---:|
| Build disposable replay | — | 6.12 | 6.00 | 254.7 |
| Metric recovery and M1 | 201 | 1.64 | 1.40 | 337.5 |
| Metric recovery and M1 | 401 | 2.46 | 2.44 | 641.1 |
| Metric recovery and M1 | 801 | 4.67 | 4.62 | 1263.1 |
| M2 and M3 | 201 | 0.44 | 0.43 | 20.4 |
| M2 and M3 | 401 | 0.51 | 0.48 | 31.7 |
| M2 and M3 | 801 | 0.64 | 0.64 | 56.8 |

Swapouts stayed at 164360 across each invocation. Elapsed job total 16.48 s, excluding shared-lock wait. No frequency solves or eigenvalue evaluations. No surface-off metric solve, alternative centre closure, or M2/M3 sweep beyond the centre and surface bands.

Disposable routines `audit_location`, `gauge_at` and `node_metric_jets` expose diagnostics already computed jointly by `classify_qnm_root` and share its kernels. `region_of` partitions its samples. `audit_checks` and `radial_weights` reuse `angular_derivative_matrices` and `barycentric_diff_matrices`. `mixed_stress` combines `trace_reversed_stress`, `linearized_ricci` and the A4 stress replay to compare divergences of the actual assembled source on the same metric. Search `rg -n 'classify_qnm_root|helicity_field_jets|displacement_grid_rhs|trace_reversed_stress|linearized_ricci|barycentric_diff_matrices' NEW/src audit`.
