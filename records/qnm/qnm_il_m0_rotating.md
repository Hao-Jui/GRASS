# IL potential closure on slowly rotating N1

[M] **F is not established. H1 is wrong under the registered scaling test.** [P] Keep IL as a scratch route for quasi-radial damping on slowly rotating N1. 2026-11-23 · Detached HEAD `1bfb72201f94c56b5c2777de4ce02c3ada50f004`. `rot/` denotes `build-test/il_m0/rot/`. [Uncommitted scratch record](/Users/horay/ptmp/GRASS.wt/il_m0/records/qnm/qnm_il_m0_rotating.md).

## Configuration and admission

[M] Uniform N1 (`neutral_N1_K100`), \(e_c=2\times10^{15}\) g cm\(^{-3}\), fixed central enthalpy, equilibrium tolerance \(10^{-12}\), MDIV 41 and eight perturbation rays. Each 201, 401 or 801 receiver uses its own donor. The current-equilibrium ladder starts each axis ratio \(1,.9995,.998,.995,.990\) from the sphere. Displacement uses the landed pointwise \((5,3)\) path on the same in-memory donor. `tests/qnm/test_m0_rotating_qnm.f90:51–65,123–148`.

[P] The scratch scalar builder extends the landed Jacobi family to \(r^\ell q_j(r^2)P_\ell\), with \(r\) in units of \(r_e\), \(j=0,\ldots,8\), \(\ell=0,2,4\) and the constant retained. Direct entry uses the landed weak form, fitted surface products, ten Lorenz helicities and outgoing exterior. It bypasses the survey's \(|m|<2\) guard, nested columns and reflected branch. The landed driver uses a \(10^{-10}\) step tolerance, the \(10^{-8}\) reduced residual bar and stagnation disabled. `src/perturbation/trial_functions_mod.f90:22–94`, `src/qnm/potential/potential_qnm_mod.f90:408–431,648–725,740–808,2148–2221`, `tests/qnm/test_potential_qnm.f90:421–468`, `tests/qnm/potential_qnm.nml:5`.

[P] At \(m=0\), \(s=u^t\omega\). The rotating inverse couples the meridional force to azimuthal velocity and stress. The even ten-helicity basis contains the axial dipole's \(t\phi\) and spatial components, including the \(\sin^2\theta\) angular dependence of \(h_{t\phi}\). The scalar trial restriction leaves these metric components in the solve. The wet native, quadrature and fitted-product paths use the same local pole count. The landed equations and boundary rows admit this setup. `src/qnm/potential/potential_closure_mod.f90:65–69,102–132,168–229`, `src/qnm/qnm_tensor_grid_mod.f90:18–21,51–61,90–110`, `src/qnm/potential/potential_qnm_mod.f90:1016–1018,1386–1425,1478–1498,1526–1536`.

## Current-equilibrium ladder

[M] Frequencies and spins are in code units. `dIm` subtracts the IL sphere width on the same grid. \(B_\ell=c_\ell^\dagger G_{\ell\ell}c_\ell\), tabulated in degree order after dividing by \(\max_\ell B_\ell\). Gap is \(\min_{\mathrm{wet}}[(u^t\operatorname{Re}\omega)^2-\kappa^2]\). Outer TT is the metric amplitude ratio at the exterior endpoint. `src/qnm/potential/potential_qnm_mod.f90:288–303`, `src/qnm/qnm_tensor_grid_mod.f90:727–731,782–815`, `rot/reduce.rb record`.

| Nodes | Ωₑ | Mode | IL Re | IL Im | dIm | Reduced residual | Outer TT | B₀ / B₂ / B₄ | Gap | Displ. Re | Displ. Im (f) |
|---:|---:|---|---:|---:|---:|---:|---:|---|---:|---:|---:|
| 201 | 0.00000000 | F | 0.725623617 | +1.284164e-06 | +0.0000e+00 | 1.47e-16 | 6.759e-12 | 1.00e+00 / 6.57e-14 / 6.90e-15 | 0.8789 | 0.725609904 | — |
| 201 | 0.00000000 | H1 | 3.574016711 | +5.093584e-06 | +0.0000e+00 | 7.04e-16 | 5.076e-12 | 1.00e+00 / 2.72e-11 / 6.99e-15 | 21.32 | 3.573992083 | — |
| 201 | 0.00000000 | f | 1.661763809 | +8.191277e-04 | +0.0000e+00 | 4.04e-17 | 5.598e-01 | 9.61e-14 / 1.00e+00 / 3.00e-15 | 4.609 | 1.661718389 | +8.222669e-04 |
| 201 | 0.03868638 | F | 0.725309448 | +9.402368e-07 | -3.4393e-07 | 1.23e-16 | 1.345e-04 | 1.00e+00 / 2.42e-04 / 6.16e-08 | 0.8799 | 0.725291385 | — |
| 201 | 0.03868638 | H1 | 3.573981851 | +1.326358e-04 | +1.2754e-04 | 1.85e-16 | 2.284e-01 | 8.22e-01 / 1.00e+00 / 1.41e-03 | 21.54 | 3.574008242 | — |
| 201 | 0.03868638 | f | 1.661956603 | +8.195618e-04 | +4.3401e-07 | 7.18e-17 | 5.598e-01 | 9.26e-04 / 1.00e+00 / 1.70e-04 | 4.651 | 1.661915323 | +8.224768e-04 |
| 201 | 0.07733285 | F | 0.724353356 | +9.417098e-07 | -3.4245e-07 | 1.67e-16 | 5.379e-04 | 1.00e+00 / 9.66e-04 / 9.98e-07 | 0.8552 | 0.724336476 | — |
| 201 | 0.07733285 | H1 | 3.574473653 | +1.470148e-04 | +1.4192e-04 | 6.68e-17 | 2.513e-01 | 7.15e-01 / 1.00e+00 / 5.63e-03 | 21.52 | 3.574509300 | — |
| 201 | 0.07733285 | f | 1.662534572 | +8.206103e-04 | +1.4826e-06 | 5.13e-17 | 5.598e-01 | 3.71e-03 / 1.00e+00 / 6.80e-04 | 4.632 | 1.662505492 | +8.231297e-04 |
| 201 | 0.12214604 | F | 0.722443739 | +9.522716e-07 | -3.3189e-07 | 1.08e-16 | 1.344e-03 | 1.00e+00 / 2.42e-03 / 6.43e-06 | 0.806 | 0.722428337 | — |
| 201 | 0.12214604 | H1 | 3.575485065 | +1.496442e-04 | +1.4455e-04 | 1.19e-16 | 2.556e-01 | 6.98e-01 / 1.00e+00 / 1.41e-02 | 21.48 | 3.575505879 | — |
| 201 | 0.12214604 | f | 1.663691660 | +8.226830e-04 | +3.5552e-06 | 9.32e-17 | 5.596e-01 | 9.28e-03 / 1.00e+00 / 1.70e-03 | 4.592 | 1.663682363 | +8.245406e-04 |
| 201 | 0.17243217 | F | 0.719269789 | +9.848409e-07 | -2.9932e-07 | 1.32e-16 | 2.688e-03 | 1.00e+00 / 4.83e-03 / 2.77e-05 | 0.7243 | 0.719255920 | — |
| 201 | 0.17243217 | H1 | 3.577238974 | +1.505040e-04 | +1.4541e-04 | 1.29e-16 | 2.565e-01 | 6.96e-01 / 1.00e+00 / 2.81e-02 | 21.41 | 3.577242467 | — |
| 201 | 0.17243217 | f | 1.665624694 | +8.260572e-04 | +6.9294e-06 | 9.64e-17 | 5.594e-01 | 1.86e-02 / 1.00e+00 / 3.42e-03 | 4.527 | 1.665635308 | +8.272067e-04 |
| 401 | 0.00000000 | F | 0.725302152 | +2.801991e-07 | +0.0000e+00 | 1.44e-16 | 1.015e-11 | 1.00e+00 / 3.83e-14 / 1.30e-14 | 0.8781 | 0.725302479 | — |
| 401 | 0.00000000 | H1 | 3.573545157 | +1.150127e-06 | +0.0000e+00 | 5.73e-16 | 3.088e-12 | 1.00e+00 / 1.33e-11 / 1.04e-14 | 21.32 | 3.573546771 | — |
| 401 | 0.00000000 | f | 1.661526191 | +8.192954e-04 | +0.0000e+00 | 2.70e-17 | 5.599e-01 | 8.72e-14 / 1.00e+00 / 2.10e-14 | 4.608 | 1.661515714 | +8.200667e-04 |
| 401 | 0.03858473 | F | 0.724986030 | +2.358988e-07 | -4.4300e-08 | 1.23e-16 | 1.360e-04 | 1.00e+00 / 2.39e-04 / 6.28e-08 | 0.8745 | 0.724985889 | — |
| 401 | 0.03858473 | H1 | 3.573541006 | +1.345237e-04 | +1.3337e-04 | 9.37e-17 | 2.331e-01 | 8.01e-01 / 1.00e+00 / 1.41e-03 | 21.42 | 3.573552742 | — |
| 401 | 0.03858473 | f | 1.661721360 | +8.196557e-04 | +3.6028e-07 | 4.88e-17 | 5.599e-01 | 9.29e-04 / 1.00e+00 / 1.70e-04 | 4.626 | 1.661712958 | +8.203474e-04 |
| 401 | 0.07712914 | F | 0.724036547 | +2.367365e-07 | -4.3463e-08 | 1.52e-16 | 5.438e-04 | 1.00e+00 / 9.55e-04 / 1.02e-06 | 0.8499 | 0.724036539 | — |
| 401 | 0.07712914 | H1 | 3.574061559 | +1.469007e-04 | +1.4575e-04 | 1.00e-16 | 2.524e-01 | 7.10e-01 / 1.00e+00 / 5.64e-03 | 21.4 | 3.574071140 | — |
| 401 | 0.07712914 | f | 1.662307163 | +8.207052e-04 | +1.4098e-06 | 7.42e-17 | 5.598e-01 | 3.72e-03 / 1.00e+00 / 6.80e-04 | 4.606 | 1.662304051 | +8.212141e-04 |
| 401 | 0.12182274 | F | 0.722140497 | +2.413313e-07 | -3.8868e-08 | 1.77e-16 | 1.359e-03 | 1.00e+00 / 2.39e-03 / 6.59e-06 | 0.8009 | 0.722140569 | — |
| 401 | 0.12182274 | H1 | 3.575128345 | +1.491797e-04 | +1.4803e-04 | 8.08e-17 | 2.560e-01 | 6.96e-01 / 1.00e+00 / 1.41e-02 | 21.36 | 3.575131543 | — |
| 401 | 0.12182274 | f | 1.663480477 | +8.227784e-04 | +3.4830e-06 | 1.68e-16 | 5.597e-01 | 9.32e-03 / 1.00e+00 / 1.70e-03 | 4.567 | 1.663483743 | +8.230586e-04 |
| 401 | 0.17197634 | F | 0.718989663 | +2.510876e-07 | -2.9112e-08 | 5.76e-16 | 2.718e-03 | 1.00e+00 / 4.78e-03 / 2.83e-05 | 0.7195 | 0.718989752 | — |
| 401 | 0.17197634 | H1 | 3.576978779 | +1.498235e-04 | +1.4867e-04 | 2.30e-16 | 2.567e-01 | 6.95e-01 / 1.00e+00 / 2.81e-02 | 21.3 | 3.576987027 | — |
| 401 | 0.17197634 | f | 1.665441702 | +8.261552e-04 | +6.8598e-06 | 1.37e-16 | 5.594e-01 | 1.87e-02 / 1.00e+00 / 3.42e-03 | 4.502 | 1.665443131 | +8.264743e-04 |
| 801 | 0.00000000 | F | 0.725220170 | +5.267786e-08 | +0.0000e+00 | 1.99e-16 | 7.758e-11 | 1.00e+00 / 1.44e-13 / 6.25e-14 | 0.8779 | 0.725222345 | — |
| 801 | 0.00000000 | H1 | 3.573426419 | +2.275743e-07 | +0.0000e+00 | 1.17e-15 | 6.456e-11 | 1.00e+00 / 2.99e-10 / 2.41e-14 | 21.32 | 3.573431374 | — |
| 801 | 0.00000000 | f | 1.661466643 | +8.193311e-04 | +0.0000e+00 | 2.73e-17 | 5.599e-01 | 2.29e-13 / 1.00e+00 / 1.16e-13 | 4.608 | 1.661464121 | +8.195225e-04 |
| 801 | 0.03853420 | F | 0.724904633 | +4.702354e-08 | -5.6543e-09 | 2.21e-16 | 1.367e-04 | 1.00e+00 / 2.37e-04 / 6.38e-08 | 0.872 | 0.724906751 | — |
| 801 | 0.03853420 | H1 | 3.573432917 | +1.349755e-04 | +1.3475e-04 | 2.70e-16 | 2.343e-01 | 7.96e-01 / 1.00e+00 / 1.41e-03 | 21.36 | 3.573437401 | — |
| 801 | 0.03853420 | f | 1.661663101 | +8.196837e-04 | +3.5264e-07 | 4.24e-17 | 5.599e-01 | 9.31e-04 / 1.00e+00 / 1.70e-04 | 4.613 | 1.661661566 | +8.198396e-04 |
| 801 | 0.07702790 | F | 0.723958449 | +4.734293e-08 | -5.3349e-09 | 5.59e-16 | 5.466e-04 | 1.00e+00 / 9.50e-04 / 1.04e-06 | 0.8475 | 0.723960557 | — |
| 801 | 0.07702790 | H1 | 3.573967524 | +1.468286e-04 | +1.4660e-04 | 7.47e-16 | 2.527e-01 | 7.09e-01 / 1.00e+00 / 5.64e-03 | 21.34 | 3.573970190 | — |
| 801 | 0.07702790 | f | 1.662252873 | +8.207332e-04 | +1.4021e-06 | 5.31e-17 | 5.598e-01 | 3.73e-03 / 1.00e+00 / 6.81e-04 | 4.594 | 1.662253384 | +8.208162e-04 |
| 801 | 0.12166277 | F | 0.722069080 | +4.875729e-08 | -3.9206e-09 | 3.16e-16 | 1.366e-03 | 1.00e+00 / 2.37e-03 / 6.67e-06 | 0.7986 | 0.722071177 | — |
| 801 | 0.12166277 | H1 | 3.575062228 | +1.490025e-04 | +1.4877e-04 | 1.57e-16 | 2.561e-01 | 6.96e-01 / 1.00e+00 / 1.41e-02 | 21.3 | 3.575065958 | — |
| 801 | 0.12166277 | f | 1.663434337 | +8.228064e-04 | +3.4753e-06 | 8.50e-17 | 5.597e-01 | 9.34e-03 / 1.00e+00 / 1.71e-03 | 4.555 | 1.663434811 | +8.228847e-04 |
| 801 | 0.17194859 | F | 0.718913140 | +4.932859e-08 | -3.3493e-09 | 1.44e-16 | 2.722e-03 | 1.00e+00 / 4.77e-03 / 2.79e-05 | 0.7194 | 0.718915272 | — |
| 801 | 0.17194859 | H1 | 3.576892673 | +1.495670e-04 | +1.4934e-04 | 1.68e-16 | 2.567e-01 | 6.95e-01 / 1.00e+00 / 2.81e-02 | 21.3 | 3.576896169 | — |
| 801 | 0.17194859 | f | 1.665386262 | +8.262822e-04 | +6.9511e-06 | 8.57e-17 | 5.594e-01 | 1.87e-02 / 1.00e+00 / 3.42e-03 | 4.502 | 1.665387029 | +8.263522e-04 |

[M] All 45 listed IL solves returned status 0. The largest reduced residual was \(1.17\times10^{-15}\) and largest last step \(9.33\times10^{-11}\). The minimum wet gap was 0.7194 and the largest primary Gram condition 56.93. Setups gave three regular centre unknowns, one local pole on the sphere and three with rotation. Every zero-frequency probe was refused. Same-axis IL coefficient overlap between adjacent grids was at least 0.999965. The initial 201 displacement H1 seed at .998 found the lower neighbour at Re 3.568042225. Reseeding recovered 3.574509300 with overlap 0.99891 to the previous spin versus 0.79642 for the lower root, and 0.99999 to the 401 root. The table uses that continuation through .995 and .990. `rot/201-*-aligned*.log`.

[M] The 201 sphere reproduced K1's \(f\) pole. The first H1 seed instead found the nearby spherical \(\ell=2\) overtone at Re 3.573710357. The radial seed recovered H1 at Re 3.574016711 with a dominant monopole and one native node per sampled ray. The minimum H1 overlap through 201 lower-spin probes at Ωₑ = .0038693, .0122356 and .0244699 was 0.7984. After the first planned spin, adjacent-spin H1 overlaps were at least 0.9984 on each grid. `records/qnm/qnm_il_m0_sphere.md:19–20,29–35`, `rot/201-0-m2-2.log`, `rot/reduce.rb known`.

[M] At the two weakest planned spins on 201, the log slopes of \(|\Delta\operatorname{Re}\omega|\) were 2.017 (F), 3.715 (H1) and 2.001 (f). The H1 shift changed sign. The two very weakest probes gave 2.521, 2.135 and 1.922, respectively, with a sign change for F. H1 is close to quadratic only on the weakest probe pair. Full four-spin 801 fits gave 2.002, 4.203 and 2.002. The primary nonzero spin span was 4.46 on each grid. `rot/known-fit.log`, `rot/fit.log`.

## Registered readings

[M] The signed changes below use each own-grid sphere and compare equal axis ratios. Percent change is \(|d\mathrm{Im}_{401}-d\mathrm{Im}_{801}|/|d\mathrm{Im}_{801}|\). The exponent fits \(\log|d\mathrm{Im}|\) against \(\log\Omega_e\) over the four nonzero 801 spins.

| Mode | dIm at .995, 401 → 801 | dIm at .990, 401 → 801 | Refinement changes | 801 exponent | Reading |
|---|---:|---:|---:|---:|---|
| F | −3.887e−8 → −3.921e−9 | −2.911e−8 → −3.349e−9 | 891%, 769% | −0.362 | **Not established** |
| H1 | +1.4803e−4 → +1.4877e−4 | +1.4867e−4 → +1.4934e−4 | 0.501%, 0.446% | +0.0696 | **Wrong** |

[M] F's full native displacement has an extra crossing on all three spheres and gives 4/3 crossings on the two sampled rays at .990 on 401 and 801. It fails the zero-node certificate despite the close grid overlap. H1 retains 1/1 native crossings and the positive damping sign. Its \(\ell=2\) block dominates from the first planned rotating point. [H] The nearby quadrupole overtone is a candidate contributor to the shallow H1 exponent.

[M] The f comparison gives maximum relative IL–displacement differences of \(2.74\times10^{-5}\) in Re and \(3.84\times10^{-3}\) in Im over the current ladder. Both widths are positive throughout. `rot/reduce.rb tables`.

## Regenerated archived donors

[M] The published cut-cell rates .07674, .12157 and .17180 and displacement F Im/Re \((-2.27,-2.30,-2.28)\times10^{-6}\) refer to 401×8. The archived `background(delta)` at `4ab1556` reproduced all three rates to their printed precision. The archive's original snapshots were kept in memory. The regenerated sphere and all three rotating dumps round-tripped byte for byte through the landed restart reader and each supplied both closures. These donors give negative IL F raw widths and `dIm` from −7.46e−7 to −7.20e−7. The current 401 donors give positive raw F widths at the same axis ratios. On the regenerated donors the landed displacement F Im/Re is \((-1.80,-1.42,-1.30)\times10^{-6}\) at the three nonzero spins. `records/qnm/m0_rotating_qnm.md:35–46,219–225,244–250`, `src/core/regrid_mod.f90:46–85`, `rot/historical-background.patch`, `rot/historical-donors.sha256`.

| Ωₑ | IL F | Displ. F | IL H1 | Displ. H1 | IL f | Displ. f |
|---:|---:|---:|---:|---:|---:|---:|
| 0.0000000000 | 0.725300918 +2.064446e-07i | 0.725301244 -8.800555e-07i | 3.573540405 +1.299654e-06i | 3.573542020 -5.306178e-05i | 1.661524332 +8.193010e-04i | 1.661513855 +8.200723e-04i |
| 0.0767351389 | 0.724055722 -5.396869e-07i | 0.724055691 -1.306239e-06i | 3.574044219 +1.460934e-04i | 3.574053826 +1.328598e-04i | 1.662298144 +8.206960e-04i | 1.662295010 +8.212053e-04i |
| 0.1215746285 | 0.722159683 -5.301860e-07i | 0.722159744 -1.027215e-06i | 3.575111439 +1.482092e-04i | 3.575114647 +1.421453e-04i | 1.663471435 +8.227726e-04i | 1.663474690 +8.230531e-04i |
| 0.1718026216 | 0.719009430 -5.130817e-07i | 0.719009511 -9.352654e-07i | 3.576962168 +1.488006e-04i | 3.576970409 +1.396183e-04i | 1.665433046 +8.261546e-04i | 1.665434478 +8.264735e-04i |

## Controls and resources

[M] At 401 and axis .990, `incoming_phase` reverses the sign for all three converged roots. The maximum absolute Re change is \(3.69\times10^{-13}\) and the maximum \(|\operatorname{Im}_{\rm in}+\operatorname{Im}_{\rm out}|\) is \(9.00\times10^{-14}\). Cowling returns the following real poles with the expected native node counts.

| Mode | Incoming Im | Cowling Re | Cowling Im | (8,1) ΔRe / ΔIm from (8,2) |
|---|---:|---:|---:|---:|
| F | −2.510875e−7 | 2.509356744 | 0 | −7.49e−10 / −5.45e−12 |
| H1 | −1.498235e−4 | 4.238656889 | 0 | −4.81e−4 / −2.09e−6 |
| f | −8.261552e−4 | 1.884800887 | 0 | +6.60e−6 / +6.55e−9 |

[M] Adding \(\ell=6\) with (8,3) changed Re by at most \(3.22\times10^{-10}\) and Im by at most \(8.23\times10^{-13}\). F still has extra native nodes. `rot/reduce.rb controls`, `src/qnm/potential/potential_qnm_mod.f90:2168–2179`.

[M] Jobs ran singly under the suite lock and `/usr/bin/time -l`, with build `-j 2` and CTest `-j 1`. Peak RSS is the watchdog fallback after the sandbox denied the kernel query. A host swap-counter increment rejected the first 401 .998 attempt. Its rerun and the other accepted jobs had unchanged host swapouts. The standard potential test passed 139433 assertions and its output-directory fixture passed. It reused the existing scratch EOS table. `rot/ctest.log`, `rot/401-002-host-swap.log`.

| Job group | Jobs | Max estimate, GiB | Wall s | CPU s | Peak GiB |
|---|---:|---:|---:|---:|---:|
| Configure, builds and CTest | 6 | 1.2 | 47.23 | 58.76 | 0.362 |
| 201 own, branch checks and fits | 22 | 2.6 | 425.21 | 420.48 | 0.519 |
| 401 own | 5 | 4.8 | 361.89 | 360.28 | 1.006 |
| 801 own | 5 | 9.0 | 757.71 | 754.47 | 1.981 |
| Regenerated donors and 401 roots | 5 | 4.8 | 275.64 | 273.93 | 1.003 |
| Trial and phase/metric controls | 5 | 4.8 | 109.67 | 108.71 | 0.948 |
| Retried attempts | 2 | 4.8 | 79.29 | 78.41 | 0.939 |
| Total | 50 | 9.0 | 2056.65 | 2055.03 | 1.981 |

[P] Reuse search was `rg -n 'background|equilibrium|root_at|step_report|fitted_slope|mode_overlap|dominant_trial_degree|regrid_read|write_restart_file|read_pole|run_case' src tests build-test/il_m0/measure.sh`. No new Fortran procedures. The test extends `test_potential_qnm.f90:421–468,821–854,1003–1008`, the shell's `read_pole` extends `measure.sh:13–21` and the Ruby `read_case` adapts the spherical reducer's line-tag parser. These are necessary-only checks. No independent rotating damping reference exists. Axial amplitudes, a flux calibration and faster spins were outside scope. [Scratch patch](/Users/horay/ptmp/GRASS.wt/il_m0/build-test/il_m0/scratch.patch).

## Dispatcher reading (2026-11-23)

[M] The fifteen 801 `IL_POLE` lines of `rot/801-*.log` equal the table rows.

[P] H1: the registered "wrong" class rests on my premise dIm ~ Omega^4, which assumes an isolated radial mode.
On N1 the radial H1 (Re 3.574017 at 201) lies 3.1e-4 from an l = 2 overtone (Re 3.573710, `rot/201-0-m2-2.log`),
and from the first spin the l = 2 block is the larger one (B0 / B2 = 0.80 / 1). A near-degenerate pair mixes at
any spin, so the mixed mode radiates at a rate that does not scale as Omega^4. The class is recorded as assigned;
the premise was ill-posed for this mode (my error, found after data). Supporting [M]: the displacement closure on
the same regenerated donors gives H1 Im +1.33e-4, +1.42e-4, +1.40e-4 against IL +1.46e-4, +1.48e-4, +1.49e-4
(6-9 % apart), and IL changes by 0.5 % from 401 to 801.

[P] F: rotation changes the IL width by |dIm| <= 5.7e-9 at 801 (anti-damping sign, shrinking 8x per doubling),
on a sphere floor of +5.3e-8. No radiative signal is resolved at Omega_e <= 0.172; the floor is discretisation
and background dependent (regenerated cut-cell donors give -5.4e-7 at 401 where current donors give +2.4e-7).
The displacement closure on the same donors has Im -0.9e-6 to -1.3e-6.

[M] f (l = 2, m = 0): IL and displacement widths agree to 8.5e-5 relative at 801 for every spin.

Evidence: `qnm_il_m0_rotating_evidence.tar.zst` (logs, namelists, scripts, patches; donor dumps excluded).

## Frozen-donor split

[M] The rotating F width is **background-led at both receivers** by the registered magnitude test. At 401 it changes from +2.511e−7 to −6.346e−9 (`r = 0.02527`), and at 801 from +4.933e−8 to −3.044e−9 (`r = 0.06170`).

[M] N1, MDIV 41, eight rays, IL `m = 0`, (8,2), direct roots seeded by the corresponding own-donor poles above. One 1601-node equilibrium per axis ratio, with the sphere regenerated and the .990 donor started from it at fixed central enthalpy. The .990 donor has Ωₑ = 0.171942808286. Each saved restart round-tripped byte for byte at both receivers. Strides 4 and 2 inject metric jets computed on the 1601 nodes. `build-test/il_m0/tree/tests/qnm/test_potential_qnm.f90:144–150,212–225,257–276,340–345`, `src/perturbation/perturbation_grid_mod.f90:512–585`.

| Axis ratio | Receiver | Mode | Frozen Re | Frozen Im | Reduced residual | r = \|Im frozen\| / \|Im own\| | F native nodes, two rays |
|---:|---:|---|---:|---:|---:|---:|---:|
| 1 | 401 | F | 0.725198928729 | +3.695203e−8 | 3.31e−16 | 0.13188 | 0/0 |
| 1 | 401 | H1 | 3.573396270120 | +1.800430e−7 | 1.99e−16 | 0.15654 | — |
| 1 | 401 | f | 1.661452152441 | +8.195042e−4 | 2.57e−17 | 1.00025 | — |
| .990 | 401 | F | 0.718893802374 | −6.345594e−9 | 1.78e−16 | 0.02527 | 1/0 |
| .990 | 401 | H1 | 3.576870273869 | +1.495434e−4 | 1.14e−16 | 0.99813 | — |
| .990 | 401 | f | 1.665373388619 | +8.263697e−4 | 9.53e−17 | 1.00026 | — |
| 1 | 801 | F | 0.725199759494 | +3.894600e−9 | 3.10e−16 | 0.07393 | 0/0 |
| 1 | 801 | H1 | 3.573396674656 | +4.028702e−8 | 1.40e−15 | 0.17703 | — |
| 1 | 801 | f | 1.661451847309 | +8.193789e−4 | 1.12e−16 | 1.00006 | — |
| .990 | 801 | F | 0.718894216770 | −3.043675e−9 | 1.33e−16 | 0.06170 | 1/0 |
| .990 | 801 | H1 | 3.576870999802 | +1.495154e−4 | 6.07e−16 | 0.99965 | — |
| .990 | 801 | f | 1.665373312058 | +8.263152e−4 | 1.22e−16 | 1.00004 | — |

| Mode | Frozen dIm (.990 − sphere), 401 | Frozen dIm, 801 | Frozen Im (801 − 401), sphere | Frozen Im (801 − 401), .990 |
|---|---:|---:|---:|---:|
| F | −4.329762e−8 | −6.938274e−9 | −3.305743e−8 | +3.301919e−9 |
| H1 | +1.493634e−4 | +1.494751e−4 | −1.397560e−7 | −2.798953e−8 |
| f | +6.865497e−6 | +6.936259e−6 | −1.252485e−7 | −5.448727e−8 |

[M] All 12 roots converged, with coefficient overlaps above 0.999999999 against their own-donor roots. Freezing removes F's first-shell crossing on both sampled rays at both rotating receivers. A later crossing remains on the polar-most ray, giving 1/0 overall versus 4/3 with the own donors. Frozen rotating H1 also gives 1/0. `IL_NATIVE_FIRST`, `IL_NATIVE_NODES`, `rot/frozen/split.out`.

[P] The frozen rotating F width magnitude still falls by 52.0% with receiver refinement. Its spin difference is negative at both receivers, opposite to the positive spherical f damping sign. F still fails the full zero-node certificate. These measurements establish sensitivity to the donor on this branch, with the physical damping rate unestablished.

[M] The pre-run estimate for the rotating 1601 equilibrium including its sphere start was 0.20 GiB and 15 s. Both donor exports together used 0.052 GiB and 0.93 s wall. Six watched jobs used 111.48 s wall and 109.61 s CPU in total, peak 1.861 GiB, with unchanged swapouts. No new procedures. Export extends the archived snapshot block in `test_m0_rotating_qnm.f90:69–84` at the archived revision. Import, roots and reduction reuse the prior scratch driver and parser. [Logs and reuse search](/Users/horay/ptmp/GRASS.wt/il_m0/build-test/il_m0/rot/frozen/estimates.txt). [Scratch patch](/Users/horay/ptmp/GRASS.wt/il_m0/build-test/il_m0/scratch.patch).
[P] Dispatcher reading (2026-11-23): the twelve `IL_POLE` lines of `rot/frozen/*.log` equal the table. The floor
of the F pole is background-led on the rotating star too (r = 0.025, 0.062). With the 1601 background the F width
is |Im| = 3e-9 to 6e-9 (Im / Re < 1e-8) and the spin difference still has the anti-damping sign and still shrinks
with the receiver (-4.3e-8 -> -6.9e-9): no radiative signal at Omega_e = 0.172. The 1601 background's own error
is not separated from the perturbation grid's. H1 and f are unchanged by the background (r = 1.000).

## Faster spins

[M] **Floor-limited.** No admitted spin exceeds the registered \(3.9\times10^{-8}\) floor in `|dIm(801)|`. The last admitted point on both receivers is .95 at Ωₑ = 0.382441028. There `dIm` is −2.3301e−8 at 401 and +1.6477e−8 at 801, a 241% change relative to 801. At .93 the predicted F seed falls inside the wet inertial band on both grids and is refused before solving.

[M] Uniform N1 at fixed central enthalpy corresponding to \(e_c=2\times10^{15}\) g cm\(^{-3}\), MDIV 41, eight rays, IL `m = 0`, (8,2). Each new 1601-node equilibrium starts from the previous ratio's saved fields, beginning with .990. Both receivers use that equilibrium's jets, with strides four and two. The direct roots use a secant in Ωₑ² for the seed Re and the preceding pole's Im. The scratch driver retains the positive wet-margin requirement and records the f control on the refusal step. `build-test/il_m0/tree/tests/qnm/test_potential_qnm.f90:144–151,213–226,327–355,401–410`, `src/perturbation/perturbation_grid_mod.f90:512–585`.

[M] `dIm` subtracts the frozen sphere on the same receiver. Each sequence of block norms is normalised by its largest block. Nodes count native \(\xi^r\) crossings on the two sampled rays. The margin uses the real projection on the wet grid. Asterisks mark seed margins where no F pole was measured.

| Axis ratio | Receiver | Ωₑ | F Re | F Im | F residual | Outer TT | B₀ / B₂ / B₄ | Nodes | Wet margin | F dIm | f pole |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| .990 | 401 | 0.171942808 | 0.7188938024 | −6.345594e−9 | 1.78e−16 | 2.719940e−3 | 1/4.773e−3/2.785e−5 | 1/0 | +0.7193622 | −4.329762e−8 | 1.6653733886 +8.263697e−4i |
| .990 | 801 | 0.171942808 | 0.7188942168 | −3.043675e−9 | 1.33e−16 | 2.721805e−3 | 1/4.772e−3/2.784e−5 | 1/0 | +0.7193632 | −6.938274e−9 | 1.6653733121 +8.263152e−4i |
| .98 | 401 | 0.242869993 | 0.7125645726 | −2.544851e−9 | 1.67e−16 | 5.395248e−3 | 1/9.636e−3/1.327e−4 | 1/0 | +0.5616573 | −3.949688e−8 | 1.6692262833 +8.331612e−4i |
| .98 | 801 | 0.242869993 | 0.7125649916 | −9.599787e−11 | 4.48e−16 | 5.396268e−3 | 1/9.636e−3/1.327e−4 | 1/0 | +0.5616583 | −3.990597e−9 | 1.6692263336 +8.331285e−4i |
| .97 | 401 | 0.297072211 | 0.7062164345 | +3.402332e−9 | 1.76e−16 | 8.022420e−3 | 1/1.457e−2/3.583e−4 | 1/0 | +0.4048611 | −3.354970e−8 | 1.6730029320 +8.398005e−4i |
| .97 | 801 | 0.297072211 | 0.7062168393 | +5.037645e−9 | 4.43e−16 | 8.023015e−3 | 1/1.457e−2/3.583e−4 | 1/0 | +0.4048620 | +1.143046e−9 | 1.6730030183 +8.397741e−4i |
| .95 | 401 | 0.382441028 | 0.6934866633 | +1.365070e−8 | 2.06e−16 | 1.313418e−2 | 1/2.467e−2/1.253e−3 | 0/0 | +0.1003319 | −2.330133e−8 | 1.6802963273 +8.525015e−4i |
| .95 | 801 | 0.382441028 | 0.6934868851 | +2.037194e−8 | 3.89e−16 | 1.313373e−2 | 1/2.467e−2/1.253e−3 | 0/0 | +0.0973206 | +1.647734e−8 | 1.6802964205 +8.524792e−4i |
| .93 | 401 | 0.451076545 | refused | — | — | — | — | — | −0.2044092* | — | 1.6871873604 +8.642812e−4i |
| .93 | 801 | 0.451076545 | refused | — | — | — | — | — | −0.2077427* | — | 1.6871874560 +8.642621e−4i |

[M] No spin passes the magnitude and receiver-change cuts for a dIm exponent fit. The log–log fit of outer TT versus Ωₑ gives 1.9694 over the four admitted spins at 801. The smallest adjacent-spin F coefficient overlap is 0.999482. B₂/B₀ rises from 0.00477 to 0.02467 without an abrupt jump, and the F–f separation grows from 0.9465 to 0.9868. These diagnostics give no indication of a near-degeneracy along the admitted sequence. Other mode branches were outside the search. [Readings](/Users/horay/ptmp/GRASS.wt/il_m0/build-test/il_m0/rot/fast/readings.out).

[M] At .95 and 801, extending the same donor to (8,3) gives ΔRe = +1.1293e−8, ΔIm = +5.0468e−10 and ΔTT = −1.8653e−8. B₆/B₀ is 6.465e−4 and the margin remains +0.0973206. The polar-most native crossing returns, changing 0/0 to 1/0. [Trial comparison](/Users/horay/ptmp/GRASS.wt/il_m0/build-test/il_m0/rot/fast/trial.out).

[P] The TT scaling is consistent with quadrupole amplitude growth. The measured F pole widths leave the damping rate unresolved before the admission limit. These checks are necessary-only. There is no independent rotating damping reference.

[M] The 1601 equilibrium estimate was 0.20 GiB and 15 s each. The measured maxima were 0.051 GiB and 0.47 s. The 15 watched jobs totalled 183.22 s wall and 180.37 s CPU, peak 1.977 GiB, with unchanged swapouts during each job. All nine receiver imports round-tripped byte for byte. No new procedures. The scratch changes extend the existing restart/export and direct-root blocks, reuse the log parser and use the existing `fitted_slope` for TT. [Setup and reuse searches](/Users/horay/ptmp/GRASS.wt/il_m0/build-test/il_m0/rot/fast/setup.txt). [Scratch patch](/Users/horay/ptmp/GRASS.wt/il_m0/build-test/il_m0/scratch.patch).
[P] Dispatcher reading (2026-11-23): raw F `IL_POLE` lines of `rot/fast/{98,97,95}-{401,801}.log` equal the table.
Registered class stands: floor-limited. IL admission ends between Omega_e 0.382 and 0.451 for F (margin +0.097
-> -0.208): the IL closure cannot follow F past roughly omega = 2 Omega.
[H] Post hoc, not a registered reading: differences between ROTATING 801 poles, which avoid the separate sphere
background, give (Im(Omega) - Im(.990)) / (Omega^4 - Omega_.990^4) = 1.131e-6, 1.169e-6, 1.141e-6 at Omega_e 0.243,
0.297, 0.382 (401: 1.46e-6, 1.41e-6, 0.97e-6). Four points, two free numbers, one grid: suggestive of
Im = c Omega^4 with c ~ 1.1e-6 plus a per-background offset of about -4e-9; not established.

## Omega^4 test

[M] **P predicted. G inconclusive.** Both new 801-node widths met their prediction tolerances. The five stride-one coefficients are positive and average 1.120275e−6, 2.33% below 1.147e−6. Their max/min of 1.20150 exceeds the 1.15 confirmation cut and lies below the 1.5 refutation cut. [Registered readings](/Users/horay/ptmp/GRASS.wt/il_m0/build-test/il_m0/rot/o4/classifications.txt).

[M] Uniform N1, fixed central enthalpy corresponding to \(e_c=2\times10^{15}\) g cm\(^{-3}\), MDIV 41, eight rays, IL \(m=0\), (8,2), direct F roots. All backgrounds have 1601 nodes. The .985 and .96 donors start from .990 and .97 respectively. Receivers use the same archived fields and stride-two or stride-one donor jets. The 1601 solves start from the same-donor 801 pole. [Grid](/Users/horay/ptmp/GRASS.wt/il_m0/src/perturbation/perturbation_grid_mod.f90:512) and [scratch root driver](/Users/horay/ptmp/GRASS.wt/il_m0/build-test/il_m0/tree/tests/qnm/test_potential_qnm.f90:330).

[M] The predictions used \(a=-4.046209658\times10^{-9}\) from the unrounded .990 anchor and the registered \(c=1.147\times10^{-6}\). Both predictions were logged before either new pole solve. [Prediction log](/Users/horay/ptmp/GRASS.wt/il_m0/build-test/il_m0/rot/o4/predictions.log).

| Axis ratio | Predicted Im | Measured − predicted | Tolerance |
|---:|---:|---:|---:|
| .985 | −1.795884e−9 | −1.964517e−10 | 1.187169e−9 |
| .96 | +1.174882e−8 | +7.840214e−10 | 3.218874e−9 |

[M] Paired entries are 801 / 1601. ΔIm is Im₁₆₀₁ − Im₈₀₁. Each node pair counts native \(\xi^r\) crossings on the two sampled rays. The wet margin uses Re ω. The \(c_i\) are relative to .990 at 1601. [Full precision results](/Users/horay/ptmp/GRASS.wt/il_m0/build-test/il_m0/rot/o4/poles.tsv).

| Axis ratio | Ωₑ | Re | Im₈₀₁ | Im₁₆₀₁ | ΔIm | Reduced residual | Nodes 801 → 1601 | Wet margin | \(c_i\) at 1601 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| .990 | 0.171942808 | 0.7188942168 / 0.7188938226 | −3.043675e−9 | −1.414312e−9 | +1.629363e−9 | 1.33e−16 / 7.11e−16 | 1/0 → 4/3 | 0.7193632 / 0.7193622 | — |
| .985 | 0.210460457 | 0.7157323145 / 0.7157319027 | −1.992335e−9 | −3.407063e−10 | +1.651629e−9 | 1.30e−15 / 2.12e−16 | 1/0 → 4/3 | 0.6404028 / 0.6404018 | 9.868845e−7 |
| .98 | 0.242869993 | 0.7125649916 / 0.7125645782 | −9.599787e−11 | +1.459606e−9 | +1.555604e−9 | 4.48e−16 / 7.84e−16 | 1/0 → 4/3 | 0.5616583 / 0.5616573 | 1.103113e−6 |
| .97 | 0.297072211 | 0.7062168393 / 0.7062164302 | +5.037645e−9 | +6.658456e−9 | +1.620811e−9 | 4.43e−16 / 1.09e−15 | 1/0 → 4/3 | 0.4048620 / 0.4048610 | 1.167539e−6 |
| .96 | 0.342562048 | 0.6998554026 / 0.6998549498 | +1.253284e−8 | +1.387783e−8 | +1.344991e−9 | 2.83e−16 / 5.09e−16 | 0/0 → 4/3 | 0.2518856 / 0.2504677 | 1.185742e−6 |
| .95 | 0.382441028 | 0.6934868851 / 0.6934864000 | +2.037194e−8 | +2.234784e−8 | +1.975899e−9 | 3.89e−16 / 7.81e−16 | 0/0 → 3/3 | 0.0973206 / 0.0958273 | 1.158097e−6 |

[M] Unweighted fits of signed Im to \(a+c\Omega_e^p\), with one spin omitted at a time for the \(p\) ranges. Quartic \(a\) uses the .990 anchor and the mean of the five \(c_i\) at each receiver. [Fits and omission results](/Users/horay/ptmp/GRASS.wt/il_m0/build-test/il_m0/rot/o4/fit.log).

| Receiver | Free \(p\) | Leave-one-out \(p\) | Free-fit \(a\) | Quartic \(a\) |
|---:|---:|---:|---:|---:|
| 801 | 3.72833 | 3.53957–4.25166 | −4.558777e−9 | −4.025340e−9 |
| 1601 | 3.89282 | 3.76445–4.16719 | −2.698919e−9 | −2.393488e−9 |

[M] Every direct root converged at positive wet margin. The smallest 801-to-1601 coefficient overlap is 0.9999999999998, with \(\ell=0\) dominant throughout. Native node counts remain resolution dependent. Both rays show a first-shell crossing on every stride-one solve. These are necessary-only checks on one EOS, without an independent rotating damping reference.

[M] The six stride-one solves used 191.10 s wall and 188.99 s CPU, with peak RSS 3.566 GiB against a 5.0 GiB estimate. Swapouts were unchanged and all eight new receiver imports matched byte for byte. The scratch fit uses cheb_std_base and brent_core through new fit_power, profile and derivative procedures. The R and MATLAB fit attempts exited at startup. [Setup, reuse searches and logs](/Users/horay/ptmp/GRASS.wt/il_m0/build-test/il_m0/rot/o4/).
[P] Dispatcher reading (2026-11-23): the six receiver-1601 `IL_POLE` lines of `rot/o4/*-1601.log` equal the table.
Registered readings stand: P predicted, G inconclusive (spread 1.20 against the 1.15 cut; without the .985 point,
whose rotational change is only 1.1e-9, the four c_i span 1.103e-6 to 1.186e-6). The 801 -> 1601 change is a
nearly uniform +1.3e-9 to +2.0e-9, i.e. it moves the offset a, not the slope (mean c 1.147e-6 -> 1.120e-6).
Consistent with Im(F) = a + c Omega_e^4, c = 1.1e-6 to 1.2e-6 on N1 up to Omega_e 0.38, with a background- and
grid-dependent offset a of -2e-9 to -4e-9; not confirmed by the registered bar, and no independent reference.

## Inside the band

[M] **Hybrid / cluster.** The complex continuation reaches .93 on both grids. The relative Re change is 4.5053e−4 against 1e−5 and the Im change is 9.5150e−5 against 2.8970e−5. The minimum adjacent-spin overlap is 0.999027 and the .93 cross-grid overlap is 0.999556. Other radial candidates lie inside the registered frequency window on both grids. The tracked 801 Im is 2,222 times the isolated GW prediction of +4.3456e−8. The screen leaves the 27–56 h unified build on hold. [Cuts](/Users/horay/ptmp/GRASS.wt/il_m0/build-test/il_m0/rot/band/cuts.txt).

[M] Uniform N1 at fixed central enthalpy, MDIV 41, eight rays, IL \(m=0\) (8,2). Each new 1601-node donor starts from the preceding ratio, beginning at .95. Receivers 401 and 801 share each donor. Seeds extrapolate Re in \(\Omega_e^2\) and carry the preceding Im. The scratch driver bypasses its real-projection refusal for these runs. The pencil uses the landed admission for finite nonreal \(s\). [Landed admission](/Users/horay/ptmp/GRASS.wt/il_m0/src/qnm/potential/potential_closure_mod.f90:207) and [scratch driver](/Users/horay/ptmp/GRASS.wt/il_m0/build-test/il_m0/tree/tests/qnm/test_potential_qnm.f90:337).

[M] **T.** Harmonic block norms \(B_0/B_2/B_4\) are relative to the largest block. Overlaps use normalized complex trial coefficients. Wet counts give inside/total, native then quadrature, with \((u^t\operatorname{Re}\omega)^2<\kappa^2\) defining inside. The margin is the landed minimum over those two sets. The adjacent overlaps stayed above 0.99, so no intermediate ratios were needed. [Tracking data](/Users/horay/ptmp/GRASS.wt/il_m0/build-test/il_m0/rot/band/T.tsv).

| Axis | Grid | Ωₑ | Re | Im | Reduced residual / last step | Blocks | Native nodes | Adjacent / cross-grid overlap | Wet inside/total (native, quad) | Landed margin |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| .945 | 401 | 0.400803889 | 0.6903017134 | +1.861651e-08 | 3.23e-16 / 7.34e-13 | 1/0.027256/0.00150953 | 0/0 | 0.99996419 / 1.00000000 | 0/1572, 0/3208 | 7.31824e-01 |
| .945 | 801 | 0.400803889 | 0.6903020662 | +2.583252e-08 | 2.99e-16 / 6.48e-13 | 1/0.0272558/0.00150936 | 0/0 | 0.99996419 / 1.00000000 | 0/3151, 0/6408 | 7.31824e-01 |
| .94 | 401 | 0.418298981 | 0.6870898398 | -5.276098e-07 | 3.16e-16 / 2.55e-12 | 1/0.0298749/0.00160193 | 0/0 | 0.99996725 / 0.99999915 | 12/1571, 89/3208 | 2.34620e-05 |
| .94 | 801 | 0.418298981 | 0.6870897002 | -4.448861e-07 | 5.51e-16 / 4.40e-11 | 1/0.0298545/0.00169712 | 0/0 | 0.99996638 / 0.99999915 | 24/3145, 178/6408 | 1.97805e-05 |
| .935 | 401 | 0.435028779 | 0.6840479319 | +2.222239e-06 | 2.35e-16 / 3.01e-12 | 1/0.032589/0.00317049 | 3/0 | 0.99978344 / 0.99996561 | 36/1568, 188/3208 | 4.32245e-05 |
| .935 | 801 | 0.435028779 | 0.6839197553 | +1.272612e-04 | 4.75e-16 / 6.53e-13 | 1/0.0325573/0.00310939 | 1/0 | 0.99979776 / 0.99996561 | 71/3140, 375/6408 | 2.46966e-03 |
| .93 | 401 | 0.451076545 | 0.6810956486 | +1.417921e-06 | 3.55e-16 / 5.61e-12 | 1/0.0358905/0.000856206 | 0/0 | 0.99927483 / 0.99955588 | 63/1567, 280/3208 | 1.77106e-05 |
| .93 | 801 | 0.451076545 | 0.6807889300 | +9.656773e-05 | 2.61e-16 / 5.14e-12 | 1/0.035819/0.00238097 | 0/0 | 0.99902688 / 0.99955588 | 126/3137, 561/6408 | 1.20202e-03 |

[M] **N.** All 18 seeds converged on 401, giving five distinct roots at relative complex deduplication tolerance \(10^{-8}\). Every one is \(l=0\)-dominant. All five repeats converged on 801, where N03 and N15 reached the same root. The registered window contains one other radial root on 401 and three on 801. [Neighbour seeds and roots](/Users/horay/ptmp/GRASS.wt/il_m0/build-test/il_m0/rot/band/N.tsv).

| Case | Re | Im | Reduced residual | Blocks | Overlap with tracked F |
|---|---:|---:|---:|---:|---:|
| N01-401 | 0.6801945838 | -3.095487e-04 | 1.76e-16 | 1/0.0353536/0.00243058 | 0.99954235 |
| N03-401 | 0.6810956486 | +1.417921e-06 | 1.87e-16 | 1/0.0358905/0.000856206 | 1.00000000 |
| N04-401 | 0.6817879007 | +3.805623e-07 | 1.47e-16 | 1/0.0354056/0.00736627 | 0.99959616 |
| N10-401 | 0.6801922842 | +3.078381e-04 | 2.71e-16 | 1/0.0353514/0.00242855 | 0.99955566 |
| N15-401 | 0.6808891810 | +3.832361e-05 | 2.54e-16 | 1/0.0376376/0.00635833 | 0.99659984 |
| N01-801 | 0.6802264407 | -1.276122e-04 | 2.04e-16 | 1/0.0353395/0.00238862 | 0.99857283 |
| N03-801 | 0.6809761678 | +9.095933e-05 | 3.21e-16 | 1/0.0357576/0.00240967 | 0.99995837 |
| N04-801 | 0.6817890409 | +7.243261e-09 | 1.90e-16 | 1/0.115626/0.0466411 | 0.84858128 |
| N10-801 | 0.6802250283 | +1.259164e-04 | 3.82e-16 | 1/0.0353348/0.00239052 | 0.99998480 |

[M] **S at .93, 401.** The three seeds per trial use the tracked pole and Re offsets of ±1e−4 relative with +1e−6 added to Im. The table gives the centred-seed pole, the three-seed Im spread \(R\), and the absolute Im change relative to the tracked (8,2) width. All nine solves converged. [Sensitivity data](/Users/horay/ptmp/GRASS.wt/il_m0/build-test/il_m0/rot/band/S.tsv).

| Trials | Re | Im | Reduced residual | \(R\) | Relative Im change |
|---|---:|---:|---:|---:|---:|
| (8,2) | 0.6810956486 | +1.417920868e−6 | 2.77e−16 | 1.405e−14 | 2.24e−7% |
| (8,3) | 0.6810386293 | +9.857330939e−7 | 2.29e−16 | 4.115e−14 | 30.48% |
| (10,2) | 0.6807513530 | +7.729397821e−5 | 2.19e−16 | 6.189e−13 | 5,351% |

[M] The 46 watched jobs used 682.41 s wall and 674.30 s CPU, including one pre-solve dispatch retry. Peak RSS was 1.793 GiB and swapouts were unchanged within each job. All 40 receiver imports round-tripped byte for byte. HEAD 1bfb72201f94c56b5c2777de4ce02c3ada50f004. The scratch driver adds no Fortran procedures. [Setup and reuse searches](/Users/horay/ptmp/GRASS.wt/il_m0/build-test/il_m0/rot/band/setup.txt) and [scratch patch](/Users/horay/ptmp/GRASS.wt/il_m0/build-test/il_m0/scratch.patch).

[P] These are necessary-only checks, without an independent rotating damping reference. Continuum isolation and attribution of the width remain open.
[P] Dispatcher reading (2026-11-23): raw F `IL_POLE` lines of `rot/band/{945,94,935,93}-801.log`, `93-401.log` equal
the table. Registered class stands: hybrid / cluster. Just outside the band (.945, no wet point inside) the 801
width +2.583e-8 equals the earlier fit's prediction -4.03e-9 + 1.147e-6 Omega_e^4 = +2.557e-8 to 1 %. With the
first wet points inside the band (.94, 24 of 3145 nodes) Im becomes -4.4e-7, then +1.3e-4 (.935) and +9.7e-5 (.93)
at 801 against +2.2e-6 and +1.4e-6 at 401; neighbours at .93 have Im from -3.1e-4 to +3.1e-4 with overlap
> 0.996 with the tracked root; (10,2) changes Im 54-fold. Root-solve spread is 1e-14 to 6e-13, so this is the
discretisation, not the solver. By the Schur identity of `qnm_m0_unified_design.md` the velocity-unknown form
has these same complex poles at the same mesh. Not shown: that no isolated F exists in the continuum problem.
