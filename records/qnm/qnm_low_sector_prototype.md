# Forced spherical monopole prototype

[M] **Decision test.** A GO required the reversed time–radial metric sign to give more than 100 times the B2 bar. At 201 nodes and ω=1 it gave **12.43 times on N1 and 3.80 times on SLy_SRq**. Both were checked with the full weak Euler return. **NO-GO for designing rotating couplings on this evidence.** B1–B5 and B6b passed throughout. The sole failed requirement was the sensitivity of the 201-node wrong-sign control. `logs/low-{n1,sly}-201.log:73`.

[M] Detached HEAD `b2db74e7007b936116f9a2283f3a87be47c44413`. The note is uncommitted at `records/qnm/qnm_low_sector_prototype.md`. Scratch paths are relative to `build-test/lorenz_im/`. All tables contain measurements. SLy denotes SLy_SRq. The native 401-node radial action reproduced N1 F/H1 **0.7251487019698616 / 3.573517695031033** and SLy F/H1 **1.405121578145833 / 5.204615313583124** before forcing. The largest relative difference in Re ω was 3.16e−16. Complex QZ gave |Im ω|≤1.52e−15. `bash locked.sh low-known bash ../low/known-job.sh`, `logs/low-known.log:9–22`.

[M] Both spheres had central density 2×10¹⁵ g/cm³, MDIV 41, eight rays and nine radial columns, trials (8,0). Each star supplied one frozen 801-node donor, its 801-point fitted fluid quadrature per ray, and the same action eigenvectors at all three receiver resolutions. The fixed F/H1 frequencies were 0.725182039640032 / 3.573421094478675 and 1.405173592515923 / 5.204583620487677. M denotes the independent manufactured forcing at ω=1. `low/driver.f90:43–65,94–126`, `low/low_ritz.f90:21–51,61–73`, `logs/low-{n1,sly}-201.log:9–15`.

[P] Write ℓ=δΛ, v=δν, H=e+p, and X for the material displacement in areal radius R. The tr momentum and rr pressure constraints give ℓ=−4πR exp(2Λ)HX and v′=(2ν′+1/R)ℓ+4πR exp(2Λ)δp. Compression gives Δp=−Hcₛ²[X′+(2/R+Λ′)X+ℓ]. Regularity sets ℓ(0)=0. The EOS tail gives zero material traction at the surface for finite strain. In vacuum ℓ=v′=0, so the outer lapse anchor extends to infinity. The discrete solve uses cell midpoints for both constraints, integrates v inward and interpolates ℓ linearly in R² to the nodes. `low/mesh.f90:67–147`, `low/compression.f90:5–10`, `src/core/eos_mod.f90:145–160,639–652`.

[P] M prescribes compact, piecewise-analytic profiles with five continuous derivatives for ℓ★, v★ and X★. Its total source is δG[ℓ★,v★]/8π, with the external stress supplying the difference from the prescribed fluid. The linearised Bianchi identity ensures conservation about the total background stress G[g₀]/8π, including the connection variation. The source uses analytic areal derivatives. The residual independently varies the four-dimensional Ricci tensor, its trace and the metric factor. `low/physical_rows.f90:18–36,58–104,146–180`, `low/source-note.md:17–34`.

## Charge, rank and compression

[M] These values apply to F, H1 and M separately. Maximum vacuum fixed-areal charge divided by the interior scale was **zero in all 18 responses**. The scale was the peak sum of the absolute metric and material-shell mass contributions on 0.05<r/rₑ<0.95. The vacuum maxima covered 46, 91 and 181 shells on 1.1<r/rₑ<3. The table gives the pure-gauge control gₘ used in B1 (bar 100gₘ). The independent unit-mass control had absolute error 1.11e−16 throughout. `low/response.f90:65–90`, `low/gauge_controls.f90:132–152`, `logs/low-{n1,sly}-{201,401,801}.log:17,31–35,37,51–55,56,71–75`.

[M] The anchored dimension is 2n−1. Releasing its last row removed one singular direction on every grid and gave σmin/σmax=0. For B6b the supplied metric strain had nonzero c and independently known Δp and Δe. Dropping c gave error **1** in the combined, pressure and energy returns throughout. The table gives the corresponding correct errors. `low/mesh.f90:122–148`, `low/gauge_controls.f90:90–125`, same logs at lines 15 and 34.

| Star | n | gₘ | Rank anchored/free | Anchored σmin/σmax | Combined error | Pressure error | Energy error |
|---|---:|---:|---:|---:|---:|---:|---:|
| N1 | 201 | 4.877e-12 | 401/400 | 0.002858 | 4.999e-7 | 4.891e-7 | 2.949e-7 |
| N1 | 401 | 4.877e-12 | 801/800 | 0.001453 | 7.36e-9 | 7.17e-9 | 5.253e-9 |
| N1 | 801 | 4.877e-12 | 1601/1600 | 0.0007329 | 3.036e-12 | 2.89e-12 | 2.446e-12 |
| SLy | 201 | 1.097e-11 | 401/400 | 0.002857 | 1.358e-6 | 1.339e-6 | 6.944e-7 |
| SLy | 401 | 1.097e-11 | 801/800 | 0.001453 | 2.128e-8 | 2.103e-8 | 1.326e-8 |
| SLy | 801 | 1.105e-11 | 1601/1600 | 0.0007328 | 7.522e-12 | 7.382e-12 | 5.541e-12 |

## Gauge work and pole widths

[P] For two nine-row work vectors A,B, the absolute numerator U=‖Im(A+B)‖₂ and the calibrated measure C=U/(‖A‖₂+‖B‖₂). A nonzero temporal Lie-field cancellation supplies C₀. A spatial Lie metric with hₜᵣ≠0 and the compensating fluid displacement supplies Cg. B2 requires Cg≤100C₀. Reversing only the symmetric time–radial entries gives Cf, for which B6a requires Cf>10⁴C₀. The pole estimate is δω=μ/(2ω) from Sx=μGx with S′=−2ωG. The full complex nine-column weak operator enters that estimate. `low/gauge_controls.f90:48–89,112–129,175–182`, `low/response.f90:8–39,117–133`.

[M] All 18 correct gauge tests passed B2 and all 12 mode widths passed B3, |Im δω|≤10⁻¹²|ω|. F, H1 and M label the frequency of the same manufactured gauge test. It exercises the metric transfer and weak Euler return directly. U₀ and Ug are its calibration and forcing numerators. The largest relative width was 1.33e−15. The imaginary work along every input mode was zero. M also returned zero imaginary work in the nine-row work vector, with nonzero real norm 0.02209 on N1 and 0.03922 on SLy. `logs/low-{n1,sly}-{201,401,801}.log:16,33,36,53,73`, `logs/low-report-{n1,sly}-{201,401,801}.log:15`.

| Star | n | Frequency | U₀ / Ug | C₀ | Cg | Cf | B6a | Signed Im δω |
|---|---:|---|---:|---:|---:|---:|---|---:|
| N1 | 201 | F | 2.379e-6 / 1.451e-5 | 2.63e-5 | 9.316e-6 | 0.01719 | **miss** | 2.068e-18 |
| N1 | 201 | H1 | 1.172e-5 / 1.457e-5 | 2.63e-5 | 1.133e-5 | 0.395 | pass | -4.948e-16 |
| N1 | 201 | M | 3.28e-6 / 1.452e-5 | 2.63e-5 | 9.405e-6 | 0.03268 | **miss** | — |
| N1 | 401 | F | 5.194e-8 / 2.779e-7 | 5.743e-7 | 1.784e-7 | 0.01719 | pass | 0 |
| N1 | 401 | H1 | 2.56e-7 / 2.769e-7 | 5.743e-7 | 2.154e-7 | 0.395 | pass | 0 |
| N1 | 401 | M | 7.163e-8 / 2.779e-7 | 5.743e-7 | 1.8e-7 | 0.03268 | pass | — |
| N1 | 801 | F | 1.499e-10 / 1.403e-10 | 1.657e-9 | 9.005e-11 | 0.01719 | pass | 0 |
| N1 | 801 | H1 | 7.387e-10 / 1.407e-10 | 1.657e-9 | 1.095e-10 | 0.395 | pass | 0 |
| N1 | 801 | M | 2.067e-10 / 1.403e-10 | 1.657e-9 | 9.09e-11 | 0.03268 | pass | — |
| SLy | 201 | F | 6.503e-6 / 8.237e-5 | 5.502e-5 | 2.812e-5 | 0.04124 | **miss** | -9.39e-16 |
| SLy | 201 | H1 | 2.408e-5 / 8.253e-5 | 5.502e-5 | 3.615e-5 | 0.5156 | **miss** | -1.335e-16 |
| SLy | 201 | M | 4.628e-6 / 8.237e-5 | 5.502e-5 | 2.775e-5 | 0.0209 | **miss** | — |
| SLy | 401 | F | 1.457e-7 / 1.582e-6 | 1.233e-6 | 5.402e-7 | 0.04124 | pass | 4.601e-16 |
| SLy | 401 | H1 | 5.396e-7 / 1.58e-6 | 1.233e-6 | 6.92e-7 | 0.5156 | pass | -4.849e-16 |
| SLy | 401 | M | 1.037e-7 / 1.582e-6 | 1.233e-6 | 5.331e-7 | 0.02089 | pass | — |
| SLy | 801 | F | 5.995e-11 / 7.534e-10 | 5.072e-10 | 2.572e-10 | 0.04124 | pass | -1.875e-15 |
| SLy | 801 | H1 | 2.22e-10 / 7.542e-10 | 5.072e-10 | 3.304e-10 | 0.5156 | pass | -3.883e-16 |
| SLy | 801 | M | 4.266e-11 / 7.534e-10 | 5.072e-10 | 2.538e-10 | 0.02089 | pass | — |

[M] At 201 nodes Cf divided by the B2 bar was **6.54, 150.21, 12.43** on N1 and **7.50, 93.71, 3.80** on SLy (F, H1, M). The flipped sign exceeded the ordinary B2 bar in every case. Five missed the required factor of 100. The flipped signals changed by less than 0.01% from 201 to 801 while C₀ fell by more than four orders on both stars. All twelve finer-grid B6a measurements passed. `logs/low-{n1,sly}-{201,401,801}.log:33,53,73`.

## Physical Einstein and Lorenz residuals

[M] F and H1 entries are raw maxima of |δG−8πδT| in the fixed background orthonormal frame. M entries are B4 maxima after source subtraction, divided by the largest individual row term or prescribed source on the common donor. All include centre, surface and vacuum. The last columns give the separate absolute maxima of the covector components $C_t$ and $C_R$ in areal radius. For the reconstructed metric the Lorenz vector has regular central parity and vanishes at s=0.75. A five-node derivative checks the seven-node solve. For the compact pure gauge, its inverse is recovered from the angular, time–time and mixed metric components. `low/physical_rows.f90:126–210`, `low/lorenz_transform.f90:24–88,99–134`, `low/report_fields.f90:59–105`, `logs/low-*.log` lines labelled `B4_ROW`, `LORENZ_COV` (zone 6) and `PURE_GAUGE_LORENZ`.

| Star | n | Field | tt | tr | rr | θθ | Transformed $C_t$ / $C_R$ | Pure gauge $C_t$ / $C_R$ |
|---|---:|---|---:|---:|---:|---:|---:|---:|
| N1 | 201 | F | 498 | 1.47 | 15.27 | 327.9 | 0.03577 / 6.386 | 1.37e-14 / 4.312e-13 |
| N1 | 201 | H1 | 1634 | 21.92 | 27.83 | 1057 | 0.4901 / 20.24 | 9.993e-14 / 4.318e-13 |
| N1 | 201 | M | 0.003005 | 0.001677 | 0.000689 | 0.001321 | 2.66e-6 / 0.0001009 | 1.86e-15 / 4.312e-13 |
| N1 | 401 | F | 1751 | 0.7313 | 7.598 | 329.5 | 0.0182 / 6.349 | 2.723e-14 / 1.218e-12 |
| N1 | 401 | H1 | 1601 | 11.14 | 13.97 | 1051 | 0.245 / 20.11 | 2.084e-13 / 1.218e-12 |
| N1 | 401 | M | 0.0007469 | 0.0004206 | 0.0001747 | 0.0003322 | 1.463e-6 / 0.0001624 | 2.563e-15 / 1.218e-12 |
| N1 | 801 | F | 9119 | 0.3647 | 3.676 | 330.3 | 0.009692 / 6.333 | 5.807e-14 / 2.441e-12 |
| N1 | 801 | H1 | 6684 | 5.616 | 6.786 | 1049 | 0.1228 / 20.04 | 4.386e-13 / 2.441e-12 |
| N1 | 801 | M | 0.0001865 | 0.0001052 | 4.389e-5 | 8.312e-5 | 1.065e-6 / 0.0003327 | 2.563e-15 / 2.441e-12 |
| SLy | 201 | F | 2153 | 13.71 | 70.51 | 5581 | 0.5953 / 78.2 | 2.502e-14 / 4.555e-13 |
| SLy | 201 | H1 | 4403 | 101.6 | 136.9 | 1.09e+4 | 3.295 / 150.3 | 1.02e-13 / 4.592e-13 |
| SLy | 201 | M | 0.003254 | 0.001827 | 0.000751 | 0.00149 | 2.056e-5 / 0.0001289 | 2.264e-15 / 4.555e-13 |
| SLy | 401 | F | 2683 | 3.97 | 32.73 | 4828 | 0.2615 / 77.85 | 4.892e-14 / 1.341e-12 |
| SLy | 401 | H1 | 2122 | 30.21 | 67.41 | 1.015e+4 | 1.594 / 163.3 | 2.026e-13 / 1.337e-12 |
| SLy | 401 | M | 0.0008073 | 0.0004588 | 0.0001909 | 0.0003755 | 8.255e-6 / 0.0001584 | 2.264e-15 / 1.341e-12 |
| SLy | 801 | F | 1.608e+4 | 1.445 | 6.814 | 1008 | 0.111 / 55.52 | 1.363e-13 / 2.705e-12 |
| SLy | 801 | H1 | 1.104e+4 | 10.21 | 15.05 | 2434 | 0.6464 / 112.5 | 4.102e-13 / 2.705e-12 |
| SLy | 801 | M | 0.0002015 | 0.0001147 | 4.798e-5 | 9.395e-5 | 3.442e-6 / 0.0003182 | 2.264e-15 / 2.705e-12 |

[M] B4 orders in (tt,tr,rr,θθ) order were **(2.009,1.995,1.979,1.991)** and **(2.002,2.000,1.993,1.999)** on N1, **(2.011,1.994,1.976,1.989)** and **(2.002,2.000,1.993,1.999)** on SLy. Every row decreased twice. The minimum N1 order exceeded 1.8 by 0.179. Independent exact metric jets agreed with the prescribed source within 3.80e−12 of a row scale. Reversing that source gave 2.000 in every row. `logs/low-orders.txt:1–4`, `logs/low-{n1,sly}-801.log:57`.

[P] For a perturbation satisfying tt, tr and rr on a TOV background, the angular Einstein defect equals 4πR times the primitive radial Euler defect. The radial divergence of the remaining angular defect is −2δEθθ/R, and the perturbed matter divergence contributes −8π Euler. A Ritz eigenvector enforces the nine tested moments and can retain a local Euler defect. `low/source-note.md:56–59`, `wolfram/low_angular_euler.wls:6–19`. The Euler/action identity is in repository `wolfram/egal_m0_general_omega.wl:242–252`.

[M] On the fixed donor, seven-node estimates of the input’s maximum 4πR|Euler| on 0.05<r/rₑ<0.95 were **0.01833 / 0.1177** for N1 F/H1 and **6.008 / 52.20** for SLy F/H1. Five-node estimates were 0.01677 / 0.1156 and 6.008 / 52.20. Relative action residuals were 1.58e−15 / 7.36e−15 and 6.07e−14 / 4.29e−15. All 801-node mode tt maxima occurred at the centre, and all 12 angular maxima occurred at the surface. These endpoint maxima lie outside the interior trial-defect measurement. `low/low_ritz.f90:74–89`, `logs/low-{n1,sly}-{201,401,801}.log:10,12,19–22,39–42`.

[H] The local Euler defect of the prescribed finite-trial shape persists when only the receiver grid changes. Its numerical estimate also contains donor differentiation error. The measurements do not determine its fraction of a surface maximum or assign the central tt residual to a particular donor derivative. The finite-domain Lorenz test likewise gives no outgoing gauge condition at infinity.

## Reproduction and scope

[M] From the scratch directory the commands were `bash locked.sh low-known bash ../low/known-job.sh`, `ruby low/run-prototype.rb`, and `bash low/report-jobs.sh`. Each job held the suite lock and used single-threaded BLAS, the 10 GiB watchdog and `/usr/bin/time -l`. Wall ranges are per job. Peak RSS is the largest in each class. All jobs exited zero. `locked.sh:6–40`, `logs/low-*.meta`, `logs/low-*.log`.

| [M] Job class | Jobs | Wall (s) | Peak RSS (MiB) |
|---|---:|---:|---:|
| Known-answer build and two-star replay | 1 | 1.42 | 77.53 |
| Prototype compile | 1 | 3.03 | 86.77 |
| Forced source and return | 6 | 0.59–1.55 | 59.53 |
| Additional field diagnostic compile | 1 | 1.86 | 78.30 |
| Off-shell work and inverse-gauge diagnostics | 6 | 0.42–1.41 | 58.20 |

[M] Production source was unchanged. All new bodies are scratch diagnostics. Source search used `rg -n -i 'Chandrasekhar|radial_action|displacement_projection|pure_gauge_metric|solve_band_system|linearized_ricci' src records/qnm`. `low_ritz` extends `ritz.f90:1` to return vectors. `sample_low`, `source_columns`, `low_material_return` and `low_reconstruct` extend the constrained formula to arbitrary prescribed sources, nested grids and an explicit rank test (nearest archived surface-quadrature closure, `records/qnm/qnm_l0_closure_repro.md:43–49`). `weak_return`, `measure_fields`, `forced_grid`, `gauge_controls` and `report_fields` call the native weak projection or extend the mass/work probes (`src/qnm/quasiradial/displacement_qnm_mod.f90:337,449,463`, `charge.f90:62–84`, `work_grouped.f90:117–141`).

[M] `low_manufactured_profiles` and `low_einstein_rows` supply the analytic source and full-domain comparison around the existing Ricci body (`src/qnm/qnm_metric_rows_mod.f90:21`, `src/perturbation/stationary_metric_mod.f90:480`). `lorenz_transform` applies the archived two-component vector equation on the frozen donor’s finite collar using the existing band solve (`low/lorenz-note.md:3–12`, `src/perturbation/perturbation_grid_mod.f90:660`). Dispatcher scripts awaiting replay are `wolfram/low_lorenz.wls` (45 s) and `wolfram/low_angular_euler.wls` (15 s).

[M] **NO-GO for rotating design under the registered bars.** For the measured ω=1 flipped responses, passing B6a at 201 would require C₀ below 3.268e−6 on N1 and 2.090e−6 on SLy. The measured values were 2.630e−5 and 5.502e−5. Exact discrete reciprocity remains unverified. The weak stiffness had relative transpose skew 1.74e−5 on N1 and 3.27e−5 on SLy even at 801. Rotating source/return couplings, radiative flux and removal of the rotating additive floor were outside this experiment. `logs/low-{n1,sly}-801.log:16,36`.
