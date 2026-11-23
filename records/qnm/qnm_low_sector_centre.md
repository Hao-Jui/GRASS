# Why the spherical monopole residual peaks at the centre and surface

[M] A large 801-node central residual after subtracting the background-curvature term, or a large N1 surface angular residual with analytic constraint derivatives, would falsify this diagnosis. Both were checked. **The centre and surface peaks have different causes.** The largest central remainder across F, H1 and both stars is **0.03345**, against raw magnitudes **6684–16079**. At the N1 surface the F angular residual changes from **330.329 to −5.86×10⁻¹¹**. The central peak measures the frozen donor’s failure of the background Einstein constraint. The surface peak measures a derivative of the reconstructed field. `centre/centre_terms.tsv:5–12`, `centre/analytic.tsv:5–6`, `centre/edge.tsv:5–6`.

[M] Detached HEAD `b2db74e7007b936116f9a2283f3a87be47c44413`. [Uncommitted note](/Users/horay/ptmp/GRASS.wt/lorenz_im/records/qnm/qnm_low_sector_centre.md). Scratch paths below are relative to `build-test/lorenz_im/`. Both spherical 801-node donors have central density 2×10¹⁵ g/cm³, MDIV 41 and eight rays. The receiver takes every fourth, second or first donor node. The nine-column replay recovered the mass-normalised F/H1 vectors by cofactors at the archived frequencies, then evaluated the original midpoint sums without a new equilibrium, frequency or metric solve. All 48 global maxima matched their recorded locations and magnitudes within 7.57×10⁻⁸ relative. Largest relative Ritz defect was 1.72×10⁻¹⁴. `centre/driver.f90:43–65,94–124`, `centre/action.f90:63–108`, `centre/probe.f90:13–32`, `centre/replay.log:1`.

[H] Before the profiles, the four predictions were growth in perturbation derivatives (C1), a persistent local Euler defect sensitive to trial count (C2), growth in the term proportional to donor curvature (C3), and a change when the manufactured field excites the endpoints (C4). Predictions for each subsequent observation were recorded before its run. `centre/plan.md:5–11`.

## Centre

[P] Write ℓ=δΛ, v=δν, H=e+p, and use areal radius R. For a regular expansion ℓ=ℓ₂R²+…, Λ=Λ₂R²+…, the signed covariant tt residual in the fixed orthonormal frame is **(6ℓ₂−8πδe₀)+12v₀(Λ₂−4πe₀/3)**. This follows by expanding δm=R exp(−2Λ)ℓ and m=R[1−exp(−2Λ)]/2. Away from zero the two terms are 2δm′/R²−8πδe and 2v(R)[2m′/R²−8πe]. For X=X₁R+…, the momentum constraint gives ℓ₂=−4πH₀X₁ and compression gives δe₀=−3H₀X₁. Their central contributions cancel for any regular trial, independently of the Euler eigenvalue. `low/physical_rows.f90:59–72,186–205`, `low/mesh.f90:51–59,76–98`.

[M] **The quoted N1 F maxima move.** At 201 the maximum 498.04 is at the last wet node. At 401 it is 1751.44 at the first off-centre node, with signed mass and background terms +0.01015 and −1751.447. At 801 it is 9119.28 at the origin, 1.0357 of the row scale. The actual origin sequence is **181.10, 0.05918, 9119.28**. Both stars’ H1 maxima at 401 are near the surface. All four 801 tt maxima are at the origin. `centre/argmax.txt:1–12`, `logs/centre-profile-n1-401-9.log:23`, `logs/centre-profile-n1-801-9.log:69`.

[M] The five-node R² derivative of log B, B=exp Λ, samples different frozen jets as the receiver refines. Fitted Λ₂ is **8.6840, 8.37760, 23.8364** on N1 and **8.6987, 9.3862, 26.4920** on SLy_SRq. The density constraint gives **8.37758** on both. At 801 the perturbation remainders in F/H1 order are −0.03345/+0.00974 on N1 and −0.02840/−0.00366 on SLy. At the N1 401 origin the background terms are only +0.00873/−0.00640. Thus C3 explains the growing *maximum* without an origin power law or a singular trial. `low/physical_rows.f90:186–202`, `centre/center.tsv:2–13`, `centre/centre_terms.tsv:1–12`.

[P] The donor monopole Green sum sets its first two ρ-channel outputs equal because the inner cumulative sum starts at zero and the outer sum copies node 2 to node 1. Spherical reconstruction divides by exp(γ/2) and sets α=(γ−ρ)/2. The perturbation grid differentiates the resulting potential values with one-sided first and second derivative stencils at the first three nodes. `src/theory/spin_integration_mod.f90:327–340,438–443`, `src/theory/rotation_solver_mod.f90:236–243`, `src/perturbation/perturbation_grid_mod.f90:565–575,604–615`, `src/core/ope_eq_mod.f90:243–249,257–263`.

[M] The first α increment is 1.11×10⁻¹⁶ on N1 and zero on SLy. The next is −5.62×10⁻⁶ and −5.00×10⁻⁶. Native α′(0) is +0.03778/+0.04402, where smooth spherical parity requires zero. With parity imposed, the native α″ gives Λ₂=−exp(−2α₀)α″=138.15/151.22. An even fit to the first five α *values* gives −5.60/−6.21. Replacing the perturbation derivatives by analytic ones cancels their tt part. With the native parity-imposed α″, the tt residual remains large and the other three analytic centre rows are within 1.9×10⁻¹² of zero. The native scalar jet and five-node receiver fit give different numerical estimates of it. `logs/centre-profile-{n1,sly}-801-9.log:11–13`, `centre/analytic_rows.f90:49–75`, `centre/analytic.tsv:1–12`, `centre/mms_curvature.tsv:1–6`.

[M] For N1 F, the four signed 801 origin contributions are −7268.1123 (6ℓ₂), +14061.3093 (12v₀Λ₂), +7268.0789 (−8πδe₀) and −4942.0006 (−16πe₀v₀). The term 12v₀Λ₂ was +5122.93 and +4942.04 on the coarser grids. The centre-term table gives the same dissection for every mode and grid. `centre/center.tsv:2–7`, `centre/rows.f90:212–222,236–239`.

## Surface and trial space

[P] For N1, Γ=2 leaves a finite wet-side slope of ℓ=−4πR exp(2Λ)HX and a zero vacuum slope. The near-interface receiver value interpolates one wet midpoint and one zero dry midpoint in R². For a locally linear wet ramp with the interface aligned to leading order, this shifts the endpoint value by −hℓ′/4. The five-point backward derivative weights that value by 25/(12h), leaving **23/48=0.47917** of the wet slope. An O(h) field error therefore gives an O(1) derivative error. Here h is the local areal spacing and the fitted offset is much smaller than h. `low/mesh.f90:45–49,97,120–125`, `low/physical_rows.f90:156–170`, `centre/analytic_rows.f90:143–167`.

[M] N1 F retains 0.48384, 0.48161 and 0.48041 of the analytic ℓ′. H1 retains 0.46321, 0.47099 and 0.47502. At 801 the signed angular errors from ℓ′ alone are +330.406/+1054.18, versus returned residuals +330.329/+1048.69. Analytic constraint derivatives at that same wet node give −5.86×10⁻¹¹/+4.05×10⁻⁹. The analytic comparison differentiates the native trial polynomial and the pointwise tr/rr constraint formula on the same donor. It retains the returned v at every receiver node. At the exact fitted surface, the analytic material and vacuum limits of all four residuals are within 4.55×10⁻¹³ on N1 and zero on SLy. This identifies the N1 surface cause as C1. `centre/edge.tsv:1–6`, `centre/analytic_rows.f90:196–241`, `logs/centre-analytic-n1-801-9.log:106,121,208,223`.

[M] Signed analytic constraint rows below use the parity-imposed native donor scalar jet at the origin and the same last wet node as the raw rows. All three receivers agree at the precision shown. `centre/analytic.tsv:1–12`.

| [M] Star/mode | Origin, tt / tr / rr / angular | Last wet node, tt / tr / rr / angular |
|---|---|---|
| N1 F | +7.66e4 / 0 / −4.55e−13 / −4.55e−13 | +0.0343 / 0 / −5.35e−13 / −5.86e−11 |
| N1 H1 | −5.61e4 / 0 / 0 / 0 | +0.108 / 0 / −1.69e−12 / +4.05e−9 |
| SLy F | +1.27e5 / 0 / 0 / 0 | −4.88e−21 / 0 / +1.61e−23 / −9.11e−19 |
| SLy H1 | −8.71e4 / 0 / −1.82e−12 / −1.82e−12 | −1.03e−20 / 0 / +3.41e−23 / −7.91e−18 |

[M] SLy’s angular maximum decreases on refinement. At 801 the signed (v″,ℓ′) errors are (+1136.33,−134.94) for F and (+2693.35,−263.86) for H1. To distinguish wet material sampling from variation of the geometry/trial coefficients, the fifth test split the original four wet midpoint increments of v′=A H+B Hcₛ², holding A and B at their endpoint values and measuring the varying-coefficient remainder. The three contributions to the v″ error are **(+1162.70,−14.81,−11.56)** and **(+2456.70,−114.45,+351.10)**. All twelve signed splits close within 3.3×10⁻¹¹. The sampled enthalpy density H=e+p dominates this decomposition. The separate effects of the EOS and the donor’s radial enthalpy profile remain unresolved. `centre/plan.md:11`, `centre/split_increments.inc:6–33`, `logs/centre-budget-sly-801-9.log:27,35`.

[M] Absolute modal residuals below are ordered **tt / tr / rr / angular**. “Surface” is the last wet receiver node, within 1.6×10⁻⁹ R★ of the fitted interface on both stars. The first two dry nodes give zero in all four modal rows. The 276 nine-trial nodal records include the origin, first ten off-centre nodes, last ten wet nodes and two dry nodes, each with its log and line number. [Profiles](/Users/horay/ptmp/GRASS.wt/lorenz_im/build-test/lorenz_im/centre/profile.tsv) · [Signed centre terms](/Users/horay/ptmp/GRASS.wt/lorenz_im/build-test/lorenz_im/centre/center.tsv) · [Surface terms](/Users/horay/ptmp/GRASS.wt/lorenz_im/build-test/lorenz_im/centre/surface_terms.tsv)

| [M] Star | Mode | Receiver / trials | Origin | Surface |
|---|---|---:|---|---|
| N1 | F | 201 / 9 | 181.1 / 0 / 15.27 / 15.27 | 498 / 1.47 / 6.235 / 327.9 |
| N1 | H1 | 201 / 9 | 133.9 / 0 / 27.83 / 27.83 | 1634 / 21.92 / 18.56 / 1057 |
| N1 | F | 401 / 9 | 0.05918 / 0 / 7.598 / 7.598 | 497 / 0.7313 / 3.098 / 329.5 |
| N1 | H1 | 401 / 9 | 0.3097 / 0 / 13.97 / 13.97 | 1601 / 11.14 / 9.498 / 1051 |
| N1 | F | 801 / 9 | 9119 / 0 / 3.676 / 3.676 | 496.6 / 0.3647 / 1.544 / 330.3 |
| N1 | H1 | 801 / 9 | 6684 / 0 / 6.786 / 6.786 | 1584 / 5.616 / 4.804 / 1049 |
| SLy | F | 201 / 9 | 285.2 / 0 / 22.22 / 22.22 | 2153 / 13.71 / 70.51 / 5581 |
| SLy | H1 | 201 / 9 | 197.4 / 0 / 61.32 / 61.32 | 4403 / 101.6 / 136.9 / 1.09e+04 |
| SLy | F | 401 / 9 | 895.3 / 0 / 11.04 / 11.04 | 928.2 / 3.97 / 32.73 / 4828 |
| SLy | H1 | 401 / 9 | 615.2 / 0 / 30.73 / 30.73 | 1953 / 30.21 / 67.41 / 1.015e+04 |
| SLy | F | 801 / 9 | 1.608e+04 / 0 / 5.384 / 5.384 | 162 / 0.8449 / 6.814 / 1008 |
| SLy | H1 | 801 / 9 | 1.104e+04 / 0 / 15.05 / 15.05 | 316.5 / 6.519 / 14.66 / 2434 |
| N1 | F | 401 / 12 | 0.05917 / 0 / 7.598 / 7.598 | 497 / 0.7313 / 3.098 / 329.5 |
| N1 | H1 | 401 / 12 | 0.3095 / 0 / 13.97 / 13.97 | 1601 / 11.14 / 9.498 / 1051 |
| N1 | F | 401 / 15 | 0.05916 / 0 / 7.598 / 7.598 | 497 / 0.7313 / 3.098 / 329.5 |
| N1 | H1 | 401 / 15 | 0.3095 / 0 / 13.97 / 13.97 | 1601 / 11.14 / 9.498 / 1051 |
| SLy | F | 401 / 12 | 895.3 / 0 / 11.02 / 11.02 | 932.8 / 3.979 / 32.8 / 4843 |
| SLy | H1 | 401 / 12 | 615.6 / 0 / 30.87 / 30.87 | 1996 / 30.52 / 68.05 / 1.029e+04 |
| SLy | F | 401 / 15 | 895.3 / 0 / 11.03 / 11.03 | 934 / 3.981 / 32.81 / 4846 |
| SLy | H1 | 401 / 15 | 615.5 / 0 / 30.82 / 30.82 | 2008 / 30.6 / 68.16 / 1.032e+04 |

[M] At receiver 401, 9→12→15 trials reduced the interior strong Euler defect on every mode. The centre-strip tt peak persisted, as did the surface angular peak. F and H1 kept zero and one displacement nodes. Enriched-mode relative Ritz defects were ≤2.87×10⁻¹³. This excludes C2 as the primary endpoint mechanism while measuring a separate finite-trial error. The strip includes the origin and first ten off-centre nodes. Euler is max 4πR|Euler| on 0.05<r/rₑ<0.95. `low/low_ritz.f90:61–89`, `centre/trial.table:1–12`.

| [M] Star/mode | Centre-strip tt, 9 / 12 / 15 | Surface angular, 9 / 12 / 15 | Interior Euler, 9 / 12 / 15 |
|---|---|---|---|
| N1 F | 1751 / 1751 / 1751 | 329.491 / 329.491 / 329.491 | 0.01833 / 0.01342 / 0.01271 |
| N1 H1 | 1283 / 1283 / 1283 | 1051.37 / 1051.36 / 1051.35 | 0.1177 / 0.02343 / 0.01867 |
| SLy F | 2683 / 2683 / 2683 | 4828 / 4843 / 4846 | 6.008 / 2.670 / 0.5942 |
| SLy H1 | 1842 / 1843 / 1843 | 10155 / 10292 / 10322 | 52.20 / 23.38 / 4.045 |

## Manufactured endpoint coverage

[M] The old manufactured fields vanish outside 0.16<R/R★<0.75. Their global maxima tested the interior, with orders 1.976–2.011 across both stars and all rows. `low/physical_rows.f90:18–36`, `logs/low-orders.txt:1–4`.

[P] The boundary-active field uses y=(R/R★)², ℓ=.04y(1+.2y)e⁻ʸ, v=.05(1+.3y)e⁻ʸ and X=.015R(1+.1y)e⁻ʸ at ω=1. Its analytic total stress is δG/8π, conserved by the linearised Bianchi identity about total background stress G/8π, and extends through the surface. At the origin the source uses the stated parity-regular continuation of the fixed native α″. This choice matters because the discrete donor supplies incompatible central jets. `low/physical_rows.f90:18–36,57–104`, `logs/low-orders.txt:1–4`, `centre/mms_profile.f90:9–71`.

[M] C4 is confirmed. The new central tt residual follows 12×0.05×(Λ₂,fit−Λ₂,source) within 9.45×10⁻⁵ on every grid. At 801 the signed residual is −68.5892/−74.8356 against the native-jet reference and +9.2753/+10.8686 against the density reference. In rr and angular the error in 4v₂ halves on each refinement, while the error in 6ℓ₂ falls fourfold. The new manufactured test also exposes irregular angular convergence at the fitted surface. Exact analytic jets through the independent four-dimensional tensor evaluator agree with the source to 8.66×10⁻¹⁰ of a row scale off-centre. `logs/centre-mms-{n1,sly}-801-9.log:19–21,41–42,67–68`, `centre/mms_curvature.tsv:1–6`.

[M] Absolute manufactured residuals and orders p=log₂(Ecoarse/Efine), again **tt / tr / rr / angular**. S− and S+ use independent wet and dry stencils at the *same* fitted radius. Central tr is exactly zero by parity. At the first off-centre node its error divided by R has orders 2.01/2.01 on both stars. `centre/rows.f90:225–256`, `centre/mms_profile.f90:77–104`, `centre/mms.table:1–10`.

| [M] Star | Location | 201 | 401 | 801 | p, 201→401 | p, 401→801 |
|---|---|---|---|---|---|---|
| N1 | Origin | 77.7 / 0 / 0.00417 / 0.00417 | 77.9 / 0 / 0.00209 / 0.00209 | 68.6 / 0 / 0.00104 / 0.00104 | −0.0034 / — / 1.00 / 1.00 | 0.18 / — / 1.01 / 1.01 |
| N1 | S− | 7.94e-05 / 1.3e-05 / 4.31e-05 / 0.000149 | 2.01e-05 / 3.24e-06 / 1.22e-05 / 0.000236 | 5.17e-06 / 8.11e-07 / 2.09e-06 / 0.000239 | 1.98 / 2.00 / 1.82 / -0.67 | 1.96 / 2.00 / 2.55 / -0.02 |
| N1 | S+ | 8.61e-05 / 1.3e-05 / 2.78e-05 / 0.000384 | 2.01e-05 / 3.24e-06 / 6.77e-06 / 0.000215 | 4.8e-06 / 8.11e-07 / 3.47e-06 / 0.000777 | 2.10 / 2.00 / 2.04 / 0.83 | 2.06 / 2.00 / 0.96 / -1.85 |
| SLy | Origin | 85.5 / 0 / 0.0055 / 0.0055 | 85.1 / 0 / 0.00275 / 0.00275 | 74.8 / 0 / 0.00137 / 0.00137 | 0.01 / — / 1.00 / 1.00 | 0.19 / — / 1.01 / 1.01 |
| SLy | S− | 7.12e-05 / 1.09e-05 / 0.000134 / 0.00441 | 1.35e-05 / 2.71e-06 / 1.72e-05 / 0.0143 | 2.71e-06 / 6.79e-07 / 7.47e-06 / 0.00656 | 2.40 / 2.00 / 2.96 / -1.70 | 2.32 / 2.00 / 1.20 / 1.12 |
| SLy | S+ | 7.89e-05 / 1.08e-05 / 2.91e-05 / 0.000745 | 1.89e-05 / 2.71e-06 / 6.17e-06 / 0.000558 | 4.4e-06 / 6.79e-07 / 7.36e-06 / 0.00169 | 2.06 / 2.00 / 2.24 / 0.42 | 2.10 / 2.00 / -0.25 / -1.60 |

## Consequences and scope

[P] **Forced return (B3).** The weak Euler return interpolates the reconstructed **values** ℓ and v at fluid quadrature points. Neither the central curvature fit nor the surface second derivative enters it. The donor data and the surface-interpolated ℓ value do enter it. Thus the large differentiated residual is downstream, while the O(h) N1 surface value error is already in the field passed to B3. `low/response.f90:21–36,119–140`, `low/mesh.f90:114–125`.

[M] **Exterior charge.** Every modal replay gave zero fixed-areal δm=R exp(−2Λ)ℓ on 1.1<r/rₑ<3. The new manufactured source drives those shells explicitly and gives charge/interior-scale ratios of 1.52–1.53 on N1 and 1.36 on SLy. **Pointwise equations.** The centre is a genuine measured background inconsistency amplified by the chosen covariant row. The N1 surface is a genuine local transfer error amplified by differentiation. Earlier spherical B3 widths were ≤1.875×10⁻¹⁵ in absolute units. The centre peak alone provides no evidence of a singular constrained response. A coupling that differentiates the N1 interface field would encounter the measured slope error. The owner’s B6a decision remains open and rotating design stays closed. `centre/verify_profile.rb:12`, `logs/centre-mms-{n1,sly}-801-9.log:19`, `low/response.f90:69–90,125–134`, `logs/low-sly-801.log:16,36`.

[M] Commands from scratch were `bash centre/run-phase.sh profile 401 201 801`, `bash centre/run-phase.sh mms 201 401 801`, `bash centre/run-phase.sh analytic 201 401 801`, `bash centre/run-phase.sh trial 401` and `bash centre/run-phase.sh budget 201 401 801`. Each numerical job acquired the suite lock and ran single-threaded under the 10 GiB watchdog and `/usr/bin/time -l`. All exited zero. Wall is per job and RSS is the class maximum. `centre/run-phase.sh:4–17`, `locked.sh:6–40`, `logs/centre-*.meta`.

| [M] Job class | Jobs | Wall (s) | Peak RSS (MiB) |
|---|---:|---:|---:|
| Scratch compile/link | 4 | 1.97–2.89 | 124.38 |
| Archived-mode profiles | 6 | 0.38–0.55 | 40.42 |
| Boundary-active manufactured field | 6 | 0.37–0.55 | 40.19 |
| Analytic modal derivatives | 6 | 0.38–0.54 | 39.11 |
| Enriched trial spaces | 4 | 0.40–0.50 | 43.00 |
| Surface midpoint contributions | 6 | 0.42–0.87 | 39.86 |

[M] Scratch diagnostics reuse the original reconstruction, tensor rows, trial polynomials and barycentric stencils. Added bodies are the replay driver `run_probe`, `centre_mms_profile`, `centre_mms_source`, `centre_mms_surface`, `centre_mms_surface_traces`, `analytic_rows` (`point_reference`, `vacuum_reference`, `curvature`, `pointrow`), and `split_increments`. Their nearest existing bodies are `low/response.f90:42,94`, `low/physical_rows.f90:18,58,106`, `src/perturbation/trial_functions_mod.f90:22`, `src/tool/spectral_hub_mod.f90:188`, and `low/mesh.f90:67,103`. Search used `rg -n 'low_reconstruct|low_einstein_rows|barycentric_diff_matrices|make_trial_functions|eos_tail_state' src build-test/lorenz_im/low -g '*.f90'`.

[M] **Unverified** quantities are the dependence on donor resolution, the contribution of each inner donor sample, the change in real weak work under a different surface transfer, and the ℓ≥2 couplings. This investigation used the original reconstruction throughout. `centre/plan.md:3–11`.
