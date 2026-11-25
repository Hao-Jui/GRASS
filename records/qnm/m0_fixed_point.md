# One frozen GRASS equilibrium pass on the MPA1_SR sphere

2026-11-25 · **Discretisation**, by the registered one-pass criterion. GRASS moves the mapped TOV state. Doubling radial resolution reduces the maximum gama defect by 3.43×. The archived K4 state gap of 4.8e−6 is still unexplained by this measurement. Source `e6ddfec271dc39ea43538ba3446f7276a23b3fb1`.

## D1 · TOV surface cutoff

Fixed central density 8.66227970462840250e14 g cm⁻³, equal to the archived model. Central pressure 1.29727425218913953e−4 km⁻². The archived stop is `p > 10*p_table_min`. Both lower cutoffs ran to completion at the specified threshold using the existing GRASS EOS converter and RK4. The new table extends down to 10 g cm⁻³ and preserves every archived table row. The pressure is decreasing through each stop, and both exported profiles match the whole archived profile byte for byte through its last row. [Archived cutoff](../../build-test/fluid_inputs/audit/locator/matched/controls/tov/model/mod_tov_tab.f90#L90) · [Run and checks](../../build-test/fluid_inputs/fixed_point/run.sh)

| Cutoff divisor | p_cut / p_c | Last p / p_c | Max relative Δgamma(TOV) @ s/s_* | ΔM/M | Δr_e/r_e | K4 G−T at max |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 1.78931e−20 | 1.76632e−20 | 0 | 0 | 0 | −4.82126e−6 |
| 100 | 1.78931e−22 | 1.77367e−22 | 1.22594e−9 @ 1.975 | 0 | +5.88709e−10 | −4.82215e−6 |
| 10,000 | 1.78931e−24 | 1.78104e−24 | 2.20993e−9 @ 1.995 | 0 | +6.64884e−10 | −4.82226e−6 |

Relative changes are from the archived cutoff. All 3,208 receiver samples enter the TOV gamma max, with denominator max(|old|, |new|). The two extrema are at nodes 396 and 400, ray 1. On wet nodes the maxima are 1.18965e−9 and 1.34358e−9 at s/s_* = 0.990. With the archived peak field as denominator, the respective global maxima are 3.82134e−10 and 4.31576e−10 at s/s_* = 0.815. The largest TOV change is below the 2.4e−6 reference criterion.

M is 2.60336503953676246 km (geometric mass) at recorded precision throughout. Isotropic r_e is 9.23075996675961, 9.23075997219384 and 9.23075997289699 km. K4 uses the tight GRASS donor, 401 layout-2 nodes, eight rays, and the common wet sample mask. The extrema are at s/s_* = 0.820 in all three cases. The scratch replay matched the archived receiver coordinates and all GRASS gamma values exactly. [D1 logs](../../build-test/fluid_inputs/fixed_point/logs/) · [Archived K4](../../build-test/fluid_inputs/logs/gamma/tol12/k4.log)

## D2 · One frozen pass, 1601 × 41

GR, spherical, LMAX 10, s_pwr = 1, SMAX = 0.999999999, Gauss–Lobatto angles, Omega = 0. The frozen map takes rho, gama, alpha, ww, H, omg and r_e from the state and returns target minus input. For TOV these fields use the divisor-10,000 map, with the GRASS EOS at H = max(H_surf, H_c + nu_c − nu), H_c = 0.28463780163929542. The frozen body reapplies the production EOS and surface mask, and the spherical branch constructs alpha = (gama_target − rho_target)/2. [Frozen body](../../src/theory/rotation_solver_mod.f90#L245) · [EOS and mask](../../src/theory/spin_updates_mod.f90#L307) · [Mapper](../../build-test/fluid_inputs/archive/qnm_m0_im_residual_evidence/replay/tov_map.f90#L29)

Known answer first. The 1e−12 donor gave field-peak relative maxima rho 1.03353e−10, gama 1.09331e−10, alpha 1.02764e−10 and omega 0, all below 1e−9. Its largest absolute change was 1.05185e−10. Scaling only TOV gama by 1+1e−5 gave a gama max of 1.01086e−5 relative (9.23527e−7 code units) at the centre. Subtracting the unscaled residual gave a 1.01852e−5 field-peak relative change. Valid evaluations restored the input arrays and radius exactly. The refusal checks covered zero, negative, NaN and Inf radius, nonzero spherical rotation and wrong vector size. [Known answer](../../build-test/fluid_inputs/fixed_point/logs/known-1601/residual.log) · [Scaled gama](../../build-test/fluid_inputs/fixed_point/logs/wrong-1601/residual.log)

| Field | Max abs. | RMS abs. | Max rel. | RMS rel. | s/s_e at max | Wet pointwise max |
|---|---:|---:|---:|---:|---:|---:|
| rho | 1.98340e−6 | 1.32163e−6 | 1.94886e−6 | 1.29861e−6 | 0 | 3.45545e−6 |
| gama | 1.05035e−7 | 5.63200e−8 | 1.14969e−6 | 6.16466e−7 | 0.58625 | 1.85116e−6 |
| omega | 0 | 0 | 0 | 0 | all | 0 |
| alpha | 9.95193e−7 | 6.84196e−7 | 2.14860e−6 | 1.47717e−6 | 0 | 3.59165e−6 |

Absolute columns are in code units. Relative max and RMS use max(abs(input)) for each field across all native nodes and angles. This avoids the nearly vanishing exterior gamma denominator. Wet pointwise values use abs(input) on s ≤ s_e. Identically zero input and residual give zero for omega, the returned ww in post-normalisation units. The gama residual at its absolute maximum is negative and the wet pointwise maximum is at s/s_e = 0.75375. The [TSV](m0_fixed_point.tsv) gives 20 signed native radial samples per field and run, from centre through the last node.

## D3 · 3201 × 41

Same TOV profile and model. DS exactly halved, and the mapped gama values agree at the shared native nodes. Orders use the two measured norms and log₂(coarse/fine).

| Field | Fine max rel. | Fine RMS rel. | Fine max s/s_e | Max reduction | Max order | RMS order |
|---|---:|---:|---:|---:|---:|---:|
| rho | 3.69869e−7 | 2.36008e−7 | 0 | 5.269 | 2.398 | 2.460 |
| gama | 3.35360e−7 | 1.86702e−7 | 0.57000 | 3.428 | 1.777 | 1.723 |
| omega | 0 | 0 | all | — | — | — |
| alpha | 4.13818e−7 | 2.74750e−7 | 0 | 5.192 | 2.376 | 2.427 |

The wet pointwise gama max also fell 3.441× to 5.37995e−7, order 1.783. The centre gama residual was −6.98622e−9 and −6.92186e−9 on the two grids. The observed orders describe these two resolutions. [Coarse pass](../../build-test/fluid_inputs/fixed_point/logs/tov-1601/residual.log) · [Fine pass](../../build-test/fluid_inputs/fixed_point/logs/tov-3201/residual.log)

## D4 · Condition inactive

The gama maximum fell by more than 2×. The Green-function split, asymptotic convergence order, a full relaxation from TOV, and the F pole on the tighter cutoff were untested.

Reused `evaluate_axisymmetric_equilibrium_residual` at [rotation_solver_mod.f90:249](../../src/theory/rotation_solver_mod.f90#L249), production target evaluation at [spin_integration_mod.f90:463](../../src/theory/spin_integration_mod.f90#L463), the archived TOV converter and mapper, [restart read](../../src/core/regrid_mod.f90#L19), and [K4 comparison](../../build-test/fluid_inputs/logs/gamma/build/locator_probe.f90#L220). No Fortran procedures added. The scratch driver is a program entry point. [Reuse search and plan](../../build-test/fluid_inputs/fixed_point/plan.txt)

Monitored wall sum 17.586 s including builds and harness retries. Peak RSS 0.3565 GiB (compiler), sampled process-tree peak 0.3642 GiB, zero swapout growth. D1 model/receiver walls 3.17/0.68 s and 3.27/0.58 s. D2 known/TOV/scaled walls 0.15/0.12/0.12 s. D3 0.19 s. [Resources and checks](../../build-test/fluid_inputs/fixed_point/logs/verification.txt) · [Archive checksums](../../build-test/fluid_inputs/fixed_point/logs/post-run-checksums.txt)
