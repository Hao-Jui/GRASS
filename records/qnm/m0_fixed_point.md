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

## Full iteration from TOV

2026-11-25 · **Discretisation after all.** With the same mapped TOV start and the production radius criterion set to 1e−12, the 3201 × 41 donor gave a K4 gamma gap of **1.24770e−6**. This is below the registered 2.4e−6 premise check. The full iteration ran once per resolution. E0 activated the branch that runs only E1.

### E0 · Tight 3201 donor

The 3201 donor took 18 iterations with final radius `dif=8.16525e−15`. The 401-node K4 receiver gave a wet max/RMS of 1.24769587e−6 / 9.25624e−7 at s/s_* = 0.820000, with 1,688 common wet samples. The archived 1601 tight donor against the same divisor-10,000 TOV gave 4.82226237e−6 on that receiver, 3.865× larger. The earlier 3201 donor gave 4.87410e−6 and ended at `dif=1.21012e−9` under the 1e−7 default. It used a spherical guess. Both tolerance and starting state changed relative to that earlier run. The new 1601 and 3201 runs share the same TOV start and tolerance. [E0 solver](../../build-test/fluid_inputs/fixed_point/logs/relax/d-3201/relax.log) · [E0 K4](../../build-test/fluid_inputs/fixed_point/logs/relax/k4-3201/receiver.log) · [Earlier 3201 donor](../../build-test/fluid_inputs/logs/control/donor.log)

### E1 · Tight 1601 donor and history

Same GR configuration and central state as D2/D3. SDIV changed between the two runs. Both retained the original radius `dif` in the accelerator and stopping rule. Central energy matched the fixed input at recorded precision. E1 took 18 iterations and stopped at `dif=3.44265e−14`. At the final step, the incoming unrelaxed target defects were 2.412e−10 for rho and 2.769e−10 for gama in the field-peak norms. [E1 log](../../build-test/fluid_inputs/fixed_point/logs/relax/d-1601/relax.log)

With the same symmetric pointwise denominator as K4, the archived 1e−12 GRASS donor matches to 9.58233e−11 on wet native nodes, below 1e−9. The all-grid field-peak normalisation gives 9.55715e−11. The literal all-grid pointwise threshold misses at node 1601, ray 1, s = SMAX. There the archived gama is −1.98855e−20, the relative difference is 7.21260e−6, and the inferred absolute difference is 1.43427e−25. The archived binary reader check reproduced the centre gamma and bounded the terminal difference from the logged symmetric relative ratio. [Known-answer checks](../../build-test/fluid_inputs/fixed_point/logs/relax/verification.txt)

| Iteration | Wet max relative gamma gap to TOV | s/s_e | Radius dif |
|---:|---:|---:|---:|
| 1 | 1.29827e−6 | 0.75125 | 1.36655e−8 |
| 2 | 2.73805e−6 | 0.79000 | 5.35348e−8 |
| 4 | 4.39111e−6 | 0.81500 | 1.21726e−8 |
| 8 | 4.82689e−6 | 0.82000 | 3.01947e−8 |
| 16 | 4.82236e−6 | 0.82125 | 2.64524e−10 |
| 18 | 4.82238e−6 | 0.82125 | 3.44265e−14 |

Successive radius-dif ratios for iterations 15–18 were 0.521865, 0.516231, 0.511420 and 0.000254478. Iteration 17 used Aitken, followed by Picard at 18. The tail does not support a single contraction factor across that change.

### Full-update endpoints and conditional variants

Metric columns are native wet max relative magnitudes @ s/s_e with denominator max(|GRASS|, |TOV|). Scalar columns are signed relative differences from TOV, with M from the production mass integral.

| Grid, update | gama | rho | alpha | ΔM/M | Δr_e/r_e |
|---|---:|---:|---:|---:|---:|
| 1601 × 41, all (E1) | 4.82238e−6 @ .82125 | 2.34050e−6 @ 1 | 2.56101e−6 @ 1 | +1.59970e−6 | −1.04894e−7 |
| 3201 × 41, all (E0) | 1.24770e−6 @ .82125 | 4.11747e−7 @ 1 | 4.61878e−7 @ 1 | +3.61886e−7 | −7.04310e−8 |

E2 and E3 were skipped under the E0 branch. The scratch driver exposes radius freeze after the production radius call, while preserving metric rescaling and targets. Matter freeze uses the existing `frozen_enthalpy` option and the production surface mask and EOS. These switches were off for both runs. At fixed r_e, the production pole-anchored first integral would generally drift in central H. The radius equation is what enforces the specified central enthalpy and the surface value together, so a separate matter-only switch would require changing one of those conditions. [Rotation loop](../../src/theory/rotation_solver_mod.f90#L81) · [Radius equation](../../src/theory/spin_updates_mod.f90#L55) · [First integral and mask](../../src/theory/spin_updates_mod.f90#L307) · [Scratch diff](../../build-test/fluid_inputs/fixed_point/logs/relax/rotation-scratch.diff)

No test of the switched maps, continuation of the old 3201 donor to 1e−12, specific Green-integral source attribution, or F-pole rerun. Zero new Fortran procedures. No production edits. Build, E0 solve, E0 receiver and E1 walls were 7.753, 0.509, 0.630 and 0.222 s, sum 9.115 s. Peak RSS 0.369 GiB (build), sampled process-tree peak 0.376 GiB, zero swapout growth. [Commands](../../build-test/fluid_inputs/fixed_point/relax/run.sh) · [Logs](../../build-test/fluid_inputs/fixed_point/logs/relax/) · [Prior-input checksums](../../build-test/fluid_inputs/fixed_point/logs/relax/post-checksums.txt) · [TSV](m0_fixed_point.tsv)

## Pole with relaxed donors

2026-11-25 · **Second order** on the redistributed 401 receiver. The fixed-receiver GRASS minus TOV Im gap fell 4.117× on doubling radial donor resolution from 1601 to 3201, then 5.158× at 6401. The 41→81 test gives **not angular** at the registered 20% threshold. These results supersede the earlier unrelaxed 3201 and MDIV 81 controls. The earlier outer-boundary control was withdrawn.

MPA1_SR static sphere in GR at central energy density 8.6622797046284025e14 g cm⁻³, Hc = 0.28463780163929542 and SMAX = 0.999999999. The archived 1601 × 41 donor continued from a restart for nine iterations. The E0 3201 × 41 donor and the three new donors started from the tight D1 TOV map. Each passed the 1e−12 radius stop and completed at least five iterations. F4 takes costs from those solves. The 6401 run passed the 600 s and 4 GiB limit. [1601 donor](../../build-test/fluid_inputs/logs/gamma/tol12/donor.log) · [3201 donor](../../build-test/fluid_inputs/fixed_point/logs/relax/d-3201/relax.log) · [6401 donor](../../build-test/fluid_inputs/fixed_point/logs/pole/6401x41/donor.log) · [61 donor](../../build-test/fluid_inputs/fixed_point/logs/pole/1601x61/donor.log) · [81 donor](../../build-test/fluid_inputs/fixed_point/logs/pole/1601x81/donor.log)

| Donor SDIV × MDIV | Iterations | Final dif | Wall (s) | Peak RSS (MiB) |
|:---|---:|---:|---:|---:|
| 1601×41 | 9 | 1.12548e-14 | 0.140994 | 56.922 |
| 3201×41 | 18 | 8.16525e-15 | 0.508854 | 108.109 |
| 6401×41 | 17 | 4.85501e-15 | 0.872254 | 201.984 |
| 1601×61 | 18 | 3.28817e-14 | 0.260734 | 87.922 |
| 1601×81 | 18 | 3.31024e-14 | 0.335546 | 102.328 |

### F1 · Redistributed 401 receiver

Known answer first. Im = −6.7456853445735254e−7, equal to the archived full-precision result and 1.466e−12 from the specified rounded value. The matched TOV reference is Im = −3.7892466305397361e−8 and Re = 2.4385840790624029. All polishes used displacement (5,3), eight rays and the same archived 45-coefficient F projection. The 11 GRASS poles passed isolation ≥1e6, reduced residual ≤1e−8, overlap ≥0.9 and zero radial and ray nodes. [Known answer](../../build-test/fluid_inputs/fixed_point/logs/pole/1601x41/R401/root.log) · [Archived TOV](../../build-test/fluid_inputs/audit/locator/cases/TOV-401-2/root.log) · [Verification](../../build-test/fluid_inputs/fixed_point/logs/pole/verification.txt)

The MDIV 41 rows are F1. The MDIV 61 and 81 rows are the F3 poles. Pole coordinates are in GRASS units.

| Donor SDIV × MDIV | Re | Im × 1e6 | (Im − Im_TOV) × 1e6 | Isolation | Reduced residual |
|:---|---:|---:|---:|---:|---:|
| 1601×41 | 2.438595580576 | -0.67456853 | -0.63667607 | 9.0532e+11 | 1.0435e-15 |
| 1601×61 | 2.438595580530 | -0.67463805 | -0.63674559 | 3.3915e+12 | 3.2036e-16 |
| 1601×81 | 2.438595580530 | -0.67463789 | -0.63674542 | 1.0812e+12 | 8.7990e-16 |
| 3201×41 | 2.438586928726 | -0.19253158 | -0.15463912 | 9.2472e+11 | 1.0003e-15 |
| 6401×41 | 2.438584823052 | -0.06787342 | -0.02998096 | 6.5822e+11 | 1.4578e-15 |

With h ∝ 1/(SDIV − 1), the two-point orders from log₂ of the absolute offset ratios are 2.042 and 2.367. The equilibrium refinement reduces the Im offset from −6.367e−7 to −1.546e−7 to −2.998e−8 at fixed receiver nodes. [F1 and F3 logs](../../build-test/fluid_inputs/fixed_point/logs/pole/)

### F2 · Nested uniform receivers

Uniform 401 strides are 4, 8 and 16 for the three donors. Uniform 801 strides are 2, 4 and 8. In each family the compact coordinates agree through roundoff. [TOV 401](../../build-test/fluid_inputs/audit/next/cases/TOV-401-0/root.log) · [TOV 801](../../build-test/fluid_inputs/audit/next/cases/TOV-801-0/root.log) · [Receiver and branch checks](../../build-test/fluid_inputs/fixed_point/logs/pole/verification.txt)

| Donor SDIV × MDIV | Re at 401 | Im × 1e6 at 401 | Re at 801 | Im × 1e6 at 801 |
|:---|---:|---:|---:|---:|
| 1601×41 | 2.438592028433 | +0.77104604 | 2.438595467663 | -0.60976801 |
| 3201×41 | 2.438583453752 | +1.21762657 | 2.438586815158 | -0.12451780 |
| 6401×41 | 2.438581366455 | +1.33395596 | 2.438584709346 | +0.00007066 |
| TOV | 2.438580628275 | +1.36134244 | 2.438583965323 | +0.03001613 |

At 6401 the signed Im offsets from matched TOV are -2.739e-08 at 401 and -2.995e-08 at 801. The equilibrium contribution shrinks on both uniform receivers. Their TOV Im values differ by 1.331326e−6, so refining the donor alone leaves a receiver-dependent Im. The measured change uses the existing background stride. [Production refinement](../../src/main.f90#L25) · [Uniform receiver sampling](../../src/perturbation/perturbation_grid_mod.f90#L701)

### F3 · Angular donor test at SDIV 1601

K4 metric entries are common-wet max relative gaps to the same archived TOV profile used for the pole references. The mass gap is signed. All entries are in units of 1e−6. The gamma maximum is near s/s_* = 0.82 and rho and alpha peak near the surface. [K4 41](../../build-test/fluid_inputs/logs/gamma/tol12/k4.log) · [K4 61](../../build-test/fluid_inputs/fixed_point/logs/pole/1601x61/K4/receiver.log) · [K4 81](../../build-test/fluid_inputs/fixed_point/logs/pole/1601x81/K4/receiver.log)

| Donor SDIV × MDIV | Sample nodes | gamma | rho | alpha | ΔM/M |
|:---|---:|---:|---:|---:|---:|
| 1601×41 | 401 | 4.82125856 | 2.34123109 | 2.56171968 | +1.59944038 |
| 1601×41 | 1601 | 4.82127223 | 2.34123109 | 2.56171968 | +1.59944038 |
| 1601×61 | 401 | 4.82135426 | 2.34114878 | 2.56163788 | +1.59969871 |
| 1601×61 | 1601 | 4.82136796 | 2.34114878 | 2.56163788 | +1.59969871 |
| 1601×81 | 401 | 4.82135426 | 2.34114878 | 2.56163788 | +1.59969871 |
| 1601×81 | 1601 | 4.82136796 | 2.34114878 | 2.56163788 | +1.59969871 |

On the redistributed receiver, 41→81 changes the gamma gap by 0.00198% and the Im offset by 0.0109% in magnitude relative to the MDIV 41 values. Both are below 20%. The angular donor grid changed while the receiver stayed at eight rays.

### Reproduction and scope

Scratch copies of the E0 equilibrium driver and archived direct-polish and K4 drivers accept the new grid sizes, export native restarts and apply the five-iteration minimum to the three new equilibria. They reuse the native rotation solver and restart writer, TOV map, displacement setup and Muller polish. Zero new Fortran procedures and zero production edits. [Full iteration](../../src/theory/rotation_solver_mod.f90#L81) · [Restart writer](../../src/theory/spin_integration_mod.f90#L704) · [TOV map](../../build-test/fluid_inputs/archive/qnm_m0_im_residual_evidence/replay/tov_map.f90#L1) · [Displacement setup](../../src/qnm/quasiradial/displacement_qnm_mod.f90#L190) · [Muller polish](../../src/qnm/qnm_mode_mod.f90#L360) · [Scratch adapters](../../build-test/fluid_inputs/fixed_point/pole/build/adapt.rb) · [Commands](../../build-test/fluid_inputs/fixed_point/pole/run.sh) · [TSV](m0_fixed_point.tsv)

Not checked in F1–F4. A relaxed outer-boundary control, rotating models, the production executable's input-to-pole path and the full band-solve residual at 801. The 801 reduced residual and isolation were checked.
