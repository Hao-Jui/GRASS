# Full-GR QNM lane 5 — rapid rotation — 2026-11-19

Start: detached `251467eb3f57ac940ea871614bc1bc75ab3a9ab0`. N=1, K=100,
central energy density 2.0e15 g/cm^3. Stage 4 seeds and G1 reference:
`fullgr_qnm_lane4_2.md:11-18`. Rotation coefficient:
`fullgr_rotcoef_4.md:56-64`.

## Execution plan

1. Add the rapid namelist and extend the existing test harness in place:
   equilibrium-only scan through `equilibrium`, predictor through
   `single_model` and `extrapolate`, and the rapid G8 case through
   `cut_cell_roots`' existing one-node mutation. Emit enough precision
   to match spin for G4/G5. Log admission separately from the Müller
   result and print available ray layout before a setup refusal. No
   production source or new procedures.
2. Build in the detached worktree, generate the test EOS, establish G1
   at axis 0.96 and scan equilibria to locate the shedding bracket.
3. Advance each branch through 0.94, 0.91, 0.88, 0.84, then in decrements
   of 0.04, 0.01 from Omega_e/Omega_K >= 0.90, and 0.002 from >= 0.97.
   Apply B1–B5 and commit each completed continuation step's record.
4. At the final eligible models run G3–G8, with G4 order undetermined.
   G3 n_mu 12 only if 10 misses. Neutral bracketing through the existing
   fixed-background driver, with 20 min total and no source edits.

Serial numerical runs with one BLAS thread and `MallocLargeCache=0`.
Expected 401 x 8/10/12 peak RSS 2.92/4.54/6.53 GB; 201 x 8 1.47 GB
(`fullgr_qnm_lane4_2.md:128-131`, quadratic estimate for 12). Estimate
build 0.4 GB, EOS/equilibrium-only 0.1 GB and fixed-background neutral
2 GB before measuring. Caps: 10 GiB RSS, zero swapouts during jobs,
15 min equilibrium scan, 20 min neutral bracket, 4 h total. Each job
gets `/usr/bin/time -l`; one build with `-j 2`. No build-lock script in
the worktree or main checkout.

Reuse search: `rg -n 'subroutine (equilibrium|single_model|cut_cell_roots|step_report)|function extrapolate' tests/qnm`
identified the owning procedures at original `test_potential_qnm.f90:356,434,480,504,590`.
The fixed-background neutral route is `tests/neutral/physical_f_mode_driver.f90:40-43,57-63`.

## Build and EOS

`cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release -DCMAKE_EXPORT_COMPILE_COMMANDS=ON -DGRASS_PARAMETER_PANEL="$PWD/tests/CI/para_panel.f90"`
then `cmake --build build -j 2 --target test_potential_qnm neutral_polytrope_table physical_f_mode_driver`.
The EOS generator used `tests/neutral/N1_polytrope.nml` from `eos/Polytrope`.
Evidence: [setup.log](fullgr_qnm_lane5_evidence/setup.log).

| Job | Wall s | Peak RSS B | Swapouts delta | Exit |
|---|---:|---:|---:|---:|
| build | 23.06 | 267616256 | 0 | 0 |
| eos | 0.18 | 2195456 | 0 | 0 |

## G1 — axis 0.96 reproduction

The stage-4 table is the reference. Cold spherical start at fixed e_c on both sides.
Evidence: [g1.log](fullgr_qnm_lane5_evidence/g1.log).

| m | Reproduced omega | Complex relative gap (bar 1e-9) | Wall s | Peak RSS B | Swapouts delta | Exit |
|---:|---|---:|---:|---:|---:|---:|
| +2 | 1.1433556259353 + 0.00011175877701545 i | 3.09842e-11 | 83.31 | 2918907904 | 0 | 0 |
| -2 | 2.0703598931533 + 0.002985343950389 i | 2.57450e-11 | 79.60 | 2918858752 | 0 | 0 |

The 0.58 equilibrium-only probe reached finalization and then failed its
surface diagnostic (`brent_core: failed to bracket root`). Candidate sites
were the rotating equilibrium's EOS inversion and its final mass integrals.
`otool -tvV build/tests/test_potential_qnm` maps the backtrace with image
base `0x1026e0000`: frames 4–7 are return addresses after calls at offsets
`0x9540, 0xc564, 0x45538, 0x2114`. This identifies the surface fit at
`src/core/analysis_mod.f90:258` called by equilibrium finalization at
`src/theory/rotation_solver_mod.f90:186`. The axis 0.59125 backtrace has
the same call offsets with image base `0x10244c000`. The missing
surface diagnostics bound the accessible sequence.
The recovery shell repeated the six probes before its parser fix took effect. Both batches are in the scan log and cost record.

## Equilibrium-only shedding scan

At 401 x MDIV 21, bracket the numerical shedding criterion Omega_e/Omega_K = 1. A failed equilibrium diagnostic bounds the accessible sequence only. Evidence: [shedding.log](fullgr_qnm_lane5_evidence/shedding.log).

| Axis | Omega_e | Omega_e/Omega_K | T/abs(W) |
|---:|---:|---:|---:|
| 0.960000 | 0.3419254128 | 0.256613232 | 0.009425687 |
| 0.940000 | 0.4178027542 | 0.317149505 | 0.014225605 |
| 0.910000 | 0.5092853160 | 0.393265859 | 0.021493691 |
| 0.880000 | 0.5845917709 | 0.459530234 | 0.028817211 |
| 0.840000 | 0.6684144772 | 0.539054498 | 0.038598838 |
| 0.800000 | 0.7381315812 | 0.612549962 | 0.048279892 |
| 0.760000 | 0.7961998933 | 0.682639747 | 0.057668459 |
| 0.720000 | 0.8435945490 | 0.751231484 | 0.066477854 |
| 0.680000 | 0.8803436645 | 0.820049109 | 0.074269294 |
| 0.640000 | 0.9057940829 | 0.891148931 | 0.080383334 |
| 0.600000 | 0.9186331466 | 0.967289622 | 0.083827622 |
| 0.595000 | 0.9192691797 | 0.977339682 | 0.084007078 |
| 0.592500 | 0.9194916451 | 0.982415670 | 0.084073131 |
| 0.591875 | 0.9195414708 | 0.983687866 | 0.084086863 |
| 0.560000 | 0.9169981006 | 1.051922184 | 0.083367846 |

Smallest converged sub-Kepler axis 0.591875; outer edge 0.59125.

| Job | Wall s | Peak RSS B | Swapouts delta | Exit |
|---|---:|---:|---:|---:|
| shedding_1 | 0.46 | 15974400 | 0 | 0 |
| shedding_2 | 0.20 | 15761408 | 0 | 0 |
| shedding_3 | 0.20 | 15777792 | 0 | 0 |
| shedding_4 | 0.21 | 15777792 | 0 | 0 |
| shedding_5 | 0.22 | 15826944 | 0 | 0 |
| shedding_6 | 0.21 | 16564224 | 0 | 1 |
| shedding_7 | 0.21 | 16498688 | 0 | 1 |
| shedding_8 | 0.21 | 15794176 | 0 | 0 |
| shedding_9 | 0.21 | 15826944 | 0 | 0 |
| shedding_10 | 0.20 | 16547840 | 0 | 1 |
| shedding_11 | 0.21 | 15794176 | 0 | 0 |

## Continuation — 401 x 8, MDIV 21, trials (8,1)

Quadratic predictor in measured Omega_e using the last three admitted roots, seeded with stage 4 at 0.99 and 0.98 and the G1 0.96 roots. The positive-frequency branches have distinct m sectors. The isolation bar applies within each sector. Evidence: [continuation.log](fullgr_qnm_lane5_evidence/continuation.log).

| Job | Axis | m | Omega_e | Omega_e/Omega_K | T/abs(W) | Re omega | Im omega | Complex margin | Real margin | Müller iter. | Reduced res. | Band res. | Isolation | Lorenz | TT | rcond | Result |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| g1_plus | 0.960000 | +2 | 0.3419254128 | 0.25661323 | 0.00942569 | 1.143355625935 | 1.1175877702e-04 | 0.2773 | 0.2773 | 2 | 1.545e-14 | 9.289e-13 | 16710000000.0 | 0.0007149 | 0.7332 | 6.203e-07 | G1, admitted |
| g1_minus | 0.960000 | -2 | 0.3419254128 | 0.25661323 | 0.00942569 | 2.070359893153 | 2.9853439504e-03 | 0.3655 | 0.3655 | 2 | 8.789e-15 | 1.101e-12 | 25610000000.0 | 0.0007959 | 0.7348 | 5.992e-07 | G1, admitted |
| p_940000 | 0.940000 | +2 | 0.4178027542 | 0.31714950 | 0.01422561 | 1.011567347402 | 5.9349891423e-05 | 0.2732 | 0.2732 | 3 | 2.538e-14 | 9.668e-13 | 11170000000.0 | 0.0007689 | 0.7336 | 6.37e-07 | G2 admitted |
| m_940000 | 0.940000 | -2 | 0.4178027542 | 0.31714950 | 0.01422561 | 2.145947551077 | 3.7778469817e-03 | 0.3851 | 0.3851 | 3 | 4.154e-15 | 1.216e-12 | 57570000000.0 | 0.0008955 | 0.7361 | 6.061e-07 | G2 admitted |
| p_910000 | 0.910000 | +2 | 0.5092853160 | 0.39326586 | 0.02149369 | 0.842669437185 | 2.3369219461e-05 | 0.2694 | 0.2694 | 3 | 2.065e-14 | 1.034e-12 | 15460000000.0 | 0.0008657 | 0.7346 | 6.639e-07 | G2 admitted |
| m_910000 | 0.910000 | -2 | 0.5092853160 | 0.39326586 | 0.02149369 | 2.228599086738 | 4.9292629763e-03 | 0.4144 | 0.4144 | 3 | 5.554e-16 | 1.321e-12 | 554500000000.0 | 0.001094 | 0.7382 | 6.121e-07 | G2 admitted |
| p_880000 | 0.880000 | +2 | 0.5845917709 | 0.45953023 | 0.02881721 | 0.694027507498 | 8.7397387189e-06 | 0.2674 | 0.2674 | 4 | 1.659e-14 | 1.051e-12 | 21000000000.0 | 0.0009721 | 0.7353 | 7.006e-07 | G2 admitted |
| m_880000 | 0.880000 | -2 | 0.5845917709 | 0.45953023 | 0.02881721 | 2.288737305034 | 6.0567973576e-03 | 0.445 | 0.445 | 3 | 1.635e-15 | 1.407e-12 | 142300000000.0 | 0.001374 | 0.7402 | 6.108e-07 | G2 admitted |
| p_840000 | 0.840000 | +2 | 0.6684144772 | 0.53905450 | 0.03859884 | 0.515835631675 | 1.9723005753e-06 | 0.2665 | 0.2665 | 4 | 2.217e-14 | 1.152e-12 | 16660000000.0 | 0.001156 | 0.7369 | 7.582e-07 | G2 admitted |
| m_840000 | 0.840000 | -2 | 0.6684144772 | 0.53905450 | 0.03859884 | 2.345665823401 | 7.5190084522e-03 | 0.05364 | NaN | 3 | 5.585e-15 | 1.346e-12 | 28010000000.0 | 0.002262 | 0.7431 | 6.078e-07 | B3 real projection refused at axis 0.840000, last admitted margin 0.445 |
| p_800000 | 0.800000 | +2 | 0.7381315812 | 0.61254996 | 0.04827989 | 0.354038273382 | 2.9871283555e-07 | 0.2674 | 0.2674 | 3 | 5.147e-14 | 1.141e-12 | 7257000000.0 | 0.001371 | 0.7374 | 8.411e-07 | G2 admitted |
| p_760000 | 0.760000 | +2 | 0.7961998933 | 0.68263975 | 0.05766846 | 0.205444303852 | 1.9995342569e-08 | 0.2698 | 0.2698 | 5 | 1.745e-14 | 1.23e-12 | 18360000000.0 | 0.002124 | 0.7426 | 9.363e-07 | G2 admitted |
| p_720000 | 0.720000 | +2 | 0.8435945490 | 0.75123148 | 0.06647785 | 0.068867741388 | 1.2992169560e-10 | 0.2739 | 0.2739 | 12 | 8.326e-14 | 1.204e-12 | 2282000000.0 | 0.003604 | 0.7883 | 1.038e-06 | G2 admitted |
| p_680000 | 0.680000 | +2 | 0.8803436645 | 0.82004911 | 0.07426929 | -0.055687937264 | -2.6384371689e-10 | 0.28 | 0.28 | 11 | 3.612e-13 | 1.093e-12 | 252900000.0 | 0.005934 | 0.8651 | 9.619e-07 | G2 admitted |
| p_640000 | 0.640000 | +2 | 0.9057940829 | 0.89114893 | 0.08038333 | -0.166712573397 | -8.7111828138e-09 | 0.2885 | 0.2885 | 14 | 2.765e-13 | 1.391e-12 | 300300000.0 | 0.009042 | 0.7517 | 8.265e-07 | G2 admitted |
| p_600000 | 0.600000 | +2 | 0.9186331466 | 0.96728962 | 0.08382762 | -0.249538098594 | -6.0575248166e-08 | 0.2979 | 0.2979 | 8 | 1.604e-13 | 1.284e-12 | 1655000000.0 | 0.01161 | 0.7408 | 7.314e-07 | G2 admitted |
| p_591875 | 0.591875 | +2 | 0.9195414708 | 0.98368787 | 0.08408686 | -0.257479756717 | -6.9460327019e-08 | 0.299 | 0.299 | 11 | 9.215e-13 | 1.325e-12 | 383600000.0 | 0.01208 | 0.7387 | 7.253e-07 | G2 admitted |

## Branch endpoints

- m = +2: last admitted axis 0.591875, Omega_e = 0.919541470825, omega = -0.25747975671725 - 6.9460327018809e-08 i.
  The equilibrium surface integral failed at 0.59125, at the scan's next lower edge.
  The final 0.60 → 0.591875 step used the last background with a converged surface diagnostic. Ω_e/Ω_K = 0.98368787 there.
- m = -2: last admitted axis 0.88, Omega_e = 0.584591770915, omega = 2.2887373050336 + 0.0060567973575752 i.
  B3: the complex root converged at 0.84 and its real projection was refused. Last admitted margin 0.445.

G2: 16 admitted roots including the two G1 seeds. Müller took 2–14
iterations. The maximum reduced residual was 9.215e-13 (bar 1e-8),
maximum band residual 1.407e-12, minimum isolation 2.529e8 and minimum
real admission margin 0.2665. The refused prograde step is tabulated
with its complex residuals and the refused real margin.

## Classifier and rotation measures

Per-step Lorenz, TT, rcond, band and reduced residuals are above. The first-order reference c_+2 = -1.351680176661989-0.003701516313371165i gives (omega(+2) − omega(−2))/(2 Ω_e) = c_+2 and zero mean shift to first order. The mean is measured relative to the stage-4 spherical root 1.6615020570817+0.00082010807761i. The last column is the complex relative deviation of the half-splitting per unit spin.

| Axis | Ω_e | Re half-splitting/Ω_e | Im half-splitting/Ω_e | Re mean shift | Im mean shift | Relative deviation |
|---:|---:|---:|---:|---:|---:|---:|
| 0.960000 | 0.3419254128 | -1.35556503 | -0.00420206 | -0.05464430 | 0.00072844 | 0.00289784 |
| 0.940000 | 0.4178027542 | -1.35755472 | -0.00445006 | -0.08274461 | 0.00109849 | 0.00438123 |
| 0.910000 | 0.5092853160 | -1.36066131 | -0.00481645 | -0.12586780 | 0.00165621 | 0.0066954 |
| 0.880000 | 0.5845917709 | -1.36395163 | -0.00517289 | -0.17011965 | 0.00221266 | 0.00914366 |

- m = +2, G1 to last admitted (axes 0.960000 → 0.591875): logarithmic slope undefined for signed quantities across a zero.

- m = +2, last two admitted (axes 0.600000 → 0.591875): finite difference in ln|Im omega| / ln|Re omega| = 4.368707.

- m = -2, G1 to last admitted (axes 0.960000 → 0.880000): finite difference in ln|Im omega| / ln|Re omega| = 7.055062.

- m = -2, last two admitted (axes 0.910000 → 0.880000): finite difference in ln|Im omega| / ln|Re omega| = 7.736169.
