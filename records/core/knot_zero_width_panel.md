# EOS knot rule on a one-ULP Green interval

2026-11-28, Release, `GREEN_CELL`, base `b89bfb6`, MDIV 41, equilibrium tolerance `1e-12`.

The MPA1_SR neutral shoot from axis `0.74270` reproduced the abort once in 2.450 s. The discriminator logged the incoming piece, the knot-search failure path and the condensation panel in the same run.
Green ray 1, cell 350, piece 1 was wholly wet (`piece_root=0`). The outer point-evaluation split at `green_evaluation_mod.f90:220` and clip at `cell_green_mod.f90:652–655` passed `[0.437499999562500019, 0.437499999562500075]`, a positive width of one ULP (`5.551115123125783e-17`).
The wet right enthalpy `0.0519076230715750514` exceeded the first knot `0.005958294577142993`, so the condensation interval was the entire clip and Brent was bypassed. The radial quarter-step `1.387778780781446e-17` rounded `left+step` back to `left` at `eos_product_quadrature_mod.f90:507–516`, giving zero span at the base guard on line 518. The caller reported a lost bracket at `cell_green_mod.f90:735`.

The exact coincident-endpoint check in `eos_product_quadrature_mod.f90:514–518` omits a term whose radial measure `(finish-start)/width` is zero, before the enthalpy projection divides by the span. The last nonempty panel uses `h_b` and the span check still applies to each nonempty panel.
Both production callers use the shared fix (`cell_green_mod.f90:718`, `perturbation_grid_mod.f90:356`). The nearest existing empty-interval handling is `add_crust_panel` in the EOS quadrature module. No production functions or options were added. The manufactured `test_eos` callbacks `panel_enthalpy` and `panel_local_enthalpy` supply one linear test profile. The closest existing callbacks are private to the Green caller (`cell_green_mod.f90:753,765`). The reuse search is in `reuse.log`.

## 401-node equilibrium globals

The fixed-axis N1 and tracked MPA1 runs used axes `0.70822` and `0.74270` respectively. All ten base/fixed pairs matched to all 18 printed significant digits. Maximum `|fixed-base|/max(1,|base|)` was `0` against `1e-12`. Masses are in solar units, J is in `G M_sun^2/c`, and `r_e` is in code units.

| EOS | M | Mb | J | r_e | T/W |
| --- | ---: | ---: | ---: | ---: | ---: |
| N1 | 1.82868357186053831 | 2.00840133482066108 | 1.71588211051035011 | 0.304128776505916909 | 0.0686031442502901823 |
| MPA1 | 1.73308647465831855 | 1.92592221171274369 | 1.67055198594410692 | 0.315931397870710839 | 0.0780994686031357549 |

## 801 × 41 neutral shoots

| EOS | Seed axis | Converged axis | T/W | Continuity residual | Wall (s) |
| --- | ---: | ---: | ---: | ---: | ---: |
| N1 K100 | 0.70822 | 0.7082103893641265 | 0.0686062579052827 | 0.0193605207206000 | 69.654 |
| MPA1_SR | 0.74270 | 0.7427192625209281 | 0.0863316451207340 | 0.00180419168573766 | 43.136 |

The archived neutral driver used `m=2`, `(j_max,k_max)=(5,2)` and `MDIV=41`. Its perturbation readout has `MDIV-1=40` angular points (`stationary_f_mode_mod.f90:93`).

The manufactured `test_eos` case failed against the baseline (`90 passed, 2 failed`, pressure weight zero). Fixed `test_eos` passed 92/92 in `0.09 s` with the original tolerances intact.
`ctest --preset release -j 2` passed 75/75 in `318.87 s`, including `test_m0_tangent` 19/19. All measured jobs had zero swapouts and stayed below the 10 GiB cap.
The fine shoots peaked at 1.53 GiB, above the 0.7 GiB launch estimate. Timings use the C++ RSS watchdog because the sandbox refused the BSD timer's clock query. Other lanes' two Wolfram kernels were visible during the timing samples. Their CPU activity was unmeasured.

Exact inputs, commands, traces, globals and test logs are in `knot_zero_width_panel_evidence.tar.zst`, paired with `knot_zero_width_panel_evidence.md5`.
