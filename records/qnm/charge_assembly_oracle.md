# Displacement weak-volume charge oracle

2026-11-30, GRASS `3008498`. Measurement of the charge construction in
[stage 3 §7](qnm_perf_stage3_astra.md#7-intrinsic-complexity-and-formulation-imposed-work).

## Point test

[M] The `test_m0_rotating_qnm` equilibrium path at the `test_potential_qnm_rotating` CI axis ratio .99 gave a
uniform N=1 K=100 star at central energy density 2.0e15 g/cm³ on 201×41. The 201×6 fitted QNM setup had
45 trials (5,3). Point (312,1) had r/R_surface=.701235, μ=.125233, Ω=.171941, u_φ=.0112046 and weight=2.93913e-5.
The driver ran once in 1.31 s at 75.7 MiB peak RSS.

[D] With specific enthalpy h, U=u^t, v=u_φ, E=h/U, j=hv, let B and J be the driven baryon and angular
charges. They add −(H_uu+tr_g H)/2 and −h(H_φu+v H_uu/2) to the respective displacement charges.
Rows 3, 4 and 7 give δn/n=B−Uv δΩ, δh=hc δn/n and J=v δh+hU(g_φφ+v²)δΩ. Their solution gives
δΩ=(J−jcB)/κ with κ=hU[g_φφ+v²(1−c)]. The weak static row is
weight × [Ec b B+(d−jc b)δΩ−E b H_uu/2]. Subtracting the λ=0 Euler row leaves
λh(λU g_AB ξ^B+H_Au), contracted with the two meridional tests. Fixed rotation sets δΩ=0.
Γ₁=5/3 used c=−maps%fluid(3,1)/h=.0810732, with EOS c=.0972878 in the background density gradient.
[Fluid rows 73–92](../../src/neutral/axisymmetric/axisymmetric_fluid_rows_mod.f90#L73-L92) ·
[Map construction](../../src/neutral/axisymmetric/axisymmetric_fluid_rows_mod.f90#L205-L282) ·
[Native point solve](../../src/qnm/quasiradial/displacement_qnm_mod.f90#L1473-L1497)

[M] First, the driver's native packing agreed exactly in 5,490 entries per regular case, and the native Cowling
accumulator agreed in all 45×45 entries. Defects below are maxima over tests and driven columns, scaled per entry
by the sum of absolute charge and meridional terms. λ=0.7+0.2i for the dynamic columns. C₁ uses the native
column at one minus the column at zero. Scope ends at the fitted-point volume rows before lapse integration.
[Projection packing and coefficient extraction](../../src/qnm/quasiradial/displacement_qnm_mod.f90#L689-L801)

| [M] Case | D₀ | D(λ) | C₀ | C₁ | C(λ) | Mixed 0 | Mixed λ |
|---|---:|---:|---:|---:|---:|---:|---:|
| Uniform | 1.477e-15 | 1.463e-15 | 5.405e-16 | 3.787e-16 | 5.405e-16 | 5.751e-16 | 5.826e-16 |
| Fixed rotation | 1.708e-15 | 1.591e-15 | 4.699e-16 | 3.787e-16 | 4.699e-16 | 5.807e-16 | 5.213e-16 |
| Γ₁=5/3 | 1.765e-15 | 1.719e-15 | 5.952e-16 | 3.787e-16 | 5.952e-16 | 6.491e-16 | 6.417e-16 |

[M] The uniform weighted pressure and angular Gram norms were 1.20919 and 7.80831e-4, a ratio of 6.45748e-4.
The inverse-based neutral Gram agreed term by term to 1.52e-16 and 3.04e-16 in relative Frobenius norm.
[Neutral Gram and response](../../src/neutral/axisymmetric/axisymmetric_neutral_mod.f90#L284-L300) ·
[Rotating test Gram samples](../../tests/qnm/test_m0_rotating_qnm.f90#L158-L178)

[M] The mixed input had |H_uu|=.861, |H_φu|=.196, |H_ru|=1.173 and |H_θu|=.149. Omitting H_φu raised
the uniform mixed defect to 1.67617e-2 at test 14 and λ=0, 2.87730e13 times the correct mixed maximum
(5.82551e-16), using the same scaling.
[M] Map builder/native row/charge row returned 1/1/1 for the non-timelike map. Native/charge returned 0/0
with exact zero values at valid zero weight, and 1/1 at zero weight with NaN metric input. Status 1 is BAD_INPUT.

## Seeded replay price

[M] Archived MPA1_SR χ=.55 F seed on 801×16, trials (8,3), 66 columns. All six input SHA-256 checks passed
and the restart round-trip was byte-identical. The root converged in three steps with zero ray nodes.
The printed pole and TT width matched the prior replay exactly. The row took 34.77 s wall, 34.118 s child CPU
and 5.509 GiB peak RSS. Swapout pages stayed at 498201.
[Prior replay](product_rule_oracle.md#seeded-mpa1_sr-55-f-row)

| Measured scope | Wall (s) |
|---|---:|
| [M] First projection preparation, instrumented | 2.880459 |
| [M] Sum inside the generic fluid-row call brackets | 1.399536 |
| [M] Estimated clock overhead inside the brackets / in the whole preparation | 0.106287 / 0.213046 |
| [M] Generic weak-volume fluid rows, calibrated | 1.293249 |
| [M] Rest of first preparation, calibrated | 1.374164 |
| [M] Second preparation, TT, with only the outer clock | 2.559564 |

[M] The counted 6,555,264 evaluator calls matched 3 × 1,588 fitted points per ray × 16 rays × (66+20).
The first preparation clocks the three evaluations per weak column after the grid RHS work. The rest
includes the grid and surface RHS work, frame and lapse preparation, local solve and packing. Calibration
extrapolates from 500,000 empty clock pairs in the same process.

[A] Ceiling from the first calibrated call sum times two observed preparations is 2.586498 s
(7.44% of measured row wall) before replacement work. This estimate uses one timed replay.

## Evidence

The driver, namelist, run scripts, logs and timer patch are in
`/private/tmp/claude-501/-Users-horay-ptmp-GRASS/a68909b8-7087-4509-85a8-ff66bbbc2839/scratchpad/charge/`.
`point.log` records the exact packing, defects and statuses. `price.log` records `CHARGE_CLOCK`,
`CHARGE_COUNT`, `CHARGE_SPLIT` and `WATCH`. `timers.patch` applies to the scratch source snapshot.

```sh
/bin/bash "$evidence/locked.sh" /bin/bash "$evidence/point-run.sh" "$PWD" "$(cat "$evidence/build-root.txt")"
# Inside the price runner under the same lock
/usr/bin/time -l /usr/bin/ruby "$evidence/clock-watch.rb" "$evidence/price-status" "$root/overtone_roots" run.nml
```

Reuse search was `rg -n 'kappa_tilde|huu = sum|displacement_projection_column|accumulate_displacement_cowling' src tests/qnm tests/neutral`.
Driver-local `pack_native_row` mirrors `displacement_qnm_mod.f90:689` as the exact packing control.
Driver-local `charge_column` extends the neutral Gram construction (`axisymmetric_neutral_mod.f90:284`)
to driven metric terms and nonzero λ for this comparison.

**Verdict.** The charge identity passed at the .99 fitted point to 1.77e-15 against 1e-13, with matching refusals and a 2.59 s replay ceiling.
