# alpha from the psi Poisson equation (2026-11-22, owner "land M3 as the production alpha scheme")

## Formulation

psi = alpha + (gama + rho)/2 obeys r^2 Lap_2 psi = S, the (phi)(phi) Einstein equation, with

    S = src_common/2 + 8 pi e2alpha_s2 (e+P) v^2/(1-v^2) + 3/4 twist
        - 1/4 |r grad (gama+rho)|^2 - |r grad sphi|^2            (Einstein frame: A^4 on e and P).

psi = sum_n psi_n cos(2 n theta). For n = 1..LMAX, psi_n = -1/(4n) Int (r</r>)^(2n) S_n dr/r. The zero mode is not
solved: elementary flatness gives psi = gama on the axis, so
alpha = gama(s,1) - (gama+rho)/2 + sum psi_n (cos(2 n theta) - 1). Its pointwise equation and GRV2 stay unimposed.

Replaces the first-order equation integrated in mu by the trapezoid (`spin_integration_mod.f90:474-572` at d4909a1).

## Reuse

| operation | body | change |
|---|---|---|
| source | `build_source_terms` | one more source from the cached derivatives |
| radial sweeps | `green_rho` | inner coefficient and ratio are arguments |
| cosine weights | `gama_projection_weights` | optional kernel and stencil; gama weights unchanged |
| reconstruction | `update_alpha_potential` | dgemm and the axis value |

No new radial or quadrature body. Searched `rg` in src for product weights, cos(2n theta), barycentric bodies and
Green sweeps. `green_multipole` cannot serve: its outer kernel carries r'^2/r^2 (`rad_right_gama`, `rad_ratio_g`).
Second derivatives of gama are now computed only for the massive-scalar source. The spherical path is untouched.
Contract: `update_alpha_potential` uses the modes of the preceding `get_all_targets` (both callers do so).

## Verification

- `wolfram/verify_psi_equation.wls` (independent Codex sol audit, dispatcher run 22 s, 831 MiB): S from the Einstein
  tensor of the metric, two mutants failing, projection and kernel, axis relation, isotropic Schwarzschild. All PASS
  (`alpha_psi_wolfram.log`). The audit does not cover discretisation.
- Landed code = prototype M3 to every printed digit of Ham L2 and delta error in all 15 comparable rows (8 cases at
  401, 7 at 101; st_zero_070 fails at 101 in both); old code = prototype M0 likewise.
- Spherical sentinels byte-identical: N1 LEG 401, CHEB 401, UNI 201 field dumps; test_st_spherical properties.
- ctest 71/71 on the final tree (680 s, peak 1.97 GB), run write-confined to the worktree.

## Measured (`alpha_psi_rows.log`, harness in `alpha_psi_harness/`; 41 LEG, tol 1e-10, against 1601x81 references)

| case, 401 | Ham L2 old -> new | delta error old -> new | total alpha error old -> new | M ppm old -> new |
|---|---|---|---|---|
| n1_080 | 1.30e-4 -> 7.87e-5 | 6.63e-6 -> 2.48e-7 | 6.73e-6 -> 6.10e-6 | -27.8 -> -28.1 |
| n1_099 | 1.65e-4 -> 4.62e-5 | 5.01e-6 -> 1.94e-7 | 4.85e-6 -> 4.27e-6 | -19.0 -> -19.5 |
| n1_065 | 3.09e-4 -> 2.09e-4 | 9.27e-6 -> 5.59e-7 | 8.75e-6 -> 7.75e-6 | -35.2 -> -34.8 |
| sly_080 | 2.07e-3 -> 7.70e-4 | 9.82e-6 -> 2.18e-6 | 8.25e-6 -> 8.09e-6 | -16.7 -> -17.3 |
| mpa1_070 | 3.35e-3 -> 1.84e-3 | 1.07e-5 -> 2.48e-6 | 9.17e-6 -> 1.66e-5 | +3.9 -> +5.6 |
| constj_070 | 4.15e-3 -> 2.36e-3 | 8.76e-6 -> 3.55e-6 | 1.11e-5 -> 9.77e-6 | -23.4 -> -22.3 |
| uryu_070 | 5.11e-3 -> 3.19e-3 | 1.65e-5 -> 4.76e-6 | 3.70e-5 -> 2.33e-5 | +9.8 -> +12.0 |
| st_zero_070 | 4.40e-3 -> 2.11e-3 | 6.34e-6 -> 2.25e-6 | 2.38e-6 -> 7.16e-6 | +33.0 -> +33.5 |
| st_mass_070 | 2.50e-3 -> 1.43e-3 | 9.23e-6 -> 1.85e-6 | 7.04e-6 -> 4.69e-6 | -15.9 -> -14.5 |

Known costs, all measured:

- Total alpha error rises at 401 on mpa1_070 and st_zero_070.
- At 101 nodes Ham L2 rises 1.3-1.7x on mpa1_070, constj_070, uryu_070, st_mass_070; st_zero_070 fails there before
  and after (`brent_core: failed to bracket root`). Cause of the rise not examined.
- UNI 401x41 (`alpha_psi_grids.log`): Ham L2 3.5-4.2x lower, but delta error 3.5-3.6x and total alpha error 1.5-1.8x
  higher.
- GRV2 is not improved in general; mpa1_070 at 801: 1.3e-6 -> 4.8e-6.

## Re-pins

test_gr_constj S3/M^4 (2.20e-4) and M4/M^5 (1.03e-4), test_gr_uryu M4/M^5 (1.08e-4), bars 1e-4; every other pin
holds. Candidates: stopping point, radial truncation, angular truncation. The old-new difference survives strict
tolerance and radial refinement and falls as MDIV^-2, new values nearer the angular limit:

| at 1601 nodes | MDIV 21 | 41 | 81 | 121 |
|---|---|---|---|---|
| uryu M4 | 1.78e-3 | 4.55e-4 | 1.13e-4 | 4.83e-5 |
| constj S3 (A 0.5) | 8.50e-4 | 2.17e-4 | 5.52e-5 | - |

Cause: the removed trapezoid in mu (`spin_integration_mod.f90:547` at d4909a1).

## Cost (401x41 LEG, 1 thread, 15 repetitions, minimum, two interleaved pairs; load average 8-9, not an idle machine)

| case, tol | iterations | old ms | new ms |
|---|---|---|---|
| n1_100 spherical, 1e-7 | 17 / 17 | 13.74 | 13.55 |
| mpa1_070, 1e-7 | 26 / 26 | 25.04 | 23.91 |
| sly_080, 1e-7 | 26 / 26 | 28.73 | 27.15 |
| constj_070, 1e-7 | 23 / 23 | 82.74 | 81.31 |
| n1_080, 1e-10 | 46 / 46 | 44.68 | 42.62 |
| n1_065, 1e-7 | 37 / 26 | 38.76 | 26.11 |
| st_mass_070, 1e-7 | 53 / 31 | 56.01 | 31.49 |
| st_zero_070, 1e-7 | 33 / 42 | 33.74 | 39.96 |

At 1e-7 the old st_zero_070 stops with fields changing by 3.1e-6, so its count is not a converged one.

## Not verified

Linux, sanitizer, s_pwr /= 1, MODE_REGRID starts, sequences, SDIV above 1601 except the two moment cases, the
near-sphere ladder of the prototype report. Stored outputs older than this commit are not regenerated.

## GRV2 output (owner 2026-11-22: "compute GRV2 alongside Ham L2 and print it ... for final model")

`virial_grv2` (`spin_integration_mod.f90`) reuses the psi source and the n = 0 column of the same product weights:
GRV2 = |I / (I - I_fluid)| = |1 - lambda_2|, I the meridional integral of S. The scalar potential counts as field.
Printed on the line after Ham L2 at both print sites (`main.f90`, `starting_model_mod.f90`).

[M] against the prototype's separately written diagnostic (401x41 LEG, tol 1e-10), which normalises by the fluid
part, so equal up to a relative O(GRV2):

| case | prototype | production |
|---|---|---|
| n1_080 | 2.049259e-5 | 2.049217e-5 |
| mpa1_070 | 2.876866e-5 | 2.876783e-5 |
| uryu_070 | 1.875285e-5 | 1.875249e-5 |
| n1_080 UNI | 9.837345e-6 | 9.837247e-6 |
| st_mass_070 (potential counted as fluid there) | 1.492738e-5 | 1.336578e-5 |

- Known answer (exact 0), TOV N1 at 201 / 401 / 801 / 1601 nodes: 3.245e-6 / 8.132e-7 / 2.045e-7 / 5.228e-8, second
  order. N1 axis 0.8 over the same nodes: 7.94e-5 / 2.05e-5 / 5.11e-6 / 1.29e-6.
- Not monotone in every case (constj_070: 8.6e-5 / 1.8e-6 / 4.3e-6 / 2.0e-7): one value is not an error bound.
  Strongly scalarised static test star at 201 / 401 / 801: 6.1e-4 / 2.2e-4 / 5.0e-5.
- Fields bitwise unchanged by the call, with or without a caller workspace; NaN and Inf give NaN; a field without
  fluid gives 1; flat vacuum gives NaN. test_gr_uryu bars GRV2 at 1e-4 and requires a 1 % pressure error to exceed it.
