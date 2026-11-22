# Cumulative Green split with product integration

2026-11-21. Detached scratch off `fa74c4d`, MDIV 41, `s_pwr=1` (`tests/CI/para_panel.f90:32`). This is the last authorised attempt, following the [raw-integrand probe](green_split_probe.md).

The native sites are rho monopole and higher modes (`spin_integration_mod.f90:291,307`), gama and omega (`:323`), and massive scalar Bessel (`:362`). With `r=s/(1-s)`, their inner integrands begin at `r²`, `r^(4n+2)`, `r^(4n−1)`, `r^(4n)`, and `r^(4n+2)`. Each regular outer integrand is `O(r)`. The factors and effective weights are in `spin_workspace_mod.f90:63,76–80,142` at the base revision. The inner integral vanishes at the centre. The outer evaluation survives for rho/Bessel `n=0` and gama/omega `n=1`.
The patch recovers `S=src/r²` (`spin_workspace_mod.f90:81`, patched `spin_integration_mod.f90:273–305`). It uses `S(0)=0` for `ℓ>0` and extrapolates the four nearest positive-radius values in `r²` for `ℓ=0`. It interpolates `S` in `s` and integrates `r dr/ds` times the scaled kernel ratio raised to `ℓ+d−2` or `ℓ`. The recurrence multiplies existing sums by adjacent-radius ratios raised to the same powers. Bessel keeps the directional raw cubic rule.
Each inner stencil ends at the panel's upper node, except panels 1–2 at the centre. Each outer stencil starts at its lower node. The final two outer panels and their endpoint use native nodal weights. The final evaluation is the native split, and no earlier prefix reads the outermost sample.

## Synthetic kernel measurements

The four nested grids share `SMAX=0.875`. The same nodes occur at stride 2 in successive grids (`tests/CI/para_panel.f90:223`, `src/core/grid_mod.f90:15`). The orders below compare max absolute differences across common nodes. Both orders must be at least 3.5 for every new route.

| [M] Route, mode | Native orders | Product orders |
|---|---:|---:|
| [M] rho monopole, 0 | 1.9995 / 2.0001 | 4.0967 / 4.0082 |
| [M] rho higher, 1 | 1.9998 / 1.9999 | 4.0534 / 3.9309 |
| [M] gama, 1 | 1.9993 / 2.0001 | 4.0351 / 3.8646 |
| [M] omega, 1 | 1.9990 / 2.0000 | 3.8737 / 3.7963 |
| [M] Bessel, 0 | 1.9994 / 2.0001 | 3.9968 / 4.0190 |
| [M] Bessel, 1 | 1.9997 / 1.9999 | 3.8601 / 3.9546 |

| [M] Gaussian SDIV | Native max absolute error | Product max absolute error |
|---|---:|---:|
| [M] 65 | 9.16528e−5 | 5.73762e−6 |
| [M] 129 | 2.29234e−5 | 3.36377e−7 |
| [M] 257 | 5.73037e−6 | 2.09555e−8 |
| [M] 513 | 1.43258e−6 | 1.36749e−9 |

[M] Gaussian closed-form orders native 1.9994 / 2.0001 / 2.0000, product 4.0923 / 4.0047 / 3.9377. All legacy synthetic weight vectors agree exactly in the logs.
[M] Largest accepted rule 64 points. The worst residual, 9.89364e−15, marginally passes 1e−14 (outer power 16, panel 9, SDIV 257). The final two outer panels use the nodal rule and are excluded from this check.
[M] The Wolfram identity returned product orders 6, 6, 6 for both ℓ=0 and ℓ=2. Raw control orders were 4, 3, 2 at ℓ=0 and 4, 4, 4 at ℓ=2, in d=3, 4, 5 order. B1′ passes. [Wolfram script](../../wolfram/green_product_centre.wls)

## Implementation and reproduction

Reuse search `rg -n 'd01gaf|barycentric_terms|barycentric_weights|gauss_legendre|integrate_at_gauss_nodes|replace_radial_weights|green_rho|green_multipole|green_bessel' src /tmp/grass-radial-audit.VCDb3zxh/measure`.
`compute_radial_product_weights` and `checked_product_panel` use the audit's nearest `replace_radial_weights` (`measure/variant_patch.rb:53`) as the precompute pattern. The audit returns one global weight per node. A panel's distinct normalization here requires both directional local moments. The existing `gauss_legendre` (`spectral_hub_mod.f90:55`) takes an optional refined root/weight path for the relative panel check. The default calls retain their arithmetic. The existing `barycentric_terms` (`toolkit_mod.f90:188`) is exposed unchanged. `integrate_at_gauss_nodes` (`spectral_hub_mod.f90:224`, base) requires callable off-grid values and returns results at Gauss nodes.
`green_product` combines the three existing power-kernel bodies above. `compute_radial_interval_weights` and `cumulative_green_integrals` reuse the first probe's Bessel route, the unit-vector extraction and the cubic Gill–Miller functional (`nag_compat_mod.f90:68,74,100`). `d01gaf` is unchanged. The harness reuses the audit's equilibrium, snapshot layout, build/link, lock and watchdog, and attempt 1's Green driver and reducer. The new `capture`, `project` and `apply_sources` in `replay_product.F90` adapt the snapshot reader (`analyze.f90:181`), tiled projection (`spin_integration_mod.f90:214–269`, patched) and Green replay to a frozen projected array, with no derivatives on the restricted grids.

[Scratch patch](green_split_product.patch) · [Measurement TSV](green_split_product.tsv). Raw logs and the original harnesses are under `/tmp/grass-green-split.HTRtl38x/product`. Extract `scratch/green_product/measure/reproduce_product.sh` from the patch and invoke it with the worktree, audit root and stage `kernel`, `replay`, `equilibrium` or `fine`. The script builds fresh scratch exports. The symbolic check used `developer/wolfram_run.sh -m 2 wolfram/green_product_centre.wls` under the audit lock.

## Frozen rotating-source replay

R′ uses the archived axis-ratio 0.80 SDIV 1601 snapshot and production source projection, with stored spin and shift restored to their pre-finalisation units. Restriction at strides 16, 4, 2 and 1 supplies SDIV 101, 401, 801 and 1601 using the same sources. Node agreement is within one double epsilon. The estimator uses the max differences of product 401→801 and 801→1601 restricted to the 101 nodes. The latter divided by `2^p−1` must be at most one third of the smaller SDIV 101 error. Native/product disagreement at 1601 is recorded separately as sensitivity.

| [M] Route | Columns improved / worsened / smaller | Worst band error, native → product |
|---|---:|---:|
| [M] rho monopole | 1 / 0 / 0 | 4.14515e−5 → 4.95242e−5 |
| [M] rho higher | 2 / 8 / 0 | 2.90230e−5 → 2.71484e−5 |
| [M] gama | 4 / 6 / 0 | 3.59531e−6 → 2.35642e−7 |
| [M] omega | 3 / 7 / 0 | 6.34187e−5 → 7.65161e−5 |
| [M] Bessel | 0 / 0 / 11 | 0 → 0 |

[M] All 31 columns above the norm cutoff could be decided. The 11 smaller columns are exactly zero GR scalar sources. The rho monopole full-grid max error fell from 1.03530e−4 to 4.95242e−5. The largest reference-error estimate was 1.71751e−6 (rho mode 1, observed order 0.178). This is an empirical Richardson estimate.
[M] Surface band spans the archived polar-to-equatorial wet-cell midpoints (0.444687–0.500312 in s) widened by three SDIV 101 cells. The TSV keeps errors and peak nodes for every column, both there and across the full grid.
[M] Native tail shares exceed 1e−6 in rho monopole only. They are 5.04332e−4 at the equatorial surface node 51 and 4.47307e−4 at node 50 (SDIV/2). The TSV lists both shares for every column. Largest absolute final-node new/native difference at 101 was 1.03398e−25, rho monopole.
[M] Result 10 improved, 21 worsened. R′ is report-only, so S2 followed.

The original reducer rejected the equatorial bracket because it required the wet-cell midpoint ≤0.5. The archived transition is between the node just below 0.5 and the next exterior node. Corrected the metadata check to require the domain's actual upper bound, with the original reducer preserved in the patch. No numerical replay rerun.

## Equilibrium measurements

Signed Q/Q_ref−1 in ppm. The native errors, rotating references and sensitivity come from radial audit R1. Spherical references are TOV at R/640000. Orders use the absolute errors and the actual radial steps 64/96/128. All measured spherical product errors exceed the 3 ppm reference-limited threshold.

| [M] Channel | Native 65 / 97 / 129 | Product 65 / 97 / 129 | Native orders | Product orders |
|---|---:|---:|---:|---:|
| [M] N1 M | −197.16 / −85.88 / −47.87 | +242.67 / +115.77 / +73.10 | 2.050 / 2.032 | 1.825 / 1.598 |
| [M] N1 R | −733.03 / −326.15 / −183.50 | +1779.68 / +811.44 / +463.60 | 1.997 / 1.999 | 1.937 / 1.946 |
| [M] SLy M | +1550.72 / +1112.71 / +761.72 | −1389.99 / −1593.86 / +793.13 | 0.819 / 1.317 | −0.338 / 2.426 |
| [M] SLy R | −656.61 / −300.49 / −169.84 | +4369.20 / +2150.22 / +1248.63 | 1.928 / 1.983 | 1.749 / 1.889 |
| [M] Rotating M | −470.18 / −227.22 / −140.09 | — | 1.794 / 1.681 | — |
| [M] Rotating R_e | −832.92 / −387.08 / −231.84 | — | 1.890 / 1.782 | — |
| [M] Rotating Ω | +1461.84 / +535.34 / +249.69 | — | 2.478 / 2.651 | — |
| [M] Rotating J | −305.50 / −296.78 / −255.25 | — | 0.071 / 0.524 | — |
| [M] Rotating T/abs(W) | +1511.82 / +429.09 / +118.01 | — | 3.106 / 4.487 | — |

[M] All four measured SDIV 97 spherical channels worsen. Their product max is 2150.22 ppm, above the full native max 1112.71 ppm. This refutes B2 independently of rotating availability.

[M] `bash measure/run_equilibrium.sh new` completed the six spherical cases and exited 1 at rotating 65. `atos -o equilibrium_new -arch arm64 -l 0x1042bc000 0x1042e0973 0x1042bf363 0x1042c2387 0x1042fca1b` resolved the stack to `brent_core ← surface_truncated_integrals ← mass_radius ← rotation_solver`. The unchanged final diagnostic (`rotation_solver_mod.f90:186`, `analysis_mod.f90:258`) could not bracket the extrapolated enthalpy root (`brent_mod.f90:81`). The archived native run with the same driver, EOS and grid completed. The failing log shows the same EOS and spherical starting guess. Which ray or polynomial caused the lost bracket remains unverified.

First execution refused `./Cont/checkTOV.dat` with exit 2 (`sphere_mod.f90:217`). The working directory had the correct EOS files and lacked `Cont/`. The harness now makes the same `Cont/` and `Res/` directories as the audit. It preserves the original script and log. No change to equations, inputs, diagnostics or tolerances.

[M] Peak RSS including the build 451.22 MiB. Maximum RSS for the stopped rotating solver 11.27 MiB. Zero added swapouts in every recorded run.

Keep the product integration as scratch evidence. The rotating diagnostic failure triggers the substantive stop. Rotating 97/129, S3 cut-cell solves and the rotating 401/801 equilibrium reference pair were skipped. The product spherical centre jump and its per-route applied-weight and shifted-centre-share maxima were unmeasured at the stop. The first attempt's separate centre numbers remain in its record. Do not reopen the equilibrium ladder until a surface-root reproducer distinguishes the diagnostic failure from a regression in the converged Green fields. Fine-grid Jacobi status is recorded separately. [Jacobi centre fit](jacobi_centre_fit.md)
