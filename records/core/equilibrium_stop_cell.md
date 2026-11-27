# Equilibrium stop for the m = 0 cell-rule F pole

2026-11-27, dev `2f5910ed88629bf2877eef5ab54a6a94e632ce0a`. **1e-9 is the loosest measured stop that keeps |ΔIm| ≤ 1e-9 for both models.**
GR, uniform rotation, GREEN_CELL, MPA1_SR, equilibrium 801 × 41 and QNM 801 × 8, displacement F with trials (8,3). The EOS SHA-256 is `5f850d4a4f1f1de0530798629e0f9259fb177919acf1c90bbab1408d91e54e92`.
S cold-started at e_c = 8.6622797046284025e14 g/cm³. R shot for χ = 0.10 and M_b = 2 M☉, starting from axis 0.9977619252 (key 100 in `mpa1/members.tsv`) and e_c = 8.6314283044741525e14 g/cm³ (`mpa1/shoot-100.log`).

Im and signed ΔIm from the same model’s 1e-12 row are in units of 10⁻⁹. Iterations include every rotation solve, with the terminal solve in parentheses. Equilibrium wall includes the spherical guess and the R shoot.

| Row | Stop | Re | Im | ΔIm | Iterations (last) | Wall (s) | χ | M_b (M☉) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| S | 1e-7 | 2.43851169148 | -40.151044 | -38.210800 | 20 (20) | 0.473 | — | — |
| S | 1e-9 | 2.43851177121 | -2.282733 | -0.342489 | 26 (26) | 0.578 | — | — |
| S | 1e-12 | 2.43851177194 | -1.940244 | +0.000000 | 35 (35) | 0.734 | — | — |
| R | 1e-7 | 2.43132881030 | +171.147365 | -0.060888 | 129 (3) | 3.284 | 0.09999991403 | 2.00000003317 |
| R | 1e-9 | 2.43132883230 | +171.247626 | +0.039373 | 204 (8) | 4.535 | 0.09999995098 | 1.99999998414 |
| R | 1e-12 | 2.43132883240 | +171.208253 | +0.000000 | 307 (20) | 6.626 | 0.09999995094 | 1.99999998393 |

Relative to 1e-7, 1e-9 adds 6 iterations and 0.104 s for S, and 75 iterations and 1.251 s for R. The 1e-12 increments are 15 and 0.260 s for S, and 178 and 3.342 s for R.

Terminal ratios follow the existing solver diagnostic. A dash marks a zero previous update, for which the solver prints −1. The tail estimate uses the largest defined ratio in q/(1−q) × dif. Node gaps are native-grid maximum absolute differences. The TSV also gives field-normalised gaps. [Production stop](../../src/theory/rotation_solver_mod.f90#L51) · [Diagnostics](../../src/theory/rotation_solver_mod.f90#L125)

| Row | dif | q radius / ρ / γ / ω | Tail estimate | Node gaps ρ / γ / α / ω |
|---|---:|---:|---:|---:|
| S7 | 4.873e-08 | 0.4004 / 0.3943 / 0.3998 / — | 3.254e-08 | 1.470e-08 / 8.783e-10 / 6.911e-09 / 0.000e+00 |
| S9 | 4.970e-10 | 0.3513 / 0.3326 / 0.3667 / — | 2.878e-10 | 1.286e-10 / 8.168e-12 / 6.021e-11 / 0.000e+00 |
| S12 | 5.217e-13 | 0.2236 / 0.2902 / 0.3881 / — | 3.308e-13 | 7.661e-14 / 1.402e-14 / 3.264e-14 / 0.000e+00 |
| R7 | 4.478e-08 | 0.5222 / 0.3592 / 0.4260 / 0.2513 | 4.895e-08 | 6.178e-11 / 8.801e-12 / 3.371e-11 / 1.411e-09 |
| R9 | 8.565e-10 | 0.5850 / 0.7498 / 0.7371 / 0.5717 | 2.567e-09 | 1.432e-11 / 1.045e-12 / 6.644e-12 / 2.461e-11 |
| R12 | 8.036e-13 | 0.0833 / 0.4246 / 0.4923 / 0.5574 | 1.012e-12 | 6.439e-14 / 6.176e-15 / 3.531e-14 / 6.239e-14 |

Strict references. S matches the full-precision archived W1 pole (ΔRe 0, ΔIm 0). R differs from the archived fixed-axis/density pole by +0.015996e-9 in Im, within 0.05e-9.
S overwrite control. Im × 10⁹ = -20.057951. The signed 1e-7 minus 1e-12 shift -38.210800 splits into -18.117707 from the loose equilibrium with four nodal fields overwritten and -20.093093 from evaluator-node mixing. The overwrite gives zero gap in all four fields and matches S7 in its iterations, dif, ratios and pre-overwrite gaps.

Serial single-threaded runs, 0 system swapouts during the rows. Sampled peak RSS 1.977 GiB across the five monitored rows. macOS blocked RSS collection for S12/R12 and the initial build, so their peaks and live RSS cap are unverified.
The scratch driver reuses the archived `node_gaps` body and the displacement setup/pole route. The scratch stop and R shoot reuse the rotating adapter. No functions added. [Weak readout](../qnm/weak_readout_evidence.tar.zst) · [Exact supply](../qnm/exact_supply_landing_evidence.tar.zst) · [Strict-stop adapter](../qnm/green_rule_im_evidence.tar.zst)
Reproduce under `build-test/stop_check/` with `bash locked.sh bash build.sh`, `bash locked.sh bash link.sh`, and `bash batch.sh S12 R12 S9 R9 S7 R7 S7-overwrite` in a shell with access to `ps`. The build uses the supplied ignored panel and the runs use the authenticated EOS.
Evidence MD5 `4d0f2793a58d5d1d5f783eeba7861a46`, 15325 bytes. [TSV](equilibrium_stop_cell.tsv) · [Evidence](equilibrium_stop_cell_evidence.tar.zst)
