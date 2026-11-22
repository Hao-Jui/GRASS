# Background and perturbation error split

Frozen equilibrium and coarse perturbations meet the 10 ppm bar for N1 F/H1 at 1601→201 and IL f at 801→401. SLy_SRq F/H1 and static tide exceed the perturbation bar at 401. Coupled wall times at the target are extrapolations.

## Measurement protocol

Uniform GR, production Green split, LMAX 10, MDIV 41, Legendre equilibrium rays and equilibrium tolerance $10^{-12}$. N1 and SLy_SRq use $e_c=2\times10^{15}\,\mathrm{g\,cm^{-3}}$, axis 1, eight QNM rays and radial trials (8,0). IL uses the same N1 density, axis 0.99, six rays and root trials (8,1). Both QNM root routes polish with step tolerance $10^{-12}$. Static tide uses spherical N1 at $\bar\epsilon=0.144384$, $s_{\mathrm{out}}=0.7$ and matches at $s=0.6,0.65$. Stationary $m=2$ uses N1 at $\bar\epsilon=0.34$, axis 0.7084664973, 40 rays and trials (6,3). Its angular count follows the MDIV 41 production route. [Stationary fixture](../neutral/neutral_surface_sensitivity.md#L19-L27) · [Static fixture](../../tests/neutral/test_static_tide.f90#L83-L103)

- Displacement F/H1 enter through `displacement_qnm_mod.f90:223`. IL enters through `potential_qnm_mod.f90:505`. Both call `qnm_tensor_grid_mod.f90:40`. Stationary sigma and static tide enter directly at `stationary_f_mode_mod.f90:111,470`. All reach `prepare_stationary_grid`.
- The perturbation radius is `s_gp(:n_s)` at `perturbation_grid_mod.f90:348`. `deriv_s_and_ss_1d` uses global DS at `ope_eq_mod.f90:198`. The background gets ray-interpolated at `perturbation_grid_mod.f90:384` and differentiated at line 388. J restricts the five derivative channels at lines 386–390, retaining coarse perturbation matrices and the native value channel. C differentiates the restricted values in the usual way.
- Displacement, IL and sigma bracket and Brent-solve the zero of $h(s;\text{value jets})-h_{\min}$ on each ray. The value channel is shared by C and J, including the donor centre metric and spin used for $h$. Fitted quadrature deposits density moments through the cutoff. The tide deposits to fixed $s=1/2$. Sources are `perturbation_grid_mod.f90:63–75,97–122`, `displacement_qnm_mod.f90:254–257`, `potential_qnm_mod.f90:537–541` and `stationary_f_mode_mod.f90:151–153,495–497`.
- Snapshots carry $r_e,\Omega_e,\Omega_c,M,M_0,M_p,T_{\rm kin},r_{\rm circ},h_c,r_p/r_e$, the s and μ nodes, and gama, rho, alpha, ww, enthalpy and omg. The driver reloads the same EOS and central density/pressure. Restriction uses the A3 call to `regrid_fields` with order 2. The driver verifies all six fields equal the donor values at the exact nested nodes, switches SDIV and DS, and calls production without equilibrium iteration.
- Strides donor 401/801/1601 to receivers 101/201/401 are (4,2,1)/(8,4,2)/(16,8,4). Strides 1601→801 and 3201→401 are 2 and 8. Own uses stride 1, and J(401,401) equals own. Static truncation preserves these strides on its shortened radial interval. The driver refused nonnested 401→301.
- Reuse from Q3 `equildonor/run-q3.sh` and `snapshot.f90:12`, plus A3 `audit/run-a3.sh` and `a3-case.f90:10`. The scratch driver wraps their snapshot/receiver bodies in `load_snapshot` and `transfer_background`, calls production setup and solves in `radial_roots`, `il_root`, `tide_value`, `sigma_value`, `radial_survey` and `il_survey`, and uses `start_clock`/`print_clock` for accounting. Search `rg -n 'prepare_stationary_grid|prepare_qnm_grid|surface_fitted_quadrature|surface_density_moments|regrid_fields' src` located the reused implementation. No repository functions were added. [Donor Q3](equilibrium_donor_audit.md#L82-L100) · [A3](qnm_surface_solver_audit.md#L72-L84)

For reference $R$, errors are signed $(O-R, O-J_{1601}, J_{1601}-R, C_{1601}-J_{1601})$. Re and tide use relative errors, IL Im is divided by $|\mathrm{Im}\,R|$, and spherical Im and stationary sigma are absolute. Orders are $\log_2|E_{101}/E_{201}|$ and $\log_2|E_{201}/E_{401}|$, with * marking a sign reversal. Richardson uses the order from the two consecutive signed frozen-J differences and tests against the assigned reference. The branch screen uses the fixed-receiver 801–1601 donor difference as a conservative proxy for the residual donor floor. The 201 screen is checked at 401 before deciding a 3201 run when feasible.

## Reference controls

- [M] Current own-201 IL gate $1.4149583987104 + 3.4340627138670\times10^{-4}i$, 24/24 assertions in `rotating_ci`. The pointwise snapshot calculation gives $1.41495839871045170 + 3.43406271385981218\times10^{-4}i$.
- [M] The old gate was $1.4151933216159 + 3.4372813093419\times10^{-4}i$. Reverting only the gama product weights from `230ce69` at `spin_workspace_mod.f90:107` reproduces all printed digits. The production-minus-legacy shifts are −1.66001e−4 in Re and −9.36378e−4 in Im relative to the old value. `spin_integration_mod.f90:257` consumes these weights. The owner adopted the current gate. [Old gate](qnm_test_mdiv41.md#L45-L48) · [Production pin changes](../core/gamma_g4_pins.md#L24-L30)
- [M] Archived own-401 static tide gate 0.0739027549368403 reproduced to 1.26e−13 absolute using its original equilibrium route and tolerance. The strict ladder uses the Wolfram value 0.0738907404656207 for accuracy. [Tide controls](../core/mdiv_floor.md#L37-L46)
- [M] OscillationTub N1 F = 942.9087728254724 Hz, H1 = 4646.181047595935 Hz. The F reproduces the archived value and H1 has one node.
- [M] OscillationTub SLy_SRq F = 1827.0550798716604 Hz, H1 = 6767.038525263218 Hz. The F reproduces the archived same-table value and H1 has one node. The conversion is $\omega=2\pi f\sqrt{10^{-15}/G}$ using `tests/CI/para_panel.f90:177,184`. [Spherical certificates](qnm_surface_moments.md#L91-L103)
- [M] The original IL own-101 seed recovered $(1.93056577674315677, 2.64621819302892321\times10^{-6})$, nodes (1,2), and failed the check at scratch `split_driver.f90:242`. At identical equilibrium and tolerance, seeding near the own-201 f-mode returned $(1.40666006195737481,3.51813300338101043\times10^{-4})$, nodes (0,0). This distinguishes convergence to the wrong root from absence of the target. The remaining IL seeds were taken from J(1601,801).

## Signed split and orders

Each tuple lists total, background, perturbation and jet effect. Full-precision absolute and relative components are in the [TSV](background_error_split.tsv).

| Channel | Units | 101 | 201 | 401 |
| --- | --- | --- | --- | --- |
| [M] N1 F Re | relative | 2.138e-3, 2.239e-3, -1.015e-4, 5.239e-6 | 5.744e-4, 5.802e-4, -5.822e-6, 2.349e-6 | 1.485e-4, 1.412e-4, 7.270e-6, 4.214e-7 |
| [M] N1 F Im | code | -1.466e-5, 4.298e-6, -1.896e-5, -2.453e-7 | -3.552e-6, 1.091e-6, -4.643e-6, -7.038e-8 | -8.913e-7, 2.509e-7, -1.142e-6, -1.772e-8 |
| [M] N1 H1 Re | relative | 6.313e-4, 6.654e-4, -3.414e-5, -3.715e-6 | 1.677e-4, 1.701e-4, -2.461e-6, -3.489e-7 | 4.318e-5, 4.120e-5, 1.984e-6, -2.504e-8 |
| [M] N1 H1 Im | code | -8.687e-4, 1.113e-5, -8.798e-4, -5.387e-7 | -2.115e-4, 4.341e-6, -2.158e-4, -2.211e-7 | -5.235e-5, 1.059e-6, -5.341e-5, -6.535e-8 |
| [M] SLy_SRq F Re | relative | 3.506e-3, 2.445e-3, 1.061e-3, 1.925e-4 | 1.441e-3, 5.519e-4, 8.888e-4, -1.489e-5 | 5.927e-4, 1.202e-4, 4.725e-4, -8.566e-6 |
| [M] SLy_SRq F Im | code | -4.818e-4, -5.552e-5, -4.263e-4, -3.224e-5 | -3.176e-4, -8.572e-6, -3.090e-4, -4.212e-7 | -1.752e-4, -1.845e-6, -1.733e-4, 7.413e-7 |
| [M] SLy_SRq H1 Re | relative | 2.204e-3, 1.047e-3, 1.157e-3, 1.545e-5 | 6.310e-4, 1.759e-4, 4.551e-4, -5.822e-6 | 2.427e-4, 2.939e-5, 2.134e-4, -2.137e-6 |
| [M] SLy_SRq H1 Im | code | -5.056e-5, -2.993e-4, 2.487e-4, 4.989e-5 | 1.531e-4, -7.853e-5, 2.316e-4, 3.568e-6 | 1.145e-4, -1.857e-5, 1.331e-4, -3.820e-7 |
| [M] IL f Re | relative | -6.179e-3, -6.068e-4, -5.572e-3, -4.552e-6 | -3.157e-4, -2.966e-4, -1.916e-5, -9.513e-7 | 1.016e-5, 1.367e-5, -3.510e-6, -1.804e-7 |
| [M] IL f Im | relative | 2.579e-2, -1.292e-2, 3.871e-2, -2.785e-3 | 1.274e-3, -3.932e-3, 5.206e-3, -5.216e-4 | 4.605e-4, -5.064e-4, 9.669e-4, -1.589e-4 |
| [M] k₂ | relative | 2.741e-3, 2.571e-4, 2.484e-3, 5.927e-4 | 6.633e-4, 7.300e-5, 5.903e-4, 1.559e-4 | 1.629e-4, 2.146e-5, 1.414e-4, 4.121e-5 |
| [M] σ | code | 2.842e-1, -3.726e-2, 3.214e-1, 2.375e-4 | -6.733e-3, -1.243e-2, 5.700e-3, 2.794e-5 | -1.812e-3, -2.735e-3, 9.230e-4, -1.172e-5 |

Orders at 101→201 / 201→401. An asterisk marks a sign reversal.

| Channel | Total | Background | Perturbation | Jet |
| --- | --- | --- | --- | --- |
| N1 F Re | 1.90 / 1.95 | 1.95 / 2.04 | 4.12 / -0.32* | 1.16 / 2.48 |
| N1 F Im | 2.05 / 1.99 | 1.98 / 2.12 | 2.03 / 2.02 | 1.80 / 1.99 |
| N1 H1 Re | 1.91 / 1.96 | 1.97 / 2.05 | 3.79 / 0.31* | 3.41 / 3.80 |
| N1 H1 Im | 2.04 / 2.01 | 1.36 / 2.03 | 2.03 / 2.01 | 1.29 / 1.76 |
| SLy_SRq F Re | 1.28 / 1.28 | 2.15 / 2.20 | 0.26 / 0.91 | 3.69* / 0.80 |
| SLy_SRq F Im | 0.60 / 0.86 | 2.70 / 2.22 | 0.46 / 0.83 | 6.26 / -0.82* |
| SLy_SRq H1 Re | 1.80 / 1.38 | 2.57 / 2.58 | 1.35 / 1.09 | 1.41* / 1.45 |
| SLy_SRq H1 Im | -1.60* / 0.42 | 1.93 / 2.08 | 0.10 / 0.80 | 3.81 / 3.22* |
| IL f Re | 4.29 / 4.96* | 1.03 / 4.44* | 8.18 / 2.45 | 2.26 / 2.40 |
| IL f Im | 4.34 / 1.47 | 1.72 / 2.96 | 2.89 / 2.43 | 2.42 / 1.72 |
| k₂ | 2.05 / 2.03 | 1.82 / 1.77 | 2.07 / 2.06 | 1.93 / 1.92 |
| σ | 5.40* / 1.89 | 1.58 / 2.18 | 5.82 / 2.63 | 3.09 / 1.25* |

## Donor and reference checks

| Channel | Units | 401/801 at p=101 | 401/801 at p=201 | 401/801 at p=401 | 3201 at p=401 |
| --- | --- | --- | --- | --- | --- |
| [M] N1 F Re | relative | 1.511e-4 / 2.592e-5 | 1.749e-4 / 2.991e-5 | 1.412e-4 / 3.249e-5 | -7.316e-6 |
| [M] N1 F Im | code | 2.680e-7 / 7.158e-8 | 1.874e-7 / 5.410e-8 | 2.509e-7 / 4.237e-8 | -1.377e-8 |
| [M] N1 H1 Re | relative | 3.845e-5 / 7.562e-6 | 4.085e-5 / 8.003e-6 | 4.120e-5 / 8.276e-6 | -2.044e-6 |
| [M] N1 H1 Im | code | 1.579e-6 / 2.879e-7 | 1.962e-6 / 3.240e-7 | 1.059e-6 / 3.241e-7 | -7.163e-8 |
| [M] SLy_SRq F Re | relative | 8.632e-5 / 1.108e-5 | 1.462e-4 / 2.316e-5 | 1.202e-4 / — | — |
| [M] SLy_SRq F Im | code | 5.321e-6 / 1.463e-6 | -2.277e-6 / -3.128e-8 | -1.845e-6 / — | — |
| [M] SLy_SRq H1 Re | relative | 2.700e-5 / 3.978e-6 | 3.620e-5 / 5.838e-6 | 2.939e-5 / — | — |
| [M] SLy_SRq H1 Im | code | -3.532e-5 / -6.475e-6 | -2.842e-5 / -4.948e-6 | -1.857e-5 / — | — |
| [M] IL f Re | relative | 1.422e-5 / 3.394e-6 | 1.401e-5 / 3.269e-6 | 1.367e-5 / 3.272e-6 | -8.361e-7 |
| [M] IL f Im | relative | -1.411e-3 / -5.906e-4 | -2.052e-4 / -5.683e-4 | -5.064e-4 / -1.152e-4 | -1.096e-5 |
| [M] k₂ | relative | -8.648e-5 / -3.483e-5 | -2.064e-5 / -1.289e-5 | 2.146e-5 / — | — |
| [M] σ | code | -2.881e-3 / -5.729e-4 | -2.750e-3 / -5.417e-4 | -2.735e-3 / -5.382e-4 | 9.649e-5 |

The donor table gives J(d,p) − J(1601,p), including own at (401,401).

## Root completeness

Production Loewner scans use the 15 kHz upper edge for both spherical stars and 11.5 for IL. Counts compare to frozen-1601 J at 401 using maximum-cardinality one-to-one matching, equal m and both node counts, and a 1% relative complex gap. Completion also requires zero unresolved windows in both surveys and recovery of the polished target. [Spherical gap convention](qnm_survey_robustness_3.md#L22)

| Case, m | p | Found/missed/extra | Unresolved windows | Status | Wall/CPU (s) |
| --- | --- | --- | --- | --- | --- |
| [M] n1 0 | 101 | 6/0/0 | 0 | 0 | 6.883/6.836 |
| [M] n1 0 | 201 | 6/0/0 | 0 | 0 | 16.518/16.367 |
| [M] n1 0 | 401 | 6/0/0 | 0 | 0 | 27.037/26.792 |
| [M] sly 0 | 101 | 6/0/0 | 0 | 0 | 8.354/8.326 |
| [M] sly 0 | 201 | 6/0/0 | 0 | 0 | 16.283/16.202 |
| [M] sly 0 | 401 | 6/0/0 | 0 | 0 | 29.861/29.692 |
| [M] il 2 | 101 | 1/10/11 | 0 | 0 | 11.576/11.537 |
| [M] il -2 | 101 | 1/10/10 | 0 | 0 | shared |
| [M] il 2 | 201 | 10/1/1 | 0 | 0 | 24.258/24.175 |
| [M] il -2 | 201 | 10/1/1 | 0 | 0 | shared |
| [M] il 2 | 401 | 11/0/0 | 0 | 0 | 49.087/48.799 |
| [M] il -2 | 401 | 11/0/0 | 0 | 0 | shared |

## Fixed-accuracy decisions and timings

| Case | p* | Donor* | Selected relative error | Decoupled wall/CPU (s) | Coupled SDIV, wall/CPU (s) | Derivative effect at p* |
| --- | --- | --- | --- | --- | --- | --- |
| N1 F | 201 | 1601 | -5.822e-6 | [M] 16.822/16.662 | 1595, 72.56/71.92 (extrapolated) | 2.349e-6 (above 1 ppm) |
| N1 H1 | 201 | 1601 | -2.461e-6 | [M] 16.822/16.662 | 847, 46.28/45.86 (extrapolated) | 3.489e-7 (below 1 ppm) |
| SLy_SRq F | — | — | — | — | 9677, 485.66/481.47 (extrapolated) | — |
| SLy_SRq H1 | — | — | — | — | 4049, 226.76/224.98 (extrapolated) | — |
| IL f | 401 | 801 | -2.384e-7 | [M] 52.540/52.260 | 403, 49.58/49.29 (extrapolated across sign change) | 1.804e-7 (below 1 ppm) |
| k₂ | — | — | — | — | 1589, 5.21/5.11 (extrapolated) | — |
| σ | — | — | — | — | — | — |

Equilibrium timings are wall/CPU in seconds. The TSV gives the setup, transfer, root, production solve and survey times at each measured grid.

| Equilibrium | 401 | 801 | 1601 |
| --- | --- | --- | --- |
| [M] n1 | 0.1863/0.1816 | 0.2207/0.2202 | 0.3224/0.3218 |
| [M] sly | 0.2035/0.2028 | 0.2610/0.2503 | 0.3628/0.3617 |
| [M] il | 0.2474/0.2473 | 0.3540/0.3533 | 0.5648/0.5644 |
| [M] tide | 0.1807/0.1804 | 0.2244/0.2240 | 0.3068/0.3064 |
| [M] sigma | 0.2299/0.2294 | 0.3263/0.3262 | 0.5003/0.4996 |

- [M] IL reference J(1601,801) = 1.415405e0 / 3.429692e-4 (Re / Im). Absolute 401–801 uncertainty is 4.968539e-6 / 3.316223e-7.
- [M] Stationary reference J(1601,801) = -1.018954e-1, with 401–801 uncertainty 9.229549e-4. The archived 12-ray near-zero value is historical. These runs use the configured axis at the current 40-ray resolution, without retuning the neutral axis.
- [M] Stationary equivalent axis displacements at 101 / 201 / 401 are (5.821e-4, -7.634e-5, 6.585e-4, 4.866e-7) / (-1.379e-5, -2.547e-5, 1.168e-5, 5.724e-8) / (-3.711e-6, -5.602e-6, 1.891e-6, -2.401e-8), in split order. These are linear equivalents using the archived mean slope −488.1237855. [Archived slope](../neutral/neutral_surface_sensitivity.md#L61-L66)
- [M] J(3201,401) − reference in Re or absolute σ for N1 F / N1 H1 / IL / σ is -3.329541e-8 / -2.140734e-7 / -6.152021e-6 / 1.019441e-3. For the N1 modes this corresponds to -4.591246e-8 / -5.990766e-8 relative.
  The 3201 branch triggered for N1 F/H1, IL and sigma. The p=201 donor screen was at least 10.97× smaller than the p=401 perturbation error for every channel of SLy_SRq and k₂.
- Richardson clears both bars only for N1 F im (-9.036534e-9), N1 H1 im (-8.370829e-7), k₂ (1.476857e-7). Parentheses are signed absolute extrapolated errors. Both N1 Re ladders change sign. The k₂ extrapolation is report-only and retains the fixed-grid falsifier.
- [M] 122 completed equilibrium, solve and survey invocations, including timing repeats. One-minute load 4.68–8.36, peak 1.826 GiB, zero new swapouts. Wall excludes lock waits. Stage clocks exclude EOS startup and snapshot disk I/O. All solver timings used one thread and the shared lock.

The fixed-accuracy threshold is $10^{-5}$ on Re or k₂. Choose the smallest tested p passing the perturbation and survey bars, then the smallest tested donor with $|J(d,p)-J(1601,p)|/|R|\le T/3$. The measured total error of the selected pair independently meets $T$. Sigma is report-only. Both tides and stationary solves have survey completeness N/A.

At 401, SLy_SRq F, SLy_SRq H1 and k₂ falsify the coarse-grid premise for this tolerance. N1 F/H1 pass at 1601→201 and IL passes at 801→401. The IL donor bar is a marginal pass at 3.27 ppm against 3.33 ppm. Native IL own-401 is a marginal miss at 10.16 ppm, with a 3.51 ppm Re reference uncertainty.

Coarse jets meet the 1 ppm jet-effect bar for N1 H1 and IL. The N1 F effect exceeds the bar, although its coarse-jet total is −3.473 ppm at the selected pair. The SLy cases, k₂ and sigma have no derivative-necessity verdict under this rule.

Each measured cost row uses the median of three runs, with equilibrium, fine jet preparation and transfer, and production survey combined. N1 F/H1 share one survey workload. [M] The three repeats each matched all 6 N1 roots or all 22 IL roots, with zero unresolved windows. No native case reached $T$ by 401. Extrapolations use the last own-error order to project to the next odd SDIV reaching $T$. Equilibrium clocks use the adjacent finest measured donor timings and work clocks use the 201/401 timings. The QNM workload uses the frozen-J survey as a proxy for a native survey, omitting its transfer stage. Tide uses its own production solve. The IL accuracy slope crosses a sign change and provides a weak cost comparator. There is no measured coupled cost at the target.

## Reproduction and scope

Scratch `/private/tmp/grass-error-split.rBvpNg`, export of GRASS `13f4a9192e4e335264f6bc9e10ebc5ce1e1374b1`. Release CI panel, gfortran and Accelerate. Use `cmake --build build --target grass_ci_lib -j 2` in scratch, then `bash build-lane.sh` to link the scratch hook before the production CI library. `build-lane-module-order.log` records the first module search failure. The hook's generated mod directory must precede the CI library's mod directory.

Run `bash remaining-controls.sh` for the tide and OscillationTub checks. IL gate logs are `control-il-rotating-ci.log` and `control-il-legacy-projection.log`. The EOS generator runs from `eos/Polytrope/` because its path is relative. The original failed invocations are retained. The SLy OscillationTub log was reduced from 345538459 to 106384737 bytes by zstd with verified MD5 round trip `7752318b9dc171b2d1ca78949e38cac6`.

Ladder commands are in `ladder-roots.sh`, `ladder-neutral.sh` and `ladder-il-reseed.sh`, with per-job namelists in `inputs/`. Keep the original wrong-mode log `diagnose-il-own101-original-seed.log`. The two N1 batch wrappers returned a shell EOF after an in-place edit of their live `run-row.sh`. Both file versions pass `bash -n` and `launcher-repro/aligned-live.log` reproduces the quote error only after live replacement. Both completed solver logs passed the swapout and result checks. Restarted only the missing rows using the finished launcher.

Use `ladder-surveys.sh` for the nine baseline surveys and `conditional-{n1,il,sigma}.sh` for the donor checks. Timing runs are in `final-costs.sh` and `final-costs-il.sh`. Reproduce data with `node reduce.mjs`, `node costs.mjs` and `node verify.mjs`. The TSV records one quantity per row, with run identity, units and grid sizes. Derived orders and projections have distinct run labels.

Dev advanced independently to the banner-print revision `06f3132`. Native QNM surveys and coupled runs beyond 401 remained unrun because no own result cleared the target at a measured grid. The SLy_SRq and k₂ donor floor screen left 3201 runs untriggered. No test pins or tracked solver sources were changed.
