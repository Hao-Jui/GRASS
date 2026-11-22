# Gama projection product weights

2026-11-21. Base `88c6369`, implementation `5dfde0f`, frozen CI panel, Release gfortran, Accelerate, one thread. Physical grids start at MDIV 41.

## Projection and call sites

Each column stores `W(j,n) = integral_0^1 sin((2n-1)*acos(mu)) * L_j(mu) dmu` on the existing angular nodes. The rule integrates sources of degree at most MDIV−1 in every column. In theta it uses an 8-point Gauss–Legendre rule on each panel between adjacent Lobatto nodes, with measure `sin((2n-1)*theta)*sin(theta) dtheta`. The exact harmonic measure reverses limits when changing from mu to theta, and compensated sums accumulate the signed cardinals. Setup costs O(MDIV² LMAX) operations and O(MDIV LMAX) memory, cached by the angular nodes. The reconstruction keeps its original pole limit.

Search `rg -n 'w_mu|angular_quad_weights|sin_theta|sin_2n_1_theta|P1_2n_1|sqr1mmu2|integrate_profiles|barycentric_diff_matrices|interp_stencil|allocate_workspace' src tests`.

| Weight and consumer | Angular factor |
|---|---|
| `spin_workspace_mod.f90:107`, `spin_integration_mod.f90:257` | Gama had an unpaired square root. LEG and CHEB use per-column weights. UNI still uses D01GAF with the unpaired square root. Reopen if any panel selects UNI. |
| `spin_workspace_mod.f90:89,109`, `spin_integration_mod.f90:220,232,242,271` | Even rho/scalar bases are Legendre polynomials. The omega factor is `sin(theta) P_l^1 = -(1-mu^2) P_l'`. Both basis factors are polynomial within the quadrature degree at MDIV ≥ 41. |
| `analysis_mod.f90:87–105,131–140`, `spin_updates_mod.f90:291` | The mass cross term, J and T/\|W\| pair the explicit sine with the sine in the fluid speed. Their geometric factor is `1-mu^2`. |
| `analysis_mod.f90:109–115`, `constraint_mod.f90:58–81`, `spin_integration_mod.f90:649–669` | The scalar energy and Hamiltonian use `1-mu^2` in squared angular terms. The volume and donut integrals use the ordinary angular measure. |

Added `barycentric_weights` by extracting the coefficient loop from `barycentric_diff_matrices` in `spectral_hub_mod.f90`. The differentiation callers are `grid_mod.f90:24,29` and `perturbation_grid_mod.f90:408`. In `toolkit_mod.f90`, `barycentric_terms` now supplies the terms and node-hit handling to `interp` and `gama_projection_weights`. The local `interp_stencil` applies the existing nine-node uniform stencil. The shared Gauss rule is `spectral_hub_mod.f90:55`. The scalar tabulated integrator at `:214` takes already tabulated values.
`allocate_workspace` owns the projection cache. Call sites are `rotation_solver_mod.f90:58,267`, `radial_neutral_mod.f90:72` and `axisymmetric_neutral_mod.f90:154`. `check_gama_weights` extends the existing `test_spectral` program.

## G1 weights

For column 1 the reference is `B((k+1)/2,3/2)/2`. For all columns let `I_u(k)` be the integral of `cos(theta)^k cos(2u theta)` over `[0,pi/2]`. Product-to-sum gives `(I_(n-1)-I_n)/2`. Integration by parts gives `I_(u+1) = (k-2u)/(k+2u+2) I_u`, so the reference is `(2n-1)/(k+2n) I_(n-1)`, including exact zeros. An independent derivation check recovered the same recurrence. Errors for all columns are divided by the sum of absolute terms in the contraction. The wrong-rule column gives its relative column-1 error on a constant.

| Grid | MDIV | Max Beta relative error | Max closed-form scaled error | Plain-rule error |
|---|---:|---:|---:|---:|
| LEG | 41 | 6.77236e-15 | 7.12624e-15 | 1.08044e-05 |
| LEG | 61 | 6.66134e-15 | 7.2921e-15 | 3.24029e-06 |
| LEG | 81 | 7.21645e-15 | 7.7953e-15 | 1.37538e-06 |
| LEG | 101 | 6.77236e-15 | 7.33409e-15 | 7.06794e-07 |
| CHEB | 41 | 7.21645e-15 | 7.49013e-15 | 3.06316e-06 |
| CHEB | 61 | 6.99441e-15 | 7.33406e-15 | 9.06558e-07 |
| CHEB | 81 | 7.43849e-15 | 7.87864e-15 | 3.823e-07 |
| CHEB | 101 | 6.88338e-15 | 7.79075e-15 | 1.95701e-07 |

Gate passed on both families. Worst column error `7.87864e-15` against `1e-14`. All eight plain-rule witnesses exceeded the bound. The spectral and interpolation executables reported 29/29 and 15/15.

## G2 spherical

GR uniform N1_K100 at central epsilon-bar 0.144384 and axis ratio 1. Fine 1-D TOV at step divisor 640000 gives code-unit M `0.05634322543802326` and circumferential R `0.38573091144491267`. The old data and TOV reference are from [the preceding MDIV sweep](../neutral/equilibrium_mdiv_sweep.md#s1-n1_k100-equilibrium). Core, theory, toolkit and CI panel sources have an empty diff between `f98ebf5` and `88c6369`. Errors are `value/reference - 1`. The radial limit is `(4*x_1601 - x_801)/3`.

| MDIV | 401 new ΔM / ΔR | 801 new ΔM / ΔR | 1601 new ΔM / ΔR | Old radial limit ΔM / ΔR | New radial limit ΔM / ΔR |
|---:|---:|---:|---:|---:|---:|
| 41 | -5.06907e-06 / -1.87657e-05 | -1.47481e-06 / -4.65528e-06 | -5.81652e-07 / -1.12727e-06 | +2.05265e-06 / +5.64635e-07 | -2.83933e-07 / +4.87310e-08 |
| 61 | -5.06907e-06 / -1.87657e-05 | -1.47481e-06 / -4.65528e-06 | -5.81652e-07 / -1.12727e-06 | +4.16821e-07 / +2.03453e-07 | -2.83933e-07 / +4.87310e-08 |
| 81 | -5.06907e-06 / -1.87657e-05 | -1.47481e-06 / -4.65528e-06 | -5.81652e-07 / -1.12727e-06 | +1.35103e-08 / +1.14405e-07 | -2.83933e-07 / +4.87310e-08 |
| 101 | -5.06907e-06 / -1.87657e-05 | -1.47481e-06 / -4.65528e-06 | -5.81652e-07 / -1.12727e-06 | -1.31080e-07 / +8.24800e-08 | -2.83933e-07 / +4.87310e-08 |

All four radial limits pass the `1e-6` thresholds. Across MDIV, the range width in relative M error went from `2.18373e-6` to `7.44e-15`, and in R error from `4.82155e-7` to `8.88e-16`.
The MDIV-41 spherical shifts in the radial limit are `-2.34e-6` in M and `-5.16e-7` in R. Scaling the old weight defect with `(MDIV-1)^-3` would put corresponding shifts at MDIV 21 near `-1.9e-5` and `-4.1e-6`. Those MDIV-21 numbers are estimates for the spherical background.

## G3 rotating

Fixed N1_K100 epsilon-bar 0.144384, uniform rotation, native LEG grids, identical CI flags and solver settings. Values below are M in solar masses, circumferential equatorial R_e in km, Omega in rad/s, J in units of GM_sun²/c, and T/|W|. The raw probe also records isotropic `r_e` in code units.

| Axis | SDIV | MDIV | M old → new | R_e old → new | Omega old → new | J old → new | T/\|W\| old → new |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.99 | 401 | 41 | 1.40633157387 → 1.4063039676 | 14.2237864355 → 14.2237589226 | 981.028499788 → 981.676354804 | 0.194548088146 → 0.194670594792 | 0.002370596017 → 0.0023737179014 |
| 0.99 | 401 | 61 | 1.40631218786 → 1.40630397245 | 14.2237670061 → 14.2237589685 | 981.48367827 → 981.676702787 | 0.194634159892 → 0.194670665609 | 0.0023727891675 → 0.00237371958952 |
| 0.99 | 401 | 81 | 1.40630745064 → 1.40630397297 | 14.2237623514 → 14.2237589714 | 981.594980827 → 981.676726996 | 0.194655209455 → 0.194670670578 | 0.00237332564003 → 0.0023737197065 |
| 0.99 | 401 | 101 | 1.40630575612 → 1.40630397122 | 14.2237606801 → 14.2237589506 | 981.634600675 → 981.676565134 | 0.194662700601 → 0.194670637796 | 0.0023735166208 → 0.00237371892133 |
| 0.99 | 801 | 41 | 1.40634043405 → 1.40631293974 | 14.2240325147 → 14.2240049104 | 980.792650099 → 981.440291476 | 0.194507518594 → 0.194630005795 | 0.00236950808292 → 0.00237262806913 |
| 0.99 | 801 | 61 | 1.4063211288 → 1.40631294662 | 14.2240130799 → 14.2240050153 | 981.247156207 → 981.440117774 | 0.194593472509 → 0.194629972542 | 0.00237169747929 → 0.00237262733903 |
| 0.99 | 801 | 81 | 1.40631640792 → 1.40631294428 | 14.2240083561 → 14.2240049643 | 981.358551639 → 981.440272174 | 0.194614544164 → 0.194630003074 | 0.00237223419085 → 0.00237262802375 |
| 0.99 | 801 | 101 | 1.40631472139 → 1.40631294369 | 14.2240066916 → 14.2240049561 | 981.398244262 → 981.440195486 | 0.194622051539 → 0.194629987583 | 0.00237242547321 → 0.00237262765358 |
| 0.80 | 401 | 41 | 1.54330453428 → 1.54327625276 | 15.9130811079 → 15.9130924317 | 4230.3936491 → 4230.4810042 | 1.09604581148 → 1.0960393316 | 0.0497677729498 → 0.0497699062924 |
| 0.80 | 401 | 61 | 1.5432862203 → 1.54327780567 | 15.913105493 → 15.913109014 | 4230.43484537 → 4230.46085673 | 1.09603660281 → 1.09603470381 | 0.04976929775 → 0.0497699339355 |
| 0.80 | 401 | 81 | 1.54328174236 → 1.54327818049 | 15.9131088796 → 15.9131103921 | 4230.45427113 → 4230.46528015 | 1.09603709217 → 1.09603629125 | 0.0497697709653 → 0.0497700403982 |
| 0.80 | 401 | 101 | 1.54327996069 → 1.54327813257 | 15.9131074002 → 15.9131081816 | 4230.45705963 → 4230.46270779 | 1.09603605654 → 1.09603564573 | 0.0497698445302 → 0.0497699828158 |
| 0.80 | 801 | 41 | 1.54332371999 → 1.54329557515 | 15.9133817787 → 15.9133928149 | 4230.30440545 → 4230.391902 | 1.09606646418 → 1.09606011843 | 0.049767853377 → 0.0497699839815 |
| 0.80 | 801 | 61 | 1.54330371729 → 1.54329534324 | 15.9133827658 → 15.9133862056 | 4230.36097063 → 4230.38700793 | 1.09606091397 → 1.09605905013 | 0.0497691615386 → 0.0497697967319 |
| 0.80 | 801 | 81 | 1.54329917114 → 1.54329562646 | 15.9133847175 → 15.9133861958 | 4230.37875991 → 4230.38978102 | 1.09606087483 → 1.09606008919 | 0.0497695953069 → 0.049769864335 |
| 0.80 | 801 | 101 | 1.54329733421 → 1.54329551493 | 15.9133835656 → 15.9133843296 | 4230.38111503 → 4230.38677017 | 1.09605969629 → 1.09605929351 | 0.0497696507775 → 0.0497697888715 |

MDIV spread in ppm, computed as `1e6*(max-min)/mean` over the four angular grids.

| Axis | SDIV | M | R_e | Omega | J | T/\|W\| |
|---:|---:|---:|---:|---:|---:|---:|
| 0.99 | 401 | 18.358 → 0.0038199 | 1.8107 → 0.0034263 | 617.57 → 0.37914 | 588.89 → 0.3893 | 1231 → 0.76045 |
| 0.99 | 801 | 18.284 → 0.0048862 | 1.8155 → 0.0073746 | 617.2 → 0.17699 | 588.6 → 0.17085 | 1230.2 → 0.30772 |
| 0.80 | 401 | 15.923 → 1.2491 | 1.7452 → 1.1287 | 14.989 → 4.7625 | 8.9002 → 4.2223 | 41.624 → 2.6945 |
| 0.80 | 801 | 17.097 → 0.18351 | 0.18468 → 0.53322 | 18.133 → 1.2131 | 6.1747 → 0.97467 | 36.115 → 3.9202 |

Spread shrank in 19/20 comparisons. At axis ratio 0.80 and SDIV 801, the circumferential-radius spread rose from 0.185 to 0.533 ppm. The isotropic coordinate-radius spreads also shrank in all four comparisons. The largest old-to-new shifts across G3 were 19.63 ppm in M, 1.94 ppm in R_e, 660.38 ppm in Omega, 629.73 ppm in J and 1316.92 ppm in T/|W|.

## G4 fixture plan

| Physical fixtures to move to MDIV 41 | Expected wall |
|---|---|
| Both `test_static_tide` rows (`test_static_tide.f90:65,84`) | Keep SDIV 201/401 by default, 801 opt-in. Per two-amplitude solve at 40 rays, SDIV 401 took 2.94 s, 0.539 GiB and 801 took 4.53 s, 1.075 GiB in the preceding sweep. SDIV 201 estimate 2.1 s, 0.27 GiB. Budget roughly 7–9 s per two-grid CTest including tied solves. |
| `fixed_mass.nml`, `reject_continuity.nml`, `reject_point.nml` | Each shoots a physical equilibrium. Previous ~13.5 s at 20 rays, estimated 55–110 s each at 40 if band factorization dominates. Retain the named rejection checks. |
| `test_neutral_dispatch.f90:54` and `test_restart.f90:24` | One-parameter shooting and restart. Estimate a few seconds per row. Preserve synthetic refusal grids. |
| QNM physical rows | Take the owner's landed resolution commit and use its row timings as the suite estimate. The prior full single-thread suite was 481 s before these resolution moves. |

The estimates above precede the rebased suite on the MDIV-41 QNM fixtures. The tide estimates use `/tmp/grass-tide-offset.cmfTLmzV/mdiv_logs/s2_tide_41_{401,801}.log`. Measured fixture costs, moved pins and the suite result are in [G4 regression references](gamma_g4_pins.md).

## Reproduction and resources

Scratch files and logs are in `/tmp/grass-gamma-product.waACUDyt`. Commands from that directory were `/bin/zsh ./run_gamma.zsh old` with the base library and `/bin/zsh ./run_gamma.zsh new` after copying the four changed sources to the export. This reused the prior scratch-generated N1_K100 EOS (SHA-256 `656d23e5aee0f695ce027c976977343bc2097f63923131e13c1486469790a351`). The first queue command omitted its scratch-directory argument and was stopped before launching a job. The corrected command used the absolute directory.

`logs/g1.log` reports `GAMA_MOMENTS` and `logs/{g2,g3}_*.log` report `EQUILIBRIUM`. The summary uses `awk -f summarize.awk` with the preceding S1 logs and those G2/G3 logs. There were 12 spherical solves and 16 rotating solves per variant. Peak RSS was 404.7 MiB for build, 70.4 MiB for probe link, 6.5 MiB for G1, 6.2 MiB for interpolation, 111.0 MiB for spherical equilibria, and 61.6 MiB for rotating equilibria. All 51 jobs used the shared mkdir lock and `/usr/bin/time -l`, with zero host swapouts.
