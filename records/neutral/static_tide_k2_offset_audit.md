# Static tide k2 converged-offset audit

2026-11-21. N1_K100, epsilon_bar = 0.144384, SDIV = 401 and 801, MDIV = 9
(eight stationary rays). Worktree `bdd0d41d2e9a6918e4510559784796d82e400179`.
The same landed Release library and CI panel supplied all 2-D coefficients.
Errors are `k2/k2_ref - 1` and the order-2 estimate is `(4*k2_801-k2_401)/3`.

## Attribution

The spherical equilibrium's angular Green-function projection accounts for
99.88% of the extrapolated deficit in this case. Two terms contribute with
opposite signs. The larger term is spurious even multipoles of the rho
source. The basis at `src/theory/spin_workspace_mod.f90:86` is projected at
`src/theory/spin_integration_mod.f90:217–224`, and reconstructed over the
full set at line 391 before the spherical branch at line 402.
At MDIV=9 the nonmonopole quadrature integrals are below 1.4e-16 through
ell=14, then 3.66437e-6, 4.83431e-4 and 9.08562e-3 at ell=16,18,20. The exact integrals vanish.

The opposing term is the first gama projection at
`src/theory/spin_workspace_mod.f90:91` and
`src/theory/spin_integration_mod.f90:254–261,402–405`.
The rule in `src/core/grid_mod.f90:22–24` integrates sqrt(1-mu²)
as 0.784470643995, compared with pi/4 = 0.785398163397.

After `GridTrig`, the scratch probes zeroed nonmonopole `P_2n` columns and
normalised `sin_2n_1_theta(:,1)`. Both grids, the EOS, the stationary
equations, and the primary match at s=0.60 were fixed.

| Spherical equilibrium inputs building the tide | k2 at 401 | k2 at 801 | Relative errors at 401 / 801 | Extrapolated relative error |
|---|---:|---:|---:|---:|
| Landed | .073854310502 | .073845461664 | −4.93025e-4 / −6.12780e-4 | −6.52699e-4 |
| rho monopole only | .073912827928 | .073903774294 | +2.98921e-4 / +1.76393e-4 | +1.35551e-4 |
| Exact gama weight only | .073844243727 | .073835394028 | −6.29263e-4 / −7.49031e-4 | −7.88953e-4 |
| Both | .073902754937 | .073893700422 | +1.62598e-4 / +4.00586e-5 | −7.87858e-7 |

The two changes shift the signed error by +6.55623e-4 / +6.52839e-4.
The finite-grid residuals are 33.0% / 6.54% of the original magnitudes.
The raw 90% criterion fails at 401. The shifted residual falls by a
factor of 4.06 between grids and extrapolates to 0.12% of the original floor.

## M0–M3

M0 repeated the landed same-build probe. All `TIDE`, `TIED` and `PAIR2`
lines matched the saved run byte for byte. The 801 primary result is
.073845461663539072 (−6.1278093e-4 against the rounded prior reference).

M1 repeated `STATIC_TOV` at both grids. The 1-D values are
k2 = .073881941873634074 and y = .86605614661202035, versus the
Wolfram k2 = .0738907404656207 and y = .8659280276021700
(`tests/neutral/test_static_tide.f90:19`). The 1-D relative error is
−1.19076e-4, 24.2% / 19.4% of the as-run 2-D deficits.

| SDIV | M2 outer s | k2 at match s=.60 | s=.65 | s=.67 |
|---:|---:|---:|---:|---:|
| 401 | .70 | .073854310502 | .073873138924 | .073886913674 |
| 401 | .80 | .073854310502 | .073873138924 | .073886913674 |
| 401 | .90 | .073854310502 | .073873138924 | .073886913674 |
| 801 | .70 | .073845461664 | .073859347296 | .073869693588 |
| 801 | .80 | .073845461664 | .073859347295 | .073869693588 |
| 801 | .90 | .073845461664 | .073859347296 | .073869693588 |

K1 extending the domain changes k2 by at most 1.11e-13 absolute at
fixed match. K2 moving the match to s=.67 recovers 89.5% / 53.5% of
the raw gap. At the primary match, replacing the global mass by the
local spatial/lapse Schwarzschild masses changes k2 by
−7.54e-6/−8.52e-6 at 401 and −5.86e-6/−6.94e-6 at 801.
Replacing only the areal Jacobian using the spatial mass changes it by
+2.31e-6 / +2.49e-6. These substitutions test
`src/neutral/nonaxisymmetric/stationary_f_mode_mod.f90:537–540,550–557,608–625`.
K3 `full_model=.true.` at the primary match gives .0738543105014044 /
.0738454616639181, shifts of −1.59e-13 / +3.79e-13.

## M4–M5

| Background | M / sqrt(K) | R / sqrt(K) | M/R |
|---|---:|---:|---:|
| Landed 401 | .140050969856 | .958397469909 | .146130362666 |
| Landed 801 | .140051529034 | .958411803540 | .146128760640 |
| Landed extrapolated | .140051715427 | .958416581417 | .146128226642 |
| Spherical projection extrapolated | .140015933956 | .958562292976 | .146068685344 |
| GRASS fine 1-D | .140015972702 | .958562246788 | .146068732804 |
| Wolfram fixture | owner run | owner run | .146068709455 |

Fine GRASS TOV changes the radial step divisor from 10000 to 640000 in
scratch (`src/core/sphere_mod.f90:135`). Its k2 error falls to −1.89e-6
with the same EOS, supporting the reference at the scale of the audit. Against fine GRASS
TOV the landed extrapolated M and R are +2.553e-4 and −1.520e-4 relative.
The Wolfram closed formula at the reference y gives dk2/dC = −.41015867.
The measured compactness excess alone predicts relative k2 shifts of
−3.422e-4 / −3.333e-4 and −3.303e-4 in the extrapolate.

The CI constants are G = 6.67408e-8 cgs, c = 2.99792458e10 cm/s,
Msun = 1.98847e33 g, KAPPA = 1e-15 c²/G, KSCALE = G KAPPA/c⁴
(`tests/CI/para_panel.f90:176–185`). The table generator uses K=100,
rho_uni=1.61930347e-18 and prs_uni=1.80171810e-39
(`eos/Polytrope/make_gamma_tab.f90:17–27,78–90`).
The pressure conversion factor differs from the density-based one by
1.85e-9. The central input follows `tests/neutral/test_static_tide.f90:77`,
so K_code=.161930347 and the Wolfram scaling uses K=G=c=1 with
rho_c=.128 and epsilon_bar=.144384 (`wolfram/verify_static_tide_limit.wls:97–118`).
The loaded tail measures Gamma=2, a=1, K=.161930346700, and a
3.43e-15 relative energy mismatch at the join.

M5 compared the existing interior-extrapolated surface y with the exterior
fit propagated to the surface through the same closed form. Against
y_ref=.865928027602, the interior errors go from +2.451e-4 / +2.107e-4
to +5.226e-5 / +1.710e-5. The exterior y errors go from
+1.733e-4 / +3.211e-4 to −1.996e-4 / −4.912e-5.

## Reproduction

Logs and drivers are in `/tmp/grass-tide-offset.cmfTLmzV`. Run
`run_probe.zsh split|domain|model|angular|rho|spherical` one stage at a time.
`run_fine_tov.zsh` runs the fine 1-D check. The split runner initially
failed to execute the lock wrapper, then succeeded with zsh. Peak RSS
276545536 bytes and every measured job reported `HOST_SWAPOUT_DELTA 0`.

Owner run `/tmp/grass-tide-offset.cmfTLmzV/run_reference.zsh` prints
Wolfram M, R and dk2/dC along the sequence and at fixed y under lock and
10 GiB watchdog. Wolfram and the full suite were not run here.
