# Spherical equilibrium at MDIV 41–101

2026-11-21. Measurement only on the landed CI library. The tide, moments,
workspace, mass and TOV module sources match dev `f98ebf5` byte for byte.
Every 2-D model used `r_ratio=1`, GR and the Legendre–Lobatto grid.

## S1. N1_K100 equilibrium

Central epsilon-bar .144384. Relative errors below are `M/M_1D - 1`
and `R/R_1D - 1`, where R is the circumferential radius.
The 1-D reference at divisor 640000 gives `M=.05634322543802326`,
`R=.38573091144491267` in code units.
Equilibrium M and R come from `src/core/analysis_mod.f90:134,173`.
The radial limit uses `(4*x_1601 - x_801)/3`. The successive differences
give orders 2.0087 (mass) and 1.9998 (radius) at each MDIV.
Coarse-pair limits differ from the reported fine-pair limits by at most
7.21e−9 in M and 5.47e−10 in R.

| MDIV | 401 ΔM / ΔR | 801 ΔM / ΔR | 1601 ΔM / ΔR | Radial limit ΔM / ΔR |
|---:|---:|---:|---:|---:|
| 41 | −2.73243e−6 / −1.82498e−5 | +8.61789e−7 / −4.13937e−6 | +1.75494e−6 / −6.11367e−7 | +2.05265e−6 / +5.64635e−7 |
| 61 | −4.36830e−6 / −1.86109e−5 | −7.74053e−7 / −4.50055e−6 | +1.19103e−7 / −9.72549e−7 | +4.16821e−7 / +2.03453e−7 |
| 81 | −4.77162e−6 / −1.87000e−5 | −1.17737e−6 / −4.58960e−6 | −2.84209e−7 / −1.06160e−6 | +1.35103e−8 / +1.14405e−7 |
| 101 | −4.91621e−6 / −1.87319e−5 | −1.32196e−6 / −4.62153e−6 | −4.28799e−7 / −1.09352e−6 | −1.31080e−7 / +8.24800e−8 |

| MDIV | Largest nonmonopole rho quadrature | First gama weight relative defect | Change in extrapolated ΔM / ΔR when gama weight is exact |
|---:|---:|---:|---:|
| 41 | 9.27e−17 | −1.08044e−5 | −2.33659e−6 / −5.15904e−7 measured |
| 61 | 1.25e−16 | −3.24029e−6 | −7.00754e−7 / −1.54722e−7 measured |
| 81 | 8.98e−17 | −1.37538e−6 | −2.97444e−7 / −6.56737e−8 inferred |
| 101 | 1.80e−16 | −7.06794e−7 | −1.52853e−7 / −3.37491e−8 inferred |

The monopole-only rho probe returns identical printed M and R at every
tested radial grid at MDIV 41 and 61. At all four MDIV the nonmonopole
integrals are at roundoff. The rho weight and projection are at
`src/theory/spin_workspace_mod.f90:86` and `spin_integration_mod.f90:217–224`.
The surviving term is the first gama weight, whose analytical integral
is π/4 (`spin_workspace_mod.f90:91`,
`spin_integration_mod.f90:254–261,402–405`). At 41, its correction leaves
radial-limit M and R errors of −2.84e−7 and +4.87e−8. The correction's
mass shift varies by less than 4.8e−11 across each radial ladder.
The last two table cells scale the MDIV-41 measured response by the measured
weight defect. The same scaling predicts the MDIV-61 intervention to 1.4e−12
and accounts for the variation of the native radial limits across all four MDIV.

## S2. Static tidal k₂

Primary match `s=.60`, domain to `s=.70`, two amplitudes, MDIV−1 rays.
Reference `k2=.0738907404656207`. The radial limit assumes order 2.
The solver's predicted memory for the eight grids spans 0.541–6.206 GiB
(`stationary_f_mode_mod.f90:457–469`).

| MDIV | k₂ at 401 | k₂ at 801 | Radial-limit k₂ | Relative error of limit |
|---:|---:|---:|---:|---:|
| 41 | .073902847086920 | .073893792579255 | .073890774410034 | +4.59387e−7 |
| 61 | .073902782573162 | .073893728060169 | .073890709889171 | −4.13806e−7 |
| 81 | .073902766667218 | .073893712152547 | .073890693980990 | −6.29100e−7 |
| 101 | .073902760964946 | .073893706450300 | .073890688278751 | −7.06271e−7 |

All eight solved. MDIV 41 passes the radius and k₂ thresholds, and its
mass error exceeds 1e−6. Exact gama weighting removes that failure.
MDIV 61 is the first tested grid that passes all three N1_K100 thresholds.

## S3. SLy_SRq equilibrium

Central energy 2e15 g cm⁻³, table MD5
`ce6cc60a31ca995b20888d2f55ba76ce`.
The scratch 1-D runs differ only in `sphere_mod.f90:135`'s step divisor.

| 1-D divisor | M | R |
|---:|---:|---:|
| 640000 | .08002225463888531 | .28418869127301560 |
| 2560000 | .08002225463889751 | .28418912880829522 |

The mass split is +1.53e−13 relative and passes the 1e−7 check. The radius
split is +1.54e−6 and fails it. The 2-D errors use the finer 1-D reference.
To express the table relative to the coarser TOV, add +1.53959e−6 to the
radius errors at the printed precision. The mass columns agree at that scale.

| MDIV | 401 ΔM / ΔR | 801 ΔM / ΔR |
|---:|---:|---:|
| 41 | +3.15192e−5 / −1.45196e−5 | +2.79284e−6 / −1.48193e−6 |
| 61 | +2.72213e−5 / −1.55461e−5 | −1.50486e−6 / −2.50839e−6 |
| 81 | +2.61616e−5 / −1.57992e−5 | −2.56444e−6 / −2.76146e−6 |
| 101 | +2.57817e−5 / −1.58899e−5 | −2.94431e−6 / −2.85219e−6 |

## Commands and resources

Run `/bin/zsh ./run_mdiv_sweep.zsh backgrounds` then
`/bin/zsh ./run_mdiv_sweep.zsh tides`. Summarise with
`awk -f summarize_mdiv.awk mdiv_logs/*.log`. All cases take
`/tmp/GRASS-suite.lock.d` and run through `/usr/bin/time -l`.
The scratch build initially expanded zsh's `$@` in the sed command for
the TOV step. Escaping the dollar produced both expected divisors in source.

Peak RSS was 70.5 MiB for the build, 9.4 MiB for 1-D TOV, 108.4 MiB for
native equilibria, 69.6 MiB for projection probes and 6.123 GiB for tides.
All 43 jobs had zero host swapouts. No solver memory-guard refusals.
No MDIV below 41 or at 161, no SLy_SRq tide and no new Wolfram run.
