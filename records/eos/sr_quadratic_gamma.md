# Quadratic Γ surface in the GRASS spectral EOS generator

2026-11-20. Worktree `qnm_alg2`, detached from `3f4fe5500b487e0ce5b8af2c04e9f42ed9eab03d`.
Generator `856b162`, written-table checks `5a82040`, loading `804b5a1`, radial F measurements `42c0de3`.
The two measurement commits mark completed steps. Their generated tables and scratch evidence are local.

## Construction and provenance

`spectral_eos.F90:24–46,115–116` selects `low_density=quadratic_gamma_v1` and takes a decimal
`gamma_surface` with default 4/3. With $H=\log h$, $L=H_{\rm join}$, $f=H/L$,
$\Delta=\Gamma_0-\Gamma_s$, and $k=\Gamma_H(L)$, the crust uses
$\Gamma=\Gamma_s+(2\Delta-kL)f+(kL-\Delta)f^2$.
The vacuum integral of $d\mu/dH=e^H(1-1/\Gamma)$ gives $\mu(L)e^{-L}=p_0/(E_0+p_0)$.
In $t=h-1$, the regular mean and two Chebyshev pressure panels remove the analytic $1/(a_0 t)$ term
from $d\log p/dt$, where $a_0=1-1/\Gamma_s$.
Then $\rho c^2=p/\mu$, $E=\rho c^2(h-\mu)$ and $c_s^2=\Gamma\mu/h$.
For $\Gamma_s=4/3$, $p\propto t^4$ and $\rho,E\propto t^3$ at vacuum.

Celephais source under `include/Hydro/Margherita/Spectral/`:
`cold_spectral.hh:69–109` Chebyshev primitive, `:235–294` quadratic and vacuum root,
`:295–337` regular mean and pressure panels, and `spectral_cold_eos.hh:245–280` evaluation.
Certification in Celephais `docs/records/eos_surface_gamma_20261119.md:26–35` for the
quadratic and vacuum equation, `:37–42,51–59` for the normalization and thermodynamic
jet, and `:61–72` for the regular pressure and surface powers.

The physics deviation is the matching core. GRASS keeps Lindblom Table I in
$x=\log(p/p_0)$, with $k=\Gamma_0\gamma_1(E_0+p_0)/p_0$ by the chain rule.
Celephais uses the Table II enthalpy fit at `cold_spectral.hh:243`. The core keeps its
pressure nodes above $p_0$ and $x_{\rm end}=7.4$. Matching at $p_0,E_0$ sets the
core's enthalpy normalization and the reciprocal baryon-density normalization.
GRASS uses its Lobatto grid, DCT-I and Clenshaw evaluation with the GRASS coefficient
convention, the shared Brent solver, and standard stable evaluation of $\exp H-1$
and $\log(1+t)$. It samples the forward evaluator in the existing five-column file
format. It inserts a matching row at $p_0$, after crust rows uniform in $\log t$
starting at $t=10^{-9}$. The existing loader uses the first three rows of $\log p,\log n$
for its endpoint PCHIP slope and attaches the constant-Γ continuation
(`src/core/eos_mod.f90:143–161,226–241`).

Searches in GRASS and Celephais used `rg -n 'Cheb.*[Ii]ntegr|primitive|log1p|expm1|Gamma.*[Ss]lope|adiabatic_index' eos/SR_Lindblom src/tool <Celephais spectral headers>`
and exact-symbol searches for `brent_core`, `cheb_coeffs_dct1`, `cheb_get_val_point`, `chebyshev_lobatto_points`, and `build_table`.

| Added routine | Nearest existing body and reuse |
|---|---|
| `setup_quadratic_surface`, nested `vacuum_residual` | Celephais `cold_spectral.hh:236,262–289`. GRASS `solve_start` finds a crossing in pressure coordinate. The vacuum root calls `src/tool/brent_mod.f90:20`. |
| `integrate_primitive` | Celephais `cold_spectral.hh:71–109`. GRASS `src/tool/cheb_mod.f90:118,180` supplies coefficients and evaluation. The existing Gauss integral in `spectral_hub_mod.f90:218` serves caller-specified quadrature nodes. |
| `quadratic_gamma`, `surface_row` | Celephais `cold_spectral.hh:252–261`, `spectral_cold_eos.hh:245–280`. GRASS `adiabatic_index` and `build_table` evaluate the pressure-form spectral core. |
| `spectral_join_slope`, `setup_surface`, `build_quadratic_table` | Use `spectral_eos_mod.F90:310,409` for the core index and node integration. Setup supplies the pressure-to-enthalpy chain rule and assembles the quadratic crust, matching row and existing core. |
| `check_quadratic` | Extends `check_table.F90` with its existing centered `stencil`, `interpolate` and `read_table`. The off-grid join requires the first-law stencils to stay on their respective pieces. |

The `expm1` declaration binds the same library operation used by Celephais `cold_spectral.hh:289`.
The nearest GRASS body is `src/tool/toolkit_mod.f90:78`, whose module also depends on the solver parameter panel.

## Regeneration and validation

Commands below assume the worktree root as the initial directory. All builds and runs use
`locked.zsh`, with `/tmp/GRASS-suite.lock.d`, one job at a time, one thread, and `/usr/bin/time -l`.
The lane's scripts, key logs and numeric evidence are in `/tmp/grass-srq-3f4fe55`.

```sh
s=/tmp/grass-srq-3f4fe55
cd eos/SR_Lindblom
/bin/zsh "$s/locked.zsh" make -j1
/bin/zsh "$s/locked.zsh" ./spectral_eos name=SLy "out=$s/SLy_old.dat"
/bin/zsh "$s/locked.zsh" ./spectral_eos name=MPA1 "out=$s/MPA1_old.dat"
/bin/zsh "$s/locked.zsh" ./spectral_eos name=SLy low_density=quadratic_gamma_v1 out=../SLy_SRq.dat
/bin/zsh "$s/locked.zsh" ./spectral_eos name=MPA1 low_density=quadratic_gamma_v1 out=../MPA1_SRq.dat
/bin/zsh "$s/locked.zsh" ./check_table ../SLy_SRq.dat ref=none name=SLy low_density=quadratic_gamma_v1 e_check=2e15
/bin/zsh "$s/locked.zsh" ./check_table ../MPA1_SRq.dat "$s/MPA1_old.dat" name=MPA1 low_density=quadratic_gamma_v1 e_check=1e15
md5 "$s/SLy_old.dat" "$s/MPA1_old.dat" ../SLy_SRq.dat ../MPA1_SRq.dat
```

The measured G2 checks used the identical scratch copies generated in G1. The MPA1
scratch call passed `gamma_surface=1.3333333333333333`; G3 exercised the default and
used `cmp` against both checked files. An unknown model and surface indices 1.1, 2, and NaN all refused before writing.

| EOS | Legacy MD5 (matched) | Untracked SRq MD5 | Rows |
|---|---|---|---:|
| SLy | `b410e54ed448987d4e0eb38f06e2e024` | `ce6cc60a31ca995b20888d2f55ba76ce` | 10528 |
| MPA1 | `3f4045ae10275f3d3e6e3c17954d6672` | `a87d83b3b4a1fedbfa50861694f204f5` | 10576 |

| Check | SLy | MPA1 |
|---|---:|---:|
| First-law maximum relative mismatch, crust / core | 5.654e-12 / 3.126e-11 | 5.843e-12 / 3.530e-11 |
| Join mismatch $p,E,\Gamma,\Gamma_H$ | 0, 2.220e-16, 2.220e-16, 2.220e-16 | 0, 2.220e-16, 2.220e-16, 0 |
| Γ increases over every tabulated crust interval | 1.33333345528 → 2.68183161629 | 1.33333345752 → 2.77735767751 |
| Maximum $c_s^2$ through the model's central energy density | 0.78675973 | 0.68933005 |
| Surface density exponent, lowest decade | 2.99999753108 (819 rows) | 2.99999749176 (823 rows) |
| Generator Γ at first H = 1.00000008224e-9 | 1.3333334552809621 | 1.3333334575195495 |
| Loaded Γ | 1.33333345527851166 | 1.33333345751944443 |
| Loaded $\lvert\Gamma-4/3\rvert$ | 1.21945e-7 | 1.24186e-7 |
| Largest adjacent change of $\ln(dp/dE)$ | 0.0043803 | 0.0044832 |

The loader issued zero stiffness warnings (threshold 0.1, `src/neutral/neutral_result_mod.f90:25–28`).
MPA1 max $|\delta\ln p|=2.8422\times10^{-14}$ at fixed $E$ on 4645 common core nodes.
SLy first reaches $c_s^2=1$ at $E/c^2=2.91500770\times10^{15}$ g/cm³, $x=6.7706922$,
in the retained high-density part. MPA1 stays causal over its full table.
The ten-point Celephais evaluator comparison was not run per dispatcher ruling because the two core fits use different coordinates.

## OscillationTub reference and GRASS closure

Central energy densities are 2e15 g/cm³ for SLy and 1e15 g/cm³ for MPA1. The model is
nonrotating GR with angular background resolution 21, closure $n_\mu=8$, trial (8,0),
Jacobi $\alpha=0$, coefficient form, half surface weight and equilibrium tolerance 1e-12.
The existing sampled search uses the same seed conversion and tolerance interpolation as
[the surface-index calculation](../qnm/m0_surface_index.md).

The OscillationTub scratch directory is `ot_mpa1sr/srq_3f4fe55` in the archived
surface-index session's scratchpad. `$s/ot-dir` holds its full path. The scratch
`grass_to_ot.awk` uses all printed rows and 2000 ascending tail rows down to 0.01 of the
first rest density, using column 8 (Γ) from the GRASS loader log. It checks table ordering.
Scratch TOV caps the outer RK4 step at $0.05p/|dp/dr|$, keeps 17-digit background
outputs and stops on first crossing of the requested pressure. The radial integrator
uses each cell's normalized coordinate in the original RKF45 equations. With an
absolute radial coordinate, the nominal SLy run left a $5.51\times10^{-14}$ km
remainder in a $3.03\times10^{-9}$ km cell after three steps, triggering `HMIN=1e-12`
(`nag_compat_mod.f90:175`, `g4-ot-diag.key`). Normalized stepping resolves that endpoint.

```sh
# From the worktree root. Harness files and runner are in "$s/grass".
/bin/zsh "$s/locked.zsh" cmake --build build --target grass_ci_lib --parallel 1
root=$PWD
cd "$s/grass"
/bin/zsh "$s/locked.zsh" gfortran -ffree-line-length-none -O3 -march=native -I"$root/build/ci_mod" \
  qnm_surface.f90 "$root/build/libgrass_ci.a" -framework Accelerate -L/opt/homebrew/opt/fftw/lib -lfftw3 -o qnm_surface
/bin/zsh "$s/locked.zsh" ./qnm_surface SLy_SRq
/bin/zsh "$s/locked.zsh" ./qnm_surface MPA1_SRq
/bin/zsh "$s/locked.zsh" ./qnm_surface MPA1_SR 401 1e15
# In the OT scratch directory, make clean then make -j1 under the same lock.
# name=SLy_SRq or MPA1_SRq. gamma comes from g3-<EOS>-load.log.
/bin/zsh "$s/locked.zsh" awk -v "tail_gamma=$gamma" -f grass_to_ot.awk "$s/grass/eos/$name.dat" > "eos/$name"
# cutoff is the pressure of converted row 2001 / 10 (nominal) or / 100 (lower).
/bin/zsh "$s/locked.zsh" ./build/bin/a.out "$name" "$density" "$cutoff"
# Preserve each radial.dat as "$s/${name}_radial_nominal.dat" or "$s/${name}_radial_lower.dat".
/bin/zsh "$s/grass/closure_batch.zsh"
```

| EOS | F (Hz) | Target $p$, nominal → lower (dyn/cm²) | Reached $p$ (dyn/cm²) | Reached $E/c^2$ (g/cm³) | ΔF/F |
|---|---:|---:|---:|---:|---:|
| SLy_SRq | 1827.055079872 | 98282.62 → 9828.26 | 93465.89 → 9712.52 | 7.49079e-7 → 1.37100e-7 | 0 at printed precision |
| MPA1_SRq | 2871.723547372 | 112925.45 → 11292.54 | 110322.45 → 10901.62 | 8.78243e-7 → 1.54787e-7 | 0 at printed precision |

The OT bracket widths in $\omega^2$ were 7.94e-11 and 6.43e-11 relative.
Each of the six closure runs returned one certified root with status 0 and zero nodes
on both rays. The largest certificate estimate was 7.59e-11.
Errors use the nominal OT F with 7.69133e-4 per Hz. Observed orders use consecutive
halvings of spacing, based on absolute real, absolute imaginary and complex errors.

| EOS | $n_s$ | Re ω | Im ω | Re error (%) | Orders Re / Im / complex | Legacy Re error (%) |
|---|---:|---:|---:|---:|---|---:|
| SLy_SRq | 201 | 1.380906437876 | +7.028900020e-3 | −1.732215 | | −1.82 |
| SLy_SRq | 401 | 1.399947831146 | +1.452534529e-3 | −0.377195 | 2.20 / 2.27 / 2.20 | −0.75 |
| SLy_SRq | 801 | 1.404582782484 | +1.746170125e-4 | −0.047363 | 2.99 / 3.06 / 3.00 | −0.29 |
| MPA1_SRq | 201 | 2.147435189981 | +5.047236763e-2 | −2.775439 | | −2.81 |
| MPA1_SRq | 401 | 2.196931310181 | +9.311314706e-3 | −0.534515 | 2.38 / 2.44 / 2.40 | −1.28 |
| MPA1_SRq | 801 | 2.207359936660 | +1.002223175e-3 | −0.062362 | 3.10 / 3.22 / 3.14 | |

Both 401 real errors miss 0.1%. The 401 $|\Im\omega|/\Re\omega$ misses 1e-3
for SLy marginally (1.03756e-3) and for MPA1 (4.23833e-3). Both are report-only targets.

| EOS / solver | Legacy $M/M_\odot$ | SRq $M/M_\odot$ | Legacy $R$ (km) | SRq $R$ (km) | Δ$M/M_\odot$ | Δ$R$ (km) |
|---|---:|---:|---:|---:|---:|---:|
| SLy / GRASS 401 | 1.988789605 | 1.988826476 | 10.422142 | 10.428695 | +3.69e-5 | +0.006553 |
| SLy / OT | 1.988180989 | 1.988178829 | 10.4210 | 10.428758 | −2.16e-6 | +0.007758 |
| MPA1 / GRASS 401 | 2.004270397 | 2.004274455 | 12.053048 | 12.061283 | +4.06e-6 | +0.008236 |
| MPA1 / OT | 2.0036446 | 2.003636953 | 12.0515 | 12.061340 | −7.65e-6 | +0.009840 |

Controls are from `records/qnm/m0_surface_index.md:85–99` and `HANDOFF.md:255–259,293–306,323–336`.
The old MPA1 radius alone comes from the permitted background-only 401 run
(`g4-grass-MPA1_SR-401-background.log`). The archived OT values use the earlier finite cutoff.
The tabulated quadratic crust joins the spectral core at $H=0.0173230460,0.0160100749$
and $\rho=2.03273,2.02413\times10^{14}$ g/cm³ for SLy and MPA1 respectively.
The old constant-Γ continuations start at printed $E/c^2=7.84528,8.18509\times10^{13}$ g/cm³.
The new constant-Γ continuations start at $4.37417,5.02586\times10^{-6}$ g/cm³.
The GRASS 401 models gain 6.6 and 8.2 m in radius with mass shifts of $+3.69\times10^{-5}$
and $+4.06\times10^{-6}$ solar masses.

G1 build 1.06 s, generators 0.05–0.13 s each. G2 build 0.54 s, both checks 0.18 s total.
G3 library and harness builds 2.03 s, both generations and loads 0.23 s.
G4 four OT endpoint runs 51.07 s wall and 50.73 s CPU, including diagnostic output.
The `.key` files retain cutoff, failure, and timing lines from 1.93 GB of scratch traces.
The six GRASS closures used 103.11 s wall and 102.88 s CPU. Peak RSS 4.582 GiB.
Swap stayed at 1434.44 MiB and the newest Jetsam report remained the 14:15 entry.

Open. The owner decides whether to adopt the new tables. The observed refinement orders
cover two halvings at the two specified central densities. The 401 accuracy targets
remain open and the cause of the residual error is unisolated.
