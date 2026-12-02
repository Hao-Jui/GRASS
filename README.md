# GRASS

**General Relativistic Axisymmetric Spacetime Solver**

[![CI](https://github.com/Hao-Jui/GRASS/actions/workflows/ci.yml/badge.svg?branch=dev)](https://github.com/Hao-Jui/GRASS/actions/workflows/ci.yml)
[![Fortran](https://img.shields.io/badge/Fortran-2003-734F96)](https://wg5-fortran.org/)
[![License](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

GRASS computes rotating neutron-star equilibria in either General Relativity (GR)
or Scalar–Tensor (ST) gravity. The code integrates the field equations on a
compactified meridional grid, reads tabulated equations of state (EOS),
and outputs diagnostic profiles that characterise the equilibrium model.

- Latest release: `66dfd4e`
- v2: `8a7b201`
- v1: `6139a9f`

See [docs/CONTRIBUTING.md](docs/CONTRIBUTING.md) for the development workflow and
[docs/TESTING.md](docs/TESTING.md) for the full test/regression matrix.
The pure Fortran neutral-mode extension is described in
[docs/neutral_modes_plan.md](docs/neutral_modes_plan.md). `SHOOT_2D` with
`FIX2="neutral"` calls a stationary Einstein–fluid solver within the existing
mass/spin shooting. Other shooting modes do not invoke neutral solving.
The first implementation uses two metric fields; the N=1, m=3 branch has
Newtonian and relativistic benchmarks. m=2,4,5 are converged but differ from
the published tables by 5-8 % (see records/neutral/m45_gap.md); m=0 is deferred. See [measured results](records/neutral/physical_fmode.md).

---

## Quickstart

```bash
git clone https://github.com/Hao-Jui/GRASS.git
cd GRASS

# Build (CMake is the primary build system)
cmake --preset release
cmake --build build -j

# Run a single equilibrium model
./build/grass

# Run the full test suite
ctest --preset release
```

The release test preset runs 6 concurrent CTest jobs. Test outputs are in
`artefact/Cont/<test>/` and `artefact/Res/<test>/`. Production runs write
diagnostics to `Cont/` and the restart binary to `Res/res.rst`.

---

## Features

- Uniformly and differentially rotating, axisymmetric neutron-star equilibria.
- Tabulated EOS support (`p`, `e`, `h`, `n0` columns), monotone PCHIP
  interpolation in log-space with phase-transition handling.
- Compactified meridional grid with spectral-type interpolation.
- Newton 1D / 2D shooting solvers to match target bulk properties (M, M_b, J, χ, axis ratio).
- Adaptive 4-stage relaxation: Picard → Chebyshev → Anderson → Aitken δ².
- Restart binary (`Res/res.rst`, magic `GRASSRST01`) for warm starts.
- M–R sequence builder, scalar-burning helper for ST gravity.

---

## Requirements

| Component | Version | Notes |
|---|---|---|
| Fortran compiler | gfortran ≥ 11 (or any F2003) | tested gfortran 13 / 14 on macOS + Linux |
| CMake | ≥ 3.21 | primary build; presets need 3.21 |
| BLAS / LAPACK | OpenBLAS, Accelerate, MKL | linked dynamically |
| FFTW3 | optional | only if FFT-based diagnostics are enabled |

The legacy GNU Make build is preserved in `Makefile`; CMake is recommended.

---

## Build

### CMake (recommended)

Three presets defined in `CMakePresets.json`:

```bash
cmake --preset release      # -O3, native arch, no debug
cmake --preset debug        # -O0 -g
cmake --preset sanitizer    # -fsanitize=address,undefined

cmake --build build -j
```

Custom flags:

```bash
cmake -B build -S . \
  -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_Fortran_FLAGS="-O3 -march=native"
cmake --build build -j
```

### Make (legacy)

```bash
mkdir -p Cont Res
make
```

Binary lands at `build/bin/a.out`.

### Reproducibility

Builds are reproducible given identical compiler, BLAS implementation, and
flags. CI runs in three configurations (release, debug, sanitizer); see
[`.github/workflows/ci.yml`](.github/workflows/ci.yml).

---

## Run

```bash
./build/grass
```

The binary reads its run configuration from compile-time defaults in
`src/para_panel.f90` (theory, EOS file, rotation law, grid resolution,
shooting target). Edit and rebuild to change the active configuration.

Diagnostics:

| File | Contents |
|---|---|
| `Cont/properties.dat` | bulk quantities (M, M_b, J, χ, Ω_c, Ω_e, R, …) |
| `Cont/Omega.dat` | equatorial profile: r, Ω, h, c_s², F_j |
| `Cont/velocity.dat` | orbital velocity diagnostics (GR) |
| `Cont/hamiltonian.dat` | Hamiltonian-constraint field |
| `Cont/moment_tail.dat` | far-field multipoles |
| `Res/res.rst` | restart binary |

`M2`, `S3`, and `M4` are vacuum-GR Geroch--Hansen moments, normalised by
the printed ADM mass to powers 3, 4, and 5. The stdout/properties labels
explicitly include `GH`. Oblate mass quadrupoles have negative `M2`;
the sequence quantity is `Q_bar = -M2/chi^2`.
The native angular Green coefficients are rescaled by their leading radial
powers and fitted in inverse radius using QR, on `gh_fit_rmin` to
`gh_fit_rmax` in units of the coordinate equatorial radius, with polynomial
degree `gh_fit_degree` (defaults 10, 80, and 3).
The nonlinear conversion uses the asymptotic mass and angular momentum from
the same fit, including the quasi-isotropic `B0` and `B2` corrections;
see [Yagi et al., Eqs. (60)--(65)](https://arxiv.org/html/1403.6243v2#S3).
The printed coefficients use the same ADM-mass normalisation as the moments.
`B2` multiplies `U2(mu) = 4*mu^2 - 1`, and `omega30` multiplies `P3'(mu)`.
The log reports the maximum absolute change on increasing the degree by one
or doubling the inner fitting radius, in the order M2, S3, M4.
This is extraction sensitivity, not a total error estimate; resolution and
background accuracy must be assessed separately for scientific results.
An invalid fit or nonzero scalar field produces NaNs and an explicit status;
the vacuum-GR conversion is not applied to scalarised solutions.
`Cont/moment_tail.dat` retains its existing raw-coefficient format.

The **Axisymmetric modes** block follows the Geroch–Hansen diagnostics on
stdout and in the properties file. For uniform GR models without EOS phase
transitions, it lists every certified axisymmetric root below 15 kHz. Each
entry gives the radial displacement node counts `(N_e, N_p)` on the
equatorial and polar rays. Without rotation, F, H1, H2, … name the roots in
ascending frequency whose node count exceeds every earlier one; the other
roots follow unnamed. With rotation, a root is named by its dominant angular
degree l, the P_l family of displacement trials (l = 0, 2, 4, …) with the
largest share of the kinetic norm, printed after the name, and by its
equatorial node count n: F and Hn for l = 0, `<l>f` and `<l>p<n>` for
l ≥ 2 (`2f`, `2p1`, `4f`). A `?` marks unequal equatorial and polar node
counts, a share of at most 1/2, or a name that several roots carry. Roots with
0 < f < 2Ω/2π and a node pair other than (0,0) are in the inertial band: one
line gives their count and frequency range, and they are not listed.
Frequencies and imaginary parts are in Hz.
The imaginary parts are dominated by discretisation and have yet to converge.
An unstable root appears first, with zero real frequency and a negative
imaginary part whose magnitude gives the growth rate. MRcurve points on dev
bypass the block because they run with `output = .false.`.

---

## Configuration

All compile-time knobs live in the ignored local `src/para_panel.f90`.
CMake configuration and Make create it from tracked `tests/CI/para_panel.f90`
when missing; existing settings are preserved even when the CI panel changes.
Edit the local panel and rebuild for each production run. Mirror shared schema
and allocation-routine changes in both files; change the frozen CI defaults
only when intentionally updating a regression case.

Common local edits:

```fortran
integer :: active_theory  = THEORY_GR        ! or THEORY_ST
integer :: run_task       = shoot            ! shoot | OneModel | MRbuild
character(len=128) :: eos_file = "MPA1"      ! file under eos/<name>.dat
integer :: SDIV = 2 * res + 1                ! radial grid; res ~ 200
integer :: MDIV = 41                         ! angular grid
```

See `src/para_panel.f90` for the full list (rotation law, shooting target,
relaxation thresholds, output verbosity).

Test executables use the frozen parameter schema in
`tests/CI/para_panel.f90`; editing the production panel therefore does not
change regression fixtures.

---

## Repository Layout

```
src/
  main.f90                     program entry point
  para_panel.f90               ignored local production configuration
  core/                        EOS, grid, shoot, analysis, constraint, restart
    eos_mod.f90                PCHIP-interpolated tabulated EOS
    grid_mod.f90               compactified meridional grid
    shoot_mod.f90              Newton driver
    shoot_solver_*_mod.f90     1D / 2D / r_ratio shooters
    analysis_mod.f90           ADM mass, M_b, J, I, Love number
    constraint_mod.f90         Hamiltonian constraint
    starting_model_mod.f90     initial guess + single-model driver
    MRcurve_mod.f90            M–R sequence builder
    regrid_mod.f90             restart binary I/O
    sphere_mod.f90             spherical pre-iteration
    miscellaneous_mod.f90      converged-block printer
    scalar_burning_mod.f90     ST scalar-mass annealer
  theory/                      rotation solver + relaxation
    rotation_solver_mod.f90    outer loop on equatorial radius
    spin_integration_mod.f90   Green's-function targets, multipole projection
    spin_relaxation_mod.f90    4-stage relaxation orchestrator
    relaxation_mod.f90         Picard / Chebyshev / Anderson / Aitken kernels
    spin_workspace_mod.f90     geometry + workspace caching
    spin_updates_mod.f90       metric / scalar field updates
    spin_derivatives_mod.f90   grid derivatives (DGEMM-based when collocated)
    rotational_law_mod.f90     uniform / const-J / Uryu rotation laws
  tool/                        numerical utilities
    toolkit_mod.f90            interp, derivatives, integral accumulation
    ad_mod.f90                 forward-mode AD (dual numbers)
    cheb_mod.f90               Chebyshev / Legendre bases
    spectral_hub_mod.f90       spectral basis dispatcher
    brent_mod.f90              1D root finding
    nag_compat_mod.f90         adaptive quadrature (NAG-D01 drop-in)
    spline_mod.f90             1D spline (utility)
    lapack_interfaces_mod.f90  explicit BLAS / LAPACK interfaces

eos/                           EOS table files (user-supplied)
tests/                         unit + integration + regression + harness scripts
docs/                          supplementary notes
.omc/research/                 perf audit reports + microbenchmarks
```

---

## EOS Format

Plain-text table:

```
num_tab
e(1)   p(1)   h(1)   n0(1)
…
e(N)   p(N)   h(N)   n0(N)
```

Columns are physical quantities (CGS energy density and pressure;
dimensionless relativistic enthalpy `h = 1 + (e + p) / (ρ_0 c²)`; baryon
number density). The loader (`eos_mod::loadEos`) converts to log-space
and detects phase-transition rows automatically. PCHIP slopes are
precomputed once per EOS load for every direction the public API uses.

---

## Solver Data Flow

1. `initialize_theory()` — set GR / ST and compile-time constants.
2. `loadEos` — read EOS, build PCHIP slopes.
3. `make_grid` + `GridTrig` — compactified `s ∈ [0, SMAX]`, `μ ∈ [0, 1]`.
4. Task dispatch:
   - `OneModel` → single equilibrium via `initialize_starting_model`.
   - `shoot` → 1D / 2D Newton on bulk targets.
   - `MRbuild` → mass-radius sequence sweep.
5. `rotation_solver` outer loop on equatorial radius `r_e`:
   - Compute Green's-function targets (`spin_integration_mod`).
   - Apply 4-stage relaxation to drive metric + scalar to targets.
   - Convergence: `|r_e_new / r_e_old − 1| < 1e-7` (configurable).
6. `solution_properties` — global diagnostics.
7. `hamiltonian` — constraint check (Ham L2 ≲ 1e-10 at convergence).

---

## 4-Stage Relaxation Strategy

Implemented in `src/theory/relaxation_mod.f90` and orchestrated by
`spin_relaxation_mod.f90`.

| Stage | Regime | Method | Threshold |
|---|---|---|---|
| 1. Picard damping | `dif ≥ 0.1` | `x ← (1 − w) · x + w · target`, `w = 0.7` | `PICARD_THRESH` |
| 2. Chebyshev | `0.01 ≤ dif < 0.1` | 3-term recurrence on EMA-smoothed spectral radius | `CHEB_THRESH` |
| 3. Anderson | `dif < 0.01` | rank-3 Anderson, per-field | `N_ANDERSON` |
| 4. Aitken δ² | exponential tail | quadratic extrapolation when `ρ_obs` is locked | `N_MONOTONE` |

Typical run: 40–90 iterations total (5–7 Picard, 2–3 Chebyshev, 3–5
Anderson, 30–75 Aitken at ρ ≈ 0.85).

| Parameter | Default | Effect |
|---|---|---|
| `PICARD_THRESH` | 1.0e-1 | Picard → Chebyshev cutover |
| `CHEB_THRESH` | 1.0e-3 | Chebyshev → Anderson cutover |
| `w_picard` | 0.7 | Picard damping; lower for tighter coupling |
| `N_MONOTONE` | 5 | Aitken activation gate |
| `MAX_AITKEN_JUMP` | 10 | per-element Aitken safety bound |

---

## Validation

- Hamiltonian constraint norm `O(1e-10)` at convergence.
- M–R sequences cross-checked against published references (MPA1, APR4, …).
- `tests/integration/test_*` exercise GR-uniform, GR-constJ, GR-Uryu, and
  ST-uniform configurations with `1e-4` default reference-tolerance gates and
  documented per-field overrides.
- Restart round-trip (`test_restart`) validates writer / reader unit consistency.

See [docs/TESTING.md](docs/TESTING.md) for the full harness inventory.

---

## Citing GRASS

If you use GRASS in published work, please cite:

```bibtex
@software{grass,
  author = {Kuan, Hao-Jui},
  title  = {GRASS: General Relativistic Axisymmetric Spacetime Solver},
  url    = {https://github.com/Hao-Jui/GRASS},
  year   = {2026}
}
```

---

## License

MIT. See [LICENSE](LICENSE).

---

## Support

Open an issue with:

- compiler version + OS + build flags,
- a `Cont/properties.dat` excerpt or console log,
- the EOS file used (or its first 5 rows).

Pull requests welcome — see [docs/CONTRIBUTING.md](docs/CONTRIBUTING.md).
