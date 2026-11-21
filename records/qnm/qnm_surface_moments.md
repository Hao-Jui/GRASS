# QNM metric matter source on fixed native cells

2026-11-21, starting commit `86a47a3`. Gates follow [the surface weights design](qnm_surface_weights_design.md).
The archived harnesses and baseline hashes are available at `f5c8f03`. Historical commands use that revision.

## Frozen legacy control

`tests/qnm/surface_moments_run.sh build/qnm_surface_fixture tests/qnm/surface_moments/legacy.nml` used the base export and `LEGACY_SURFACE_RULE`.
Only the native metric-source cutoff, enthalpy and maps changed. The strict donor, fitted quadrature, trials,
projection and Gram were frozen. The root crossed from cut index 200 to 201 on all eight rays.

| Offset / h | Re F | Im F | Reduced residual |
|---:|---:|---:|---:|
| -1e-7 | 1.4196948631399846 | -0.003605512868633278 | 2.9983e-17 |
| +1e-7 | 1.3999478375919849 | +0.001452533865950513 | 5.5135e-17 |

G5 passed. Both roots were nodeless and the paired relative gap was `1.4358338313561137e-2` against `1e-3`.
SLy_SRq EOS SHA-256 `7b3478128ac365f4792a64cb7f9e7147c3cf6daeadaf6baf1f7e65fc2b93df48`.

## Implementation and reuse

- `surface_density_moments` (`src/perturbation/perturbation_grid_mod.f90:127`) replaces the two archived
  QNM weight routines (`86a47a3:src/qnm/potential/potential_qnm_mod.f90:1407–1451`). The nearest other
  integral is `surface_truncated_integrals` (`src/core/analysis_mod.f90:236`), which appends a zero
  endpoint and returns a scalar integral per ray. The new operation deposits finite responses on individual
  rows. It reuses the native first integral at `perturbation_grid_mod.f90:113`, the EOS PCHIP/Hermite and
  `pe_at_h` (`src/core/eos_mod.f90:196,300,324,639`), and `gauss_legendre` (`src/tool/spectral_hub_mod.f90:55`).
- `surface_power_moments` (`perturbation_grid_mod.f90:291`) and `tail_prefactor` (`:275`) use the
  existing EOS power and join (`eos_mod.f90:483–525`). The EOS supplies a point value. The new helper
  integrates the power times a linear prefactor and two native basis functions. `add_crust_panel` (`:256`)
  applies the existing Gauss and EOS evaluations on one knot-resolved subinterval. `knot_residual` (`:249`)
  supplies the Hermite bracket function to `src/tool/brent_mod.f90:20`. `smoothstep` (`:242`) supplies
  the clamped cubic blend in both coordinates. `hermite_eval` is the nearest interpolation body and assumes
  a located segment. A search for expanded cubic taper forms found no existing clamped blend.
- `impose_source_surface` (`tests/qnm/qnm_surface_fixture.f90:115`) calls the existing prepare/solve route
  (`src/qnm/quasiradial/displacement_qnm_mod.f90:176,1017`) with only the metric source cutoff overridden.
  `polish_pointwise_roots` (`tests/qnm/test_qnm_band_survey.f90:300`) calls the same pointwise solver for pins.
  `surface_n1_reference` uses OscillationTub `tov_tab` and `radial_modes` from the scratch copy.
- Searches `rg -n 'surface_cell_weights|surface_density_weights|uniform_background_enthalpy' src/` and
  `rg -n 'surface_truncated_integrals|pchip_slopes|hermite_eval|gauss_legendre|power_moment|smoothstep' src tests`
  identified the replaced call sites, reusable numerical bodies and the nearest scalar integral.
  `wolfram/qnm_surface_density_moments.wl` returned `{{True, True, True}, True, True, True}` through the
  Formosa RSS watchdog. Independent audit checked the Taylor and primitive branches, the EOS normalization,
  the displacement gradient separation and the IL phase derivative.

The audit corrected the spacelike-ray check and a moving clipped tail sample. The diagnostic seven-root gap was
`2.5246e-13`, overlap `0.9999999999695`. At N1 801, `atos` located a Brent stop in `surface_density_moments`
where `t → s` rounding exceeded the tolerance. The qualified runs use fixed endpoints and local Hermite coordinates.

N1 scratch preparation first printed 93 repeated radii (zero invalid thermodynamic rows), then stopped at integrator flag 6 after widening profile precision. Neither attempt returned a radial root.
The `1e-16 km^-2` stopping pressure is `1.04e-5 km` inward of the low-pressure endpoint, before the ODE minimum step. `n1-reference.nml` fixes central energy and the converted GRASS N1 EOS.

## G0 and G1

`ctest --test-dir build -R '^test_qnm_surface_moments$' -V` passed 40 checks and made zero eigenvalue solves.
Scaled max errors for constant, affine, SLy-power and thin-tail cases were respectively
`6.661338147750939e-16`, `7.035071715891879e-16`, `1.828087187614180e-15` and `2.848418002095071e-15`
against `5e-13`. SLy `q=2.999998902493797` and N1 `q=1`. The upper dry receiving row gained a nonzero
moment. Fully dry rows stayed zero. Invalid cutoff, cell width, geometry, and nonfinite inputs were refused.

`tests/qnm/surface_moments_fixture.sh <scratch> crossing` used one 401×8 strict donor, MDIV 21 and trials (8,0).
All seven roots were nodeless and admitted. Each displayed cut index applies to all eight rays.

| Offset / h | Cut index | Re F | Im F | Reduced residual |
|---:|---:|---:|---:|---:|
| 0 | 200 | 1.4060623752060823 | -1.8346754522751874e-4 | 1.3939e-16 |
| -1e-3 | 200 | 1.4060325519666110 | -1.7565972588593214e-4 | 1.2640e-16 |
| +1e-3 | 201 | 1.4060921845825578 | -1.9127050573593415e-4 | 1.8296e-16 |
| -1e-5 | 200 | 1.4060620770350054 | -1.8338948931086006e-4 | 1.3608e-16 |
| +1e-5 | 201 | 1.4060626733765260 | -1.8354560068976921e-4 | 8.8487e-17 |
| -1e-7 | 200 | 1.4060623722241905 | -1.8346676467111998e-4 | 1.5264e-16 |
| +1e-7 | 201 | 1.4060623781879162 | -1.8346832579442152e-4 | 6.0269e-17 |

Negative/positive intercepts `1.4060623752058994 - 1.8346754523031449e-4 i` and `1.4060623752062129 - 1.8346754523992305e-4 i`.
Maximum relative gap `2.2308695932008309e-13` against `1e-7`. Minimum overlap `0.99999999996949551` against `0.99`.
Negative/positive centre-to-intercept gaps were `1.301408207730251e-13` and `9.327477351032366e-14`. G1 passed.

## G2 and G3

Strict 401 root `1.4060623811457791 - 1.8346910005354383e-4 i` (cut index 201 on all eight rays).
Loose 401 root `1.4060625728558938 - 1.8347214199486279e-4 i` (index 200 on all eight rays).
Both nodeless, with reduced residuals `1.3752e-16` and `1.3848e-16`. G2 passed with relative gap
`1.363625454629006e-7` against `1e-6`. The strict root is reused for G3 and the SLy ladder.

Against `1.405192439512` (OscillationTub `1827.055079872 Hz`), G3 gives signed real error
`+8.699416337791810e-4` and imaginary part `-1.834691000535438e-4`. Complex relative error is
`6.327089355165750e-4`, below the preregistered `1.94e-3`. The archived strict root had negative
real error `-5.244608368e-3` and complex relative error `3.872805937355808e-3`.
The new real part is closer. The result supports the registered reading that surface density discretisation
accounted for at least half of the strict 401 Lorenz complex bias.

## G4 accuracy ladder

`tests/qnm/surface_moments_fixture.sh <scratch> sly-401 sly-401-loose sly-201 sly-801 n1-201 n1-401 n1-801`.
The ladder used strict `1e-12` donors at `e_c=2e15 g/cm^3`, MDIV 21, eight rays, trials (8,0).
All six roots were admitted and nodeless. Cut indices 101/201/401 apply to all eight rays in each ladder.

| EOS | SDIV | Re F | Im F | Reduced residual | Complex relative error | Bar |
|---|---:|---:|---:|---:|---:|---:|
| SLy_SRq | 201 | 1.4072537034285550 | -3.2584371365978982e-4 | 1.5668e-16 | 1.485105924233e-3 | 1e-2 |
| SLy_SRq | 401 | 1.4060623811457791 | -1.8346910005354383e-4 | 1.3752e-16 | 6.327089355166e-4 | 2e-3 |
| SLy_SRq | 801 | 1.4052383153480703 | -2.6573730147280124e-6 | 5.9168e-16 | 3.270209469689e-5 | 5e-4 |
| N1 | 201 | 0.7256004291355166 | -4.1190201733352244e-6 | 4.4618e-17 | 5.613035228950e-4 | 2e-3 |
| N1 | 401 | 0.7252915536868558 | -1.4597108940160736e-6 | 1.4716e-16 | 1.353682648385e-4 | 5e-4 |
| N1 | 801 | 0.7252110917915572 | -7.9313988429176116e-7 | 3.1400e-16 | 2.442546966107e-5 | 2e-4 |

`surface_moments_reference.sh` returned `942.9087728254724 Hz`, bracket gap `7.45196e-11`, zero nodes and code frequency `0.7251933963682972`.
CI angular conversion `7.6910239597752347e-4` per Hz. Relative frequency gap from `942.9086 Hz` is `1.83290e-7` against `1e-5`.
OscillationTub gravitational mass and areal radius in km are `(2.3984762681312826, 11.964298441700711)`.
The GRASS 801 pair is `(2.3985389389483562, 11.964314186461538)`, giving signed relative gaps
`-2.61287e-5` and `-1.31598e-6` against `3e-4`.

All six pointwise accuracy bars passed. The SLy contraction bar missed because the successive
complex step sizes were `1.199799696632e-3` and `8.436689632718e-4`, ratio `0.703174843`.
The upper limit on the second step was `7.200203372231e-4`. N1 passed with steps
`3.088868963087e-4` and `8.046465629058e-5`, ratio `0.260498769` and upper limit `1.854046571249e-4`.
G3 supports the registered bias attribution at 401. This ladder leaves the remaining resolution error unassigned.

## G6 rotating routes and IL band

`tests/qnm/surface_moments_routes.sh <scratch> routes` ran the rotations and polishing. Rotating displacement passed 24 assertions. Each cut applies to all six rays.

| Axis ratio | Cut | Re F | Im F | Reduced residual |
|---:|---:|---:|---:|---:|
| 1 | 101 | 0.72560037534041 | -3.7353304255148e-6 | 7.717e-16 |
| 0.998 | 100 | 0.72447637421680 | -8.7471558122785e-6 | 3.699e-16 |
| 0.995 | 100 | 0.72256924373845 | -7.9601916516855e-6 | 3.953e-16 |
| 0.99 | 100 | 0.71939873174206 | -7.0270685562268e-6 | 3.903e-16 |

All roots were nodeless with overlaps `1.0000` as printed and an extrapolation gap of `3.9870e-4` against `2.3e-3`.
At 0.99 row 3/4 defects `3.845e-15/2.106e-15` against `1e-8`. Incoming root
`0.71939873174197 + 7.0270685562281e-6 i`, status 0, reduced residual `4.451e-16`.
Outgoing/incoming Im/Re `-9.7680e-6/+9.7680e-6`, within the sign-reporting floor `1.68e-5`.

| IL route | Re omega | Im omega | Max pencil gap | Margin gap | Pencil/eigenvalue derivative errors |
|---|---:|---:|---:|---:|---:|
| Spherical 201×6 | 1.6617120384892 | 8.2226003759678e-4 | 2.70e-16 | 0 | 9.919e-11 / 8.852e-10 |
| Rotating 201×6 | 1.4168364706292 | 3.4599933724827e-4 | 2.83e-16 | 0 | 8.142e-11 / 1.109e-9 |
| Rotating pointwise 401×8 | 1.4172886048920 | 3.4570931328961e-4 | — | — | — |

Each CI row used four comparisons. Spherical external Re/Im gaps were `1.5966e-4/3.5619e-3` versus `1.1018e-3/0.1`.
Rotating gaps were `3.1901e-4/8.3892e-4`. Pole status was 6. The conditioning refusal gave status 4, one LU,
`rcond=6.541728829641647e-15`, and admitted margin `3.486893751437896e-8`.

The IL band found four roots, zero extra/missed/incomplete, zero refusals, minimum margin `9.82371e-2`.
All polished IL roots had status 0 and max residual `1.669e-16`. The maximum absolute sweep gap was `3.577e-11`
against `1e-8`. The sampled route matched the printed pointwise roots within `1.972e-15` relative against `1e-9`.
Polished displacement F/H1/H2 roots all had status 0, max residual `5.453e-17`, max survey gap `9.263e-14` and max shooting gap `2.59946e-4`.

## G7 bitwise sentinels

`diff -u tests/qnm/surface_moments/base.sha256 <scratch>/sentinels/outputs.sha256` matched all 14 captures.
These cover both Cowling pencils and Grams, vacuum and fluid rows, three neutral fixtures, two tides and three equilibria.

## 2026-11-21 landing ruling and pins

The owner approved landing with `ci_im_bar` moving from `7.3e-4` to `1.7e-3`. The 201–401 Im gap moved from
`3.61e-4` under the old rule to `8.3892e-4` with moments. The bar follows twice the measured gap, rounded as in
[the original CI convention](fullgr_qnm_lane4_2.md#r7-and-the-ci-row-once-m). `ci_re_bar` stays `7.2e-4`.

| Pin | Old IL survey or single pin | Old IL sampled pin | New independently polished value |
|---|---|---|---|
| Rotating `rotating_reference` | `(1.4172829050305,3.4566967872045e-4)` | — | `(1.4172886048920,3.4570931328961e-4)` |
| IL band 1 | `(1.6617129003081,8.2220572897410e-4)` | `(1.6617129003081,8.2220572897497e-4)` | `(1.6617120384893,8.2226003759617e-4)` |
| IL band 2 | `(2.486314207772,1.010624e-7)` | `(2.4863142087258,1.0106255492242e-7)` | `(2.4863122194721,1.0055774183474e-7)` |
| IL band 3 | `(3.573783054050,1.982827e-4)` | `(3.5737830541215,1.9828271791598e-4)` | `(3.5737873068151,1.9765178230614e-4)` |
| IL band 4 | `(4.857828117403,2.282184e-8)` | `(4.8578280849082,2.2813830167342e-8)` | `(4.8578308186925,1.4052345383169e-8)` |
| Displacement F | `(1.10971299928268108,-3.01061518048952765e-5)` | — | `(1.1097123329424350,-3.0370167825155603e-5)` |
| Displacement H1 | `(3.04144319512819550,-4.61707128146124726e-6)` | — | `(3.0414419002170661,-4.6746443402533929e-6)` |
| Displacement H2 | `(4.54964074448359845,-3.56823354723722579e-6)` | — | `(4.5496390735554755,-3.6063111499413236e-6)` |

Kept `test_qnm_surface_moments.f90` and `surface_moments/manufactured.nml` for `test_qnm_surface_moments` (`tests/CMakeLists.txt:88–94`).
Kept the existing IL driver and namelists for `test_potential_qnm{,_survey,_rotating}`. The sampled, displacement survey and rotating displacement drivers and namelists stay with `test_qnm_sampled_roots`, `test_qnm_band_survey` and `test_m0_rotating_qnm` (`tests/CMakeLists.txt:107–162`).
Removed `qnm_surface_fixture.f90` and `surface_moments_{fixture,reference,routes,run,sentinels}.sh` from `tests/qnm/`.
Removed `base.sha256`, `cowling.nml`, `crossing.nml`, `legacy.nml`, `n1-{201,401,801,reference}.nml`,
`oscillation_tub_main.f90`, `rotating-anchor.nml`, and `sly-{201,401,401-loose,801}.nml` from `tests/qnm/surface_moments/`.

## Targeted CTests

The pre-pin CTest run passed 19/23. Three rows failed on the old pins and `test_potential_qnm_rotating` failed on Im (`9.5368e-4` with the old anchor).
The single landing run covered all QNM and sentinel rows in a fresh CI-panel export. `100% tests passed, 0 tests failed out of 23`.

## Cost and reproducibility

`surface_moments_run.sh` locked the suite, limited BLAS to one thread and watched process-tree RSS. Builds used
two workers. Band dimensions and prior logs gave preflight peaks below 4 GiB. Swapouts stayed at 157204.
Harness fixes created scratch directories, selected explicit CMake targets and passed commands to the background shell as an argument.

| Locked job | Wall s | CPU s | Peak RSS bytes |
|---|---:|---:|---:|
| Baseline build / G5 / baseline G7 | 31.08 / 28.14 / 107.83 | 46.67 / 27.31 / 107.83 | 355844096 / 1340833792 / 802324480 |
| Qualified rebuild / fixture link | 12.05 / 0.36 | 20.36 / 0.39 | 373374976 / 73072640 |
| Wolfram audit / G0 | 2.02 / 0.16 | 0.89 / 0.06 | 190234624 / 12435456 |
| G1 / live roots | 101.94 / 107.36 | 101.19 / 106.82 | 1397063680 / 1980563456 |
| N1 reference incl. scratch rebuild / G7 | 5.26 / 101.72 | 5.01 / 100.22 | 78348288 / 798195712 |
| G6 route batch including both bands | 127.42 | 126.42 | 1025916928 |
| Final rebuild / fixture link | 3.89 / 0.35 | 5.78 / 0.40 | 236699648 / 72564736 |
| Pre-pin targeted CTests | 304.18 | 302.07 | 2437087232 |
| Landing rebuild | 27.83 | 53.27 | 371802112 |
| Landing targeted CTests | 334.59 | 330.87 | 1747533824 |
