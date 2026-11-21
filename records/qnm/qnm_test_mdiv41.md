# QNM test equilibria at MDIV 41

_2026-11-21 · Release scratch build from `db9c55b` with the test migration applied._

Ten CTest rows now build their equilibria with `MDIV=41`. The two manual IL inputs
`potential_qnm_mpa1.nml` and `potential_qnm_rapid.nml` use 41 as well. The perturbation
rays, trial counts and external shooting references are unchanged. `test_qnm_block_sweep`
and `test_qnm_tensor_grid` retain `MDIV=5` for their flat manufactured backgrounds.
[Block sweep setup](../../tests/qnm/test_qnm_block_sweep.f90#L28),
[tensor grid setup](../../tests/qnm/test_qnm_tensor_grid.f90#L101).

## Root comparison and resources

The MDIV 41 measurements below are the first pass with the old pins. Each affected row ran once
with `ctest --test-dir build -V -R "^$row$" -FA '^(NeutralEOS|OutputDirs)$'` in the
Release export under `/usr/bin/time -l` and the suite lock. Wall is CTest's elapsed time for
the row, and RSS is the timed maximum. MDIV 21 values come from archived runs. The two
pointwise IL rows have historical wall measurements with matching roots and no comparable
per-row RSS. Scratch evidence is in `/tmp/grass-qnm-cost.oQnE3u/logs`, with row logs
`mdiv41-test_*.out` and the comparisons in `mdiv41-comparison.txt`. The old per-row timings
are `cost-row-test_*.out`, `knob-block.out` in `/tmp/grass-surrogate.wxDAdJ/logs`, and
`g7.out` in `/tmp/grass-il-rebase.b8Fz5n/logs` for the pointwise IL rows.

| CTest row | Matched / lost / new | Max relative root move | Largest relative pin move | Wall s, 21 → 41 | Peak GiB, 21 → 41 |
|---|---:|---:|---:|---:|---:|
| `test_qnm_sampled_roots` | 4/0/0 | 8.4253e-6 | 8.4253e-6 | 49.05 → 48.91 | 0.287 → 0.289 |
| `test_qnm_band_survey` | 3/0/0 | 9.9597e-6 | 9.9597e-6 | 33.14 → 32.90 | 0.841 → 0.843 |
| `test_displacement_survey_loewner` | 3/0/0 | — | — | 10.83 → 10.75 | 0.937 → 0.941 |
| `test_potential_qnm` | 1/0/0 | 7.5206e-6 | — | 9.09 → 8.80 | — → 0.308 |
| `test_potential_qnm_survey` | 4/0/0 | 8.4253e-6 | 8.4253e-6 | 7.43 → 7.24 | 0.269 → 0.269 |
| `test_potential_qnm_survey_rational` | 4/0/0 | 8.4253e-6 | 8.4253e-6 | 12.39 → 12.33 | 0.219 → 0.219 |
| `test_potential_qnm_rotating` | 1/0/0 | 1.1597e-3 | 8.3333e-2 (`ci_re_bar`) | 10.01 → 10.23 | — → 0.308 |
| `test_displacement_qnm` | 4/0/0 | 1.1533e-5 | — | 38.36 → 38.84 | 0.533 → 0.530 |
| `test_m0_rotating_qnm` | 5/0/0 | 1.7043e-4 | 1.0714e-1 (`im_floor`) | 24.76 → 24.87 | 0.218 → 0.222 |
| `test_quasiradial_block` | 8/0/0 | 9.9591e-6 | — | 25.31 → 22.21 | 0.923 → 0.925 |

Relative complex moves use `abs(new-old)/abs(old)`. Both IL surveys retain node pairs
`(0,0),(0,0),(1,1),(1,1)`. The sampled roots match those four roots at each MDIV and
inherit those node labels by correspondence. The sampled driver does not print node counts.
The two displacement surveys retain `(0,0),(1,1),(2,2)`. The production Loewner row
asserts those counts and compares against the independent shooting frequencies, and prints
no raw roots. The quasiradial block retains the eight node pairs from `(0,0)` through `(7,7)`.
Pointwise node checks passed at both MDIVs. The two manual IL inputs have no CTest row.

Five preliminary rows failed only the old references. The two IL surveys and the sampled
row failed their old complex pins, the displacement band failed its three old complex pins,
and the rotating IL row failed both old 401×8 gap bars. The rotating IL CI root moved from
`(1.4168364706292,3.4599933724380e-4)` to `(1.4151933216159,3.4372813093419e-4)`.

## Pins and derived bars

The IL pins come from `test_potential_qnm <input> survey` with `survey_reconverge=T`
(`mdiv41-il-polish.out`, four independent pointwise solves with status 0, maximum survey
gap `5.526e-13`). The same values supply both IL survey rows and the sampled IL row.
The displacement pins come from `test_qnm_band_survey <input>` with `polish_roots=T`
(`mdiv41-displacement-polish.out`, three independent pointwise solves with status 0 and
matching nodes, maximum survey gap `3.096e-14`). Both retained the CI grid and trials.

| Pin | MDIV 21 `(Re, Im)` | MDIV 41 `(Re, Im)` |
|---|---|---|
| IL 1 | `(1.6617120384893,8.2226003759617e-4)` | `(1.6617245354789,8.2222264342492e-4)` |
| IL 2 | `(2.4863122194721,1.0055774183474e-7)` | `(2.4863238532981,1.0055760909963e-7)` |
| IL 3 | `(3.5737873068151,1.9765178230614e-4)` | `(3.5738174169553,1.9763234954894e-4)` |
| IL 4 | `(4.8578308186925,1.4052345383169e-8)` | `(4.8578593057227,1.4042455099918e-8)` |
| Displacement F | `(1.1097123329424350,-3.0370167825155603e-5)` | `(1.1097233770636092,-2.9943815180144962e-5)` |
| Displacement H1 | `(3.0414419002170661,-4.6746443402533929e-6)` | `(3.0414570070203024,-4.6647282234280388e-6)` |
| Displacement H2 | `(4.5496390735554755,-3.6063111499413236e-6)` | `(4.5496593337368436,-3.6172757916747071e-6)` |
| IL rotating `rotating_reference` | `(1.4172886048920,3.4570931328961e-4)` | `(1.4156535154903,3.4344692076869e-4)` |

The rotating reference comes from `test_potential_qnm <input> anchor`, axis 0.99 at
401×8 (`mdiv41-rotating-anchor.out`). The observed 201×6 gaps against it are `3.250752e-4`
relative to the complex frequency magnitude for Re and `8.187878e-4` relative to its
imaginary part for Im. Doubling and rounding up to two significant digits gives
`ci_re_bar: 7.2e-4 → 6.6e-4` and `ci_im_bar: 1.7e-3 → 1.7e-3`.
[Original CI rule](fullgr_qnm_lane4_2.md#r7-and-the-ci-row-once-m),
[surface-moment update](qnm_surface_moments.md#2026-11-21-landing-ruling-and-pins).

The nonrotating radial test measured `|Im omega|/Re omega = 4.9964e-6`, giving
`im_floor: 5.6e-6 → 5.0e-6` to two significant digits in `m0_rotating_qnm.nml`.
Outgoing and incoming rotating ratios at the tested endpoint have magnitude `2.3930e-6`,
below three times the new floor. The radial relative `sigma^2` gap is `1.1462e-3`.
Twice that gap, rounded up, preserves `sigma_ci_bar=2.3e-3` and the rotating `limit_bar=2.3e-3`.
[Radial reference and CI rule](m0_displacement_qnm.md#L116-L130),
[rotating floor rule](m0_rotating_qnm.md#L52-L59).

## SLy_SRq Lorenz F measurement

One run with the archived surface-fixture settings, changing only MDIV from 21 to 41.
Nonrotating `e_c=2e15`, 401×8, trial `(8,0)`, outgoing Lorenz closure. The measured
`omega = 1.4060301212767286 - 1.7624354496688401e-4 i` has node counts `(0,0)` and
residual `1.1223e-16`. Against the archived OscillationTub real reference `1.405192439512`,
the complex relative error moves `6.327089e-4 → 6.091844e-4` and the signed real error
moves `+8.699416e-4 → +5.961331e-4`. The run took `15.06 s` and `0.646 GiB`
(`mdiv41-sly-401.out`). The archived reference supplied the comparison.
[Surface-moment measurement](qnm_surface_moments.md#L83-L102).

## Final CTests

```sh
ctest --test-dir build -V -R '^(test_qnm_.+|test_potential_qnm(_survey(_rational)?|_rotating)?|test_displacement_qnm|test_displacement_survey_loewner|test_m0_rotating_qnm|test_quasiradial_block)$'
```

All 14 QNM rows and both prerequisite fixtures passed in the single final run.
`mdiv41-final.out` reports `100% tests passed, 0 tests failed out of 16` and `237.95 s`.
The timed maximum RSS was `2.112 GiB`. The aggregate watchdog stayed below the 10 GiB
cap, and the system swapout counter stayed at `164360` during the run. Scope was the
QNM selection and its fixtures. The two manual IL inputs were edited only.
