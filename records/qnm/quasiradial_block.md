# Quasi-radial modes in the converged model

_2026-11-20 · baseline `b0da33bbf013f70163e01a4ada2f4552fae40283`_

## ⚙️ Call path and units

```mermaid
flowchart LR
    accTitle: Quasi-radial survey and print path
    accDescr: Output-enabled solution properties run the displacement survey and store its results for stdout and the properties file.
    entry[OneModel or shooting] --> properties[solution_properties]
    properties -->|output true| driver[Displacement background driver]
    driver --> survey[Survey and certify]
    survey --> stored[Store results in miscellaneous_mod]
    stored --> print[Print to stdout and properties]
```

`src/core/starting_model_mod.f90:68–73` and `src/utilities/shoot_mod.f90:117–118,159–168` call `solution_properties`.
`src/core/analysis_mod.f90:292,361` uses and invokes `survey_displacement_background` in
`src/qnm/quasiradial/displacement_qnm_mod.f90:25–26,113–161`, which calls `survey_qnm_band` in
`src/qnm/qnm_mode_mod.f90:792`. The displacement preparation, evaluation and node-count callbacks
already own the closure. `Makefile` orders the QNM chain before `analysis_mod`.
The plain variables at `src/core/miscellaneous_mod.f90:10–14` feed the print loop at line 214,
after the Geroch–Hansen diagnostics, for stdout and `Cont/properties{,_st}.dat`.

The survey uses `SDIV × 8` and `[0.3, 15000 × 2π√KAPPA/C]`. Both printed parts of ω
are divided by `2π√KAPPA/C`. With no certified real 0/0 root, the same selected trials
search ±i[0.02, 0.60]. The labels F, H1, H2, … follow ascending frequency for both rotating
and nonrotating models, with radial displacement node counts in equator–pole order.
An unstable root comes first and grows at `−Im` in Hz. The hook also runs for each
output-enabled neutral acceptance attempt (`shoot_mod.f90:117–118`). MRcurve points
on dev bypass it (`8372e68`, `src/utilities/MRcurve_mod.f90:27`, `output = .false.`).

Reuse search `rg -n 'survey_qnm_band|prepare_displacement_qnm|sort_increasing|\bminloc\(' src tests`.
`survey_displacement_background` wraps the same callbacks as `tests/qnm/test_qnm_band_survey.f90:66–70`.
`displacement_background_refusal` factors the previous admission in `displacement_qnm_mod.f90:124–125`
at the baseline. The survey's optional ray gate uses the existing branch and its trial selection.

## 📏 401 × 8 validation

Q1 used the full `OneModel` path for the nonrotating N=1, K=100 polytrope at
`e_c=0.89164e15 g/cm³` (`M=1.400241327 M_sun`). F, H1 and H2 differ from the
shooting references by `6.57e-5`, `4.04e-5` and `3.69e-5` relative (bar `2e-3`).
All six complex roots agree with a direct survey at `3.54e-12` or better (bar `1e-9`).
Wall / CPU were 79.71 / 79.53 s for OneModel and 79.33 / 79.21 s for the direct survey and equilibrium (1.80 GiB peak RSS each).
The updated print uses the stored direct-survey frequencies and node counts.

```text
           Quasi-radial modes
 status: 0 | grid 401x8, trials (5,0), 6 roots, 0 incomplete windows
        F (0,0) f =   1.442544754E+03 Hz   Im =  -1.017776152E-02 Hz
       H1 (1,1) f =   3.954029909E+03 Hz   Im =  -1.474652233E-03 Hz
       H2 (2,2) f =   5.914848165E+03 Hz   Im =  -1.175737529E-03 Hz
       H3 (3,3) f =   7.773752021E+03 Hz   Im =  -4.670579073E-03 Hz
       H4 (4,4) f =   9.595276837E+03 Hz   Im =   1.519859539E-02 Hz
       H5 (5,5) f =   1.148791885E+04 Hz   Im =  -1.030408829E-02 Hz
 [Note: Imaginary parts are dominated by discretisation and are not converged.]
```

Q2 used the same EOS at `e_c=2.0e15 g/cm³`, axis ratio 0.80, and the archived
equilibrium setup. The nodeless root, now H4, is `0.59984924973454` in code units,
`4.16e-7` relative to the rounded pin. All 32 roots match the node counts and complex frequencies of the
[eight-window record](qnm_survey_degree6.md#-window-count-scan) within `9.92e-11` relative. `solution_properties` took 245.65 s.
The process wall / CPU were 245.88 / 245.44 s, with 1.85 GiB peak RSS. The updated
print uses the frequencies at the precision of the stored Q2 output and its node counts.

```text
           Quasi-radial modes
 status: 0 | grid 401x8, trials (5,2), 32 roots, 0 incomplete windows
        F (6,1) f =   5.093299261E+02 Hz   Im =   3.099186831E-06 Hz
       H1 (6,3) f =   6.262387944E+02 Hz   Im =  -3.976406500E-05 Hz
       H2 (6,1) f =   6.924184617E+02 Hz   Im =   3.910871958E-05 Hz
       H3 (2,1) f =   7.394448997E+02 Hz   Im =  -8.976035827E-05 Hz
       H4 (0,0) f =   7.799341841E+02 Hz   Im =  -4.734177022E-03 Hz
       H5 (1,2) f =   8.160739953E+02 Hz   Im =  -6.051251442E-04 Hz
       H6 (3,1) f =   8.682996390E+02 Hz   Im =   6.577554294E-05 Hz
       H7 (2,2) f =   9.730645327E+02 Hz   Im =   1.575052415E-04 Hz
       H8 (6,4) f =   1.013241369E+03 Hz   Im =  -4.734628917E-05 Hz
       H9 (3,4) f =   1.060853363E+03 Hz   Im =  -6.750389743E-05 Hz
      H10 (5,3) f =   1.268203224E+03 Hz   Im =   2.108708564E-05 Hz
      H11 (3,2) f =   1.721851054E+03 Hz   Im =   2.029154413E-06 Hz
      H12 (3,3) f =   2.147558649E+03 Hz   Im =   6.251709529E-04 Hz
      H13 (0,0) f =   2.231056863E+03 Hz   Im =   1.169784964E+00 Hz
      H14 (1,0) f =   3.065644410E+03 Hz   Im =   6.972299428E-02 Hz
      H15 (1,0) f =   3.844336489E+03 Hz   Im =   7.768449411E-02 Hz
      H16 (2,1) f =   4.740121515E+03 Hz   Im =   1.225781807E-01 Hz
      H17 (2,1) f =   5.247563123E+03 Hz   Im =   2.728728596E-02 Hz
      H18 (2,1) f =   5.904617315E+03 Hz   Im =   2.355017136E-02 Hz
      H19 (3,2) f =   6.795313936E+03 Hz   Im =   5.553640262E-04 Hz
      H20 (3,2) f =   7.118579064E+03 Hz   Im =   1.072621859E-03 Hz
      H21 (3,2) f =   7.585802257E+03 Hz   Im =   3.216740889E-02 Hz
      H22 (3,2) f =   8.460029501E+03 Hz   Im =  -1.880921533E-03 Hz
      H23 (4,3) f =   9.077636175E+03 Hz   Im =  -9.200950749E-03 Hz
      H24 (3,3) f =   9.394586063E+03 Hz   Im =   2.533966521E-03 Hz
      H25 (5,2) f =   1.024351155E+04 Hz   Im =   1.942169401E-04 Hz
      H26 (5,4) f =   1.077010491E+04 Hz   Im =   1.939883843E-02 Hz
      H27 (4,4) f =   1.125421026E+04 Hz   Im =   1.015922174E-02 Hz
      H28 (6,4) f =   1.215370062E+04 Hz   Im =   9.795844353E-05 Hz
      H29 (6,4) f =   1.252197902E+04 Hz   Im =  -1.142497557E-02 Hz
      H30 (6,5) f =   1.319587678E+04 Hz   Im =  -1.259741722E-02 Hz
      H31 (7,4) f =   1.424976706E+04 Hz   Im =   1.157182712E-03 Hz
 [Note: Imaginary parts are dominated by discretisation and are not converged.]
```

Q4 used the nonrotating unstable model at `e_c=2.616481053e15 g/cm³`. Its growing root has
`f=0`, `Im=−198.496003175 Hz` and `Im ω=−0.15266375163385` in code units,
`9.53e-13` relative to the pin. One survey window was incomplete (status 5).
The output-enabled `solution_properties` call took 154.06 s, with 154.24 / 153.85 s
process wall / CPU and 1.80 GiB peak RSS. The original three blocks and both regenerated
blocks match their properties-file copies byte for byte.

## 🧪 CTest results · 470.98 s → 2615.64 s

Q3 `test_gr_uryu` and `test_st_spherical` printed their unavailable reasons, kept 28 and 23 existing labels respectively, and exited 0.
Serial Release CTest went from 52/52 to 53/53 with the survey enabled. The 49 QNM diagnostic lines matched byte for byte. The Newtonian row certified zero roots, giving zero mode lines with the ordered labels.
Full-model walls and timeouts are in seconds. The affected rows were timed under temporary ceilings. Final raises cover old limits exceeded or within 10%, rounded up to the next minute after twice the new wall.

| CTest row | Old wall | New wall | Old timeout | New timeout |
|---|---:|---:|---:|---:|
| `test_tov_love` | 0.24 | 0.24 | 10000000 | 10000000 |
| `test_static_tide` | 0.67 | 0.68 | 240 | 240 |
| `test_static_tide_low_compactness` | 0.59 | 0.55 | 240 | 240 |
| `test_m0_tangent` | 0.60 | 0.61 | 240 | 240 |
| `test_m0_radial` | 27.53 | 27.27 | 300 | 300 |
| `test_qnm_sampled_roots` | 166.09 | 163.15 | 600 | 600 |
| `test_qnm_band_survey` | 36.47 | 36.66 | 120 | 120 |
| `test_potential_qnm` | 27.43 | 27.57 | 240 | 240 |
| `test_potential_qnm_rotating` | 15.93 | 15.91 | 240 | 240 |
| `test_displacement_qnm` | 41.96 | 41.46 | 360 | 360 |
| `test_m0_rotating_qnm` | 27.94 | 27.89 | 600 | 600 |
| `test_m0_rotating` | 63.40 | 61.34 | 600 | 600 |
| `test_neutral_dispatch` | 0.86 | 381.91 | 10000000 | 10000000 |
| `physical_f_mode_newtonian` | 5.42 | 143.40 | 240 | 240 |
| `physical_f_mode_relativistic` | 5.33 | 249.31 | 240 | 540 |
| `physical_f_mode_fixed_mass` | 7.06 | 242.04 | 240 | 540 |
| `physical_f_mode_weighted_normalization` | 7.51 | 275.38 | 240 | 600 |
| `physical_f_mode_reject_continuity` | 7.09 | 225.78 | 240 | 480 |
| `physical_f_mode_reject_point` | 6.95 | 227.39 | 240 | 480 |
| `test_quasiradial_block` | – | 39.78 | – | 120 |
| `test_gr_uniform` | 0.61 | 225.22 | 120 | 480 |
| `test_gr_constj` | 0.66 | 0.75 | 120 | 120 |
| `test_gr_uryu` | 0.88 | 0.86 | 120 | 120 |
| `test_st_uniform` | 1.12 | 1.18 | 120 | 120 |
| `test_st_spherical` | 1.07 | 1.08 | 120 | 120 |
| `test_restart` | 0.31 | 181.15 | 120 | 420 |

The label correction reran only `ctest --test-dir "$build" -j 1 -V --output-on-failure -R '^(test_quasiradial_block|test_gr_uniform)$'` with its fixtures. Both rows passed (39.83 s and 224.17 s, 264.05 s total).
Suite executions and print replays used the shared lock. Logs and the harness are in `/private/tmp/grass-quasiradial.GEh4iH`. The Q2 reference is `logs/W-rotating-8.log` under `/private/tmp/grass-qnm-degree6.bX5dzr`.
Clean Make was unverified. Its baseline order lists `constraint_mod.f90` (`Makefile:68`) ahead of its `spin_derivatives_mod` dependency (`Makefile:77`, `constraint_mod.f90:7`). The existing Make limits of 120 s are below the measured CTest walls for `test_gr_uniform` and `test_restart`.
The phase-transition guard passed in `test_displacement_qnm`. The end-to-end refusal checks used differential rotation and scalar–tensor backgrounds.
