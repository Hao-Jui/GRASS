# Static tide with surface density moments

2026-11-21. Baseline `b312a186709fe98490eff89238a2b1f07989508a`. Release scratch
export, frozen CI panel, gfortran, Accelerate, and one BLAS thread. All jobs
used `/tmp/GRASS-suite.lock.d` and `/usr/bin/time -l`. The stationary grid
has eight rays (`MDIV=9`). Each two-amplitude result uses the same two
matching indices and the same outer index as `tests/neutral/test_static_tide.f90:95–96`.

## Plan and call sites

Measure the half-weight rule, then try the shared moment deposition in the
same build. Keep the candidate in scratch while checking both matching radii,
the off-node and low-compactness cases, and the byte comparisons. If an
aligned fine-grid case worsens, switch only the density response back in a
scratch solve to locate the loss and retain the half-weight rule.

The pre-edit search was
`rg -ni 'surface_density_moments|prepare_stationary_density_response|stationary_response|density_response_weight|surface_source_weight|solve_static_tide|SLy_SRq|k2_from_surface_y' src tests wolfram records HANDOFF.md`.
At the baseline, `solve_static_tide` has callers in
`tests/neutral/test_static_tide.f90:101,103,107,129,151,153,155,157,161,166`.
`prepare_stationary_density_response` has callers in `stationary_f_mode_mod.f90:154`
and `tests/qnm/test_qnm_surface_moments.f90:73`.
`stationary_response` has callers in `stationary_f_mode_mod.f90:192,231,362,593,596,709,712,715,754`,
`tests/neutral/test_stationary_metric.f90:29,37,61,76,102,104,107,139,157,215,217`,
and `tests/qnm/test_qnm_surface_moments.f90:79,86,88`.

## Tide ladder

The references are the four `wolfram/verify_static_tide_limit.wls` values
specified in the brief. Signed errors use the first exterior match. The
second match is included to show its sensitivity to the matching radius.

| `epsilon_bar` | SDIV | Reference | Old k2, two matches | New k2, two matches | Signed error ×10⁴, old → new |
|---:|---:|---:|---|---|---:|
| 0.0309 | 201 | 0.1774104156 | 0.177431763052 / 0.177452158982 | 0.177433034298 / 0.177453430245 | +1.2032806 → +1.2749363 |
| 0.0309 | 401 | 0.1774104156 | 0.177333176091 / 0.177339179489 | 0.177333337481 / 0.177339340880 | -4.3537190 → -4.3446220 |
| 0.0309 | 801 | 0.1774104156 | 0.177308716125 / 0.177311117716 | 0.177308738813 / 0.177311140405 | -5.7324411 → -5.7311622 |
| 0.0636 | 201 | 0.1290539567 | 0.129062329546 / 0.129092114271 | 0.129063876086 / 0.129093660846 | +0.6487865 → +0.7686231 |
| 0.0636 | 401 | 0.1290539567 | 0.128995971530 / 0.129006433312 | 0.128996168590 / 0.129006630374 | -4.4930951 → -4.4778255 |
| 0.0636 | 801 | 0.1290539567 | 0.128979492648 / 0.128985123667 | 0.128979519268 / 0.128985150288 | -5.7699937 → -5.7679310 |
| 0.144384 | 201 | 0.0738907405 | 0.073889104438 / 0.073927708836 | 0.073890473505 / 0.073929077961 | -0.2214164 → -0.0361337 |
| 0.144384 | 401 | 0.0738907405 | 0.073854135584 / 0.073872964003 | 0.073854310502 / 0.073873138924 | -4.9539246 → -4.9302522 |
| 0.144384 | 801 | 0.0738907405 | 0.073845438908 / 0.073859324540 | 0.073845461664 / 0.073859347296 | -6.1308889 → -6.1278093 |
| 0.24 | 201 | 0.0481865619 | 0.048185259846 / 0.048228438417 | 0.048186340045 / 0.048229518682 | -0.2702111 → -0.0460408 |
| 0.24 | 401 | 0.0481865619 | 0.048162900000 / 0.048189264753 | 0.048163038799 / 0.048189403558 | -4.9104769 → -4.8816724 |
| 0.24 | 801 | 0.0481865619 | 0.048157331678 / 0.048179490812 | 0.048157349642 / 0.048179508776 | -6.0660525 → -6.0623247 |

The current 401 errors are −4.354e-4, −4.493e-4, −4.954e-4 and −4.910e-4.
The archived errors were −4.40e-4, −4.61e-4, −5.25e-4 and −5.41e-4
(`HANDOFF.md:5826–5829` at baseline). The three-grid order from successive
first-match differences is 2.0110, 2.0097, 2.0075 and 2.0056. The
corresponding extrapolated errors are −0.06187%, −0.06192%, −0.06520%
and −0.06449%.

The SLy_SRq table is the QNM table (MD5 `ce6cc60a31ca995b20888d2f55ba76ce`,
`records/eos/sr_quadratic_gamma.md:104–107`), with central energy density
`2e15 g/cm^3`. The TOV probe retained the `RDIV=1800` output grid and
refined the actual RK4 step in `sphere_mod.f90:135` from
`r_is_est/320000` to `r_is_est/640000` in scratch. The two results were
`0.030219295786153073` and `0.030218985618743248`, a relative split of
`1.02639914e-5`. G1 omits SLy_SRq under the `1e-6` reference threshold.

The scratch harness first used `split` as an awk variable. Renaming it
recovered the two completed TOV measurements. One attempted tide launch
set SDIV after `initialize_theory`, which computes DS in
`tests/CI/para_panel.f90:223`. The equilibrium stopped with
`r_e cannot be found` before any tide solve. Setting SDIV and MDIV before
initialization restored the fixture's setup order.

The baseline sentinels completed with a Newtonian fixed-coordinate (m=2)
mode, 22 (m=0) rotating checks, 26 displacement checks and 4 TOV Love
checks. The Newtonian namelist was copied with `m_mode=2`. The scratch
driver wrote sigma, coefficients, h, Lhat and delta_U as binary64. The
other witnesses retained 17-digit decimals and omitted CPU timings.

## Source update and accuracy

`solve_static_tide` calls `surface_density_moments` at the exact spherical
cutoff `s=0.5` on all rays (`stationary_f_mode_mod.f90:495–497`).
`prepare_stationary_density_response` accepts zero rotation for initialized
static points and reuses `circular_velocity` to seed dry receivers
(`stationary_f_mode_mod.f90:265–290`, `stationary_metric_mod.f90:117`).
`stationary_response` applies `de = moment * h_uu/2` once. Dry receivers
supply density stress to `Re(tt)` and, for pair 2, to `Re(rr)`
(`stationary_metric_mod.f90:445–452`, `stationary_f_mode_mod.f90:711–718`).
The native EOS pressure/velocity terms retain their fluid support.
The shared quadrature body is unchanged. No function was added.

All eight primary errors decrease at 401 and 801 (G1). The two least
compact 201 points worsen. At `epsilon_bar=0.24`, the secondary 401
matching radius has a positive error of `+5.60914e-5 → +5.89720e-5`.
The fixture uses the first matching radius for accuracy and the second
for its independent agreement check (`test_static_tide.f90:129–132`).
The new three-grid orders are 2.0190, 2.0239, 2.0310 and 2.0341 in the
table's compactness order.

The 801 errors are −0.05732%, −0.05769%, −0.06128% and −0.06062%.
At `epsilon_bar=0.144384`, successive-difference extrapolation gives
`−0.065205% → −0.065158%` (G2). The moments leave the offset in place.

The unclamped `epsilon_bar=0.0636` case passes on each registered odd
grid. On the uniform off-node 400 grid the same solution returns
`k2 = 0.128993614343 / 0.128994275357` with first-match error
`−4.676e-4`. The alignment guard and clamp were removed. The existing
perturbed-grid test now checks refusal of a nonuniform grid.

## Other gates

Both variants returned status 0 for every 401 case (G3). The two
columns in each pair use the same matching radii as the main result.

| `epsilon_bar` | Variant | Old k2 | New k2 |
|---:|---|---|---|
| 0.0309 | TIED | 0.1789365632552 / 0.1799129797205 | 0.1789367249082 / 0.1799131414347 |
| 0.0309 | PAIR2 | 0.1773331760876 / 0.1773391794854 | 0.1773333374772 / 0.1773393408756 |
| 0.0636 | TIED | 0.1331556964144 / 0.1357365681819 | 0.1331558944928 / 0.135736766507 |
| 0.0636 | PAIR2 | 0.1289959715211 / 0.1290064333016 | 0.1289961685813 / 0.1290066303633 |
| 0.144384 | TIED | 0.08247236449695 / 0.08801814612727 | 0.08247254202671 / 0.08801832433637 |
| 0.144384 | PAIR2 | 0.07385413556509 / 0.07387296397906 | 0.07385431048196 / 0.07387313889937 |
| 0.24 | TIED | 0.0592785316464 / 0.06665098173006 | 0.0592786738999 / 0.06665112491193 |
| 0.24 | PAIR2 | 0.04816289997422 / 0.04818926472107 | 0.04816303877347 / 0.04818940352538 |

G4 moved no numerical pins. The Wolfram values at `test_static_tide.f90:19–20,40–41`
remain the references for the default and low-compactness tests.
G5 matched the binary Newtonian (m=2) witness, both rendered neutral
outputs, the `test_qnm_band_survey` diagnostics and the 1-D Love output byte
for byte. The band-survey program passed all 31 checks in both builds.
The initial pointwise displacement comparison and the (m=2) profile
file also matched byte for byte.

Raw logs and runnable scratch harnesses are in
`/tmp/grass-static-moments.2czZFe1Y`. The known-answer runs used
`/bin/zsh run-baseline.zsh "$PWD"`, and the same-build candidate used
`/bin/zsh run-candidate.zsh "$PWD"`. The measured G1/G3 lines are
`TIDE`, `TIED` and `PAIR2` in `{old,new}/tide-*.log`. The TOV
probes printed `TOV SLy_SRq` in `old/tov-{320000,640000}.log`.

`run-final.zsh` restored the exact production sources and test drivers
after comparing the band-survey diagnostics. Its single targeted CTest
invocation passed 20/20, including two setup fixtures, in 202.50 s (G6).
The raw count and per-test results are in `ctest-final.log`. Peak RSS was
902,807,552 B across the jobs and 851,574,784 B in CTest. Host swapouts
increased by zero during each job.
