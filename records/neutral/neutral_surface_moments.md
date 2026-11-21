# Stationary neutral surface density moments

Baseline `0002657e8bc39f390452c15ba9549ef23e088a0b`, 2026-11-21. Sigma is the stationary eigenvalue `mode%residual`.
The baseline is a Release scratch export with the CI panel, gfortran and Accelerate, one thread, and the
shared `/tmp/GRASS-suite.lock.d`. The measurement scripts beside this record contain the 12 donor coordinates
recovered from the M5–M6 logs and the scope of the byte captures. They use a scratch driver with the same
production solve calls, strict equilibrium selection on fixed-coordinate donors, and extra output only.
A first scratch-driver build failed because awk treated the start of the output label as part of a hex
escape. The versioned harness uses literal Fortran quotes. That launch yielded zero solves.

## Baseline and G2

Each bracket contains four fixed-`epsilon_bar` donors. The native support mask changed at exactly the
registered index, with identical support within each side. Two-point fits on each side evaluated at the
registered crossing give the signed jump. All donors measured central `cs2 = 0.3490554456281525`.
The old rule exceeded the G2 minimum absolute scaled jump of `1e-3` for all three modes.

| m | Grid | Ray, node | Axis ratio | Left / right sigma at crossing | Left / right slope | Old scaled jump |
|---:|---:|---:|---:|---|---|---:|
| 2 | 401×12 | 3, 194 | .706327956722583 | .690233403152746 / .971992464899211 | −494.191864 / −500.920811 | +.0983495348576824 |
| 4 | 801×12 | 3, 397 | .856164663802998 | 2.001617873929767 / 2.038999138025309 | −508.588990 / −509.246724 | +.0130481337970130 |
| 5 | 801×12 | 2, 400 | .893597747966493 | −2.817287082858101 / −2.773699723016435 | −675.607697 / −676.622813 | +.0152144053132872 |

Fixed-coordinate fixture measurements on the old tree use `neutral_equilibrium_tol=1e-12`.

| m | Axis ratio | Sigma | T/abs(W) |
|---:|---:|---:|---:|
| 2 | .7084664973 | +2.386955096972229e-4 | .06847497915827053 |
| 4 | .8601910271 | −8.096795065670928e-4 | .03345564437675112 |
| 5 | .8893702081 | −4.446948499162642e-4 | .02633499613258095 |

The fixed-mass route holds the polytrope at N=1 and K=100, uniform rotation in GR, and MDIV=13 (12
stationary rays). The trial limits are `(6,3)` for m=2 and `(4,2)` for m=4,5. Each production 2D shoot
holds its gravitational mass target fixed and solves for central enthalpy and axis ratio, with
`neutral_equilibrium_tol=1e-12` on both trees. The outer calibration chooses that mass independently
for each mode, grid and source rule to match `epsilon_bar=0.34` within `5e-7`. Comparisons use
`Omega_bar = Omega_e sqrt(K_code)`, in the units of the SF98 values cited in `m45_gap.md`.

The first mass calibration matched both m=4 and m=5 grids. At m=2 it certified old points at
`epsilon_bar=0.3398113584270011` (401) and `0.3438106044846536` (801). The next mass guesses
stalled at 401 and hit the equilibrium spin-helper refusal at 801. `shoot_close` keeps the four
matches and uses fixed-density donor masses and nearby axis ratios to initialize the remaining 2D shoots.

| m | Grid | Old axis ratio | Old T/abs(W) | Old Omega_bar | Old sigma | M_goal [solar masses] |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | 401×12 | .708466977035969 | .068474882814774 | .350704475577320 | +6.04414e-6 | 1.831014566717661 |
| 2 | 801×12 | .708458760746600 | .068476991917215 | .350701729619613 | +6.44263e-9 | 1.831049524599637 |
| 4 | 801×12 | .860189434705913 | .033456032869361 | .257346523165176 | −3.84081e-9 | 1.720274778897745 |
| 4 | 1201×12 | .860195032469027 | .033454776778316 | .257340883061429 | +3.28933e-8 | 1.720275516587374 |
| 5 | 801×12 | .889369540299619 | .026335159034769 | .230297945195081 | −1.94625e-9 | 1.700162888926873 |
| 5 | 1201×12 | .889410826125207 | .026324875420734 | .230254655842719 | +1.92694e-6 | 1.700138264789355 |

The baseline sentinel CTest passed 8/8, including six sentinels and two setup fixtures.
The run captured six diagnostic files, both raw tide profile streams and the equilibrium
`Cont/properties.dat`. Peak RSS was 572,293,120 B, with 0 process swaps.
The old crossing run peaked at 106,676,224 B on its first donor, and the old fine-grid shooting
peak was 364,593,152 B. The separate sentinel invocation recovered a Bash EOF after the already
completed calibration without repeating those solves.

## Adapter and source check

`rg -n -i 'cut[- ]cell|surface_density_moments|density_response_weight' src tests` found the shared
QNM `surface_density_moments` in `src/perturbation/perturbation_grid_mod.f90:127`. The nearest setup is
`src/qnm/potential/potential_qnm_mod.f90:461–473`. The sole new production routine is
`prepare_stationary_density_response` in `src/neutral/nonaxisymmetric/stationary_f_mode_mod.f90:265`.
It deposits the shared moments into the point's absolute density response and gives dry receivers
the circular geometry from `src/perturbation/stationary_metric_mod.f90:118`. The neutral setup reuses
its fitted surface cutoff and passes the same quadrature arrays through to the fluid projection.

At a dry endpoint the fluid flag stays false. `stationary_response` applies the trace-reversed
density stress with zero pressure and velocity perturbations. The only solved row receiving this
stress is `Re(tt)`, on the trial RHS from `delta_U` and in the matrix from `h_uu/2`.
`Im(tr)` receives zero. The Einstein diagnostics also see density stress in `tφ`, `φt`, `φφ`,
`rr`, and `θθ` alongside `tt`. The aligned static-tide weight is still read on the static fluid path.

The extended `test_qnm_surface_moments.f90` checked constant, affine and power-law RHS moments
and the dry matrix contribution on the compactified stationary grid. Scaled errors were
`1.44329e-15`, `1.40692e-15`, `1.82809e-15` and `2.89449e-15`, respectively, against `5e-13`.
The check reported `41 passed, 0 failed`.

## G1 crossing continuity

12 solves, four per bracket. The native-mask checks reproduced the registered one-node crossing
on each ray. Slopes use sigma per unit axis ratio. The mismatch is the absolute difference
divided by the mean absolute slope.

| m | Left / right sigma at crossing | Left / right slope | Slope mismatch | Scaled jump |
|---:|---|---|---:|---:|
| 2 | .739601919198713 / .739601896519282 | −440.507770 / −440.676394 | .038272% | −7.91638e-9 |
| 4 | 2.052427404012697 / 2.052427394585515 | −504.726630 / −504.737251 | .002104% | −3.29061e-9 |
| 5 | −2.784109874904836 / −2.784109886505712 | −673.812658 / −673.831719 | .002829% | −4.04935e-9 |

All three pass `abs(c_s,c^2 Δsigma) <= 1e-5` and the 2% slope reporting threshold.

| m | Fixture axis ratio | Old → new sigma | Old → new T/abs(W) |
|---:|---:|---|---|
| 2 | .7084664973 | +.0002386955097 → −.1903943581763 | .06847497915827053 → .06847497915827053 |
| 4 | .8601910271 | −.0008096795066 → +.02037247443785 | .03345564437675112 → .03345564437675112 |
| 5 | .8893702081 | −.0004446948499 → +.04247340923163 | .02633499613258095 → .02633499613258095 |

## G3 neutral points

Each new point is a certified production shoot, within `4e-12` of `epsilon_bar=0.34`. The old
matches lie within `4.53e-7`. New seeds used the fixed-density mass and local sigma trend
to keep the projected-null comparisons at comparable shooting precision.

| m | Grid | New axis ratio | New T/abs(W) | New Omega_bar | New sigma | M_goal [solar masses] |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | 401×12 | .708023671712543 | .068563814313132 | .350882456046419 | 1.22118e−5 | 1.831323776572467 |
| 2 | 801×12 | .708027657318327 | .068563334367173 | .350874133857516 | -1.36494e−9 | 1.831350413608789 |
| 4 | 801×12 | .860231406459945 | .033445793153303 | .257310391534753 | -1.98764e−10 | 1.720245314665158 |
| 4 | 1201×12 | .860231990899579 | .033445756113741 | .257309049265473 | 1.20952e−10 | 1.720249570406875 |
| 5 | 801×12 | .889434165245611 | .026319394144619 | .230233311817522 | -3.26415e−10 | 1.700119177691270 |
| 5 | 1201×12 | .889433534502550 | .026319335697669 | .230232073119768 | -8.05049e−8 | 1.700123009069902 |

The differences below are new minus old. SF98 values come from `records/neutral/m45_gap.md:37–41,209–213`.
Those comparisons give T/abs(W) and Omega_bar.

| m | Grid | Δ axis ratio | Δ T/abs(W) | Δ Omega_bar | SF98 T/abs(W), Omega_bar | T/abs(W) gap old → new | Omega_bar gap old → new |
|---:|---:|---:|---:|---:|---|---:|---:|
| 2 | 401×12 | −4.433053e−4 | +8.893150e−5 | +1.779805e−4 | 0.0649, 0.344 | +5.51% → +5.65% | +1.95% → +2.00% |
| 2 | 801×12 | −4.311034e−4 | +8.634245e−5 | +1.724042e−4 | 0.0649, 0.344 | +5.51% → +5.64% | +1.95% → +2.00% |
| 4 | 801×12 | +4.197175e−5 | −1.023972e−5 | −3.613163e−5 | 0.0353, 0.264 | −5.22% → −5.25% | −2.52% → −2.53% |
| 4 | 1201×12 | +3.695843e−5 | −9.020665e−6 | −3.183380e−5 | 0.0353, 0.264 | −5.23% → −5.25% | −2.52% → −2.53% |
| 5 | 801×12 | +6.462495e−5 | −1.576489e−5 | −6.463338e−5 | 0.0287, 0.240 | −8.24% → −8.29% | −4.04% → −4.07% |
| 5 | 1201×12 | +2.270838e−5 | −5.539723e−6 | −2.258272e−5 | 0.0287, 0.240 | −8.28% → −8.29% | −4.06% → −4.07% |

The source correction shifts T/abs(W) by at most 0.14% relative to the old value.
The several-percent SF98 differences persist at both grids. The measured correction is
too small to account for those differences, which supports retaining the 2026-11-14 ruling
recorded in `HANDOFF.md:6053` on this test.

## G4 branch and residuals

Entries are old → new. Overlap is the minimum across accepted continuation solves.

| m | Grid | Minimum overlap | Projected null | Linear | Continuity |
|---:|---:|---:|---|---|---|
| 2 | 401×12 | .9910123 → .9909946 | 9.1846e−11 → 1.8643e−10 | 1.9352e−15 → 1.9008e−15 | 8.3391e−3 → 8.3666e−3 |
| 2 | 801×12 | .9909985 → .9909953 | 9.8308e−14 → 2.0887e−14 | 2.8048e−15 → 2.7691e−15 | 8.3649e−3 → 8.3647e−3 |
| 4 | 801×12 | .9973568 → .9973442 | 3.3282e−14 → 1.7393e−15 | 1.2224e−15 → 1.2984e−15 | 4.0015e−3 → 3.9957e−3 |
| 4 | 1201×12 | .9973522 → .9973440 | 2.8503e−13 → 1.0629e−15 | 1.5009e−15 → 1.4808e−15 | 3.9968e−3 → 3.9955e−3 |
| 5 | 801×12 | .9976343 → .9976264 | 6.8774e−15 → 1.1667e−15 | 9.5186e−15 → 9.4087e−15 | 1.7758e−3 → 1.7768e−3 |
| 5 | 1201×12 | .9976113 → .9976264 | 6.8208e−12 → 2.8499e−13 | 9.4922e−15 → 9.1084e−15 | 1.7800e−3 → 1.7796e−3 |

Smallest new overlap 0.9909946 (bar 0.7). Largest new/old ratios were 2.030, 1.062, and 1.003
for projected null, linear, and continuity, respectively (bar 10).

| m | Grid | Normalization | Local Euler | Surface |
|---:|---:|---|---|---|
| 2 | 401×12 | 1.2968e−15 → 1.1503e−15 | 1.9065e−15 → 2.0009e−15 | 8.3867e−3 → 8.6198e−3 |
| 2 | 801×12 | 1.1836e−15 → 1.1937e−15 | 2.3718e−15 → 2.0142e−15 | 8.4931e−3 → 8.5744e−3 |
| 4 | 801×12 | 6.0607e−16 → 5.9819e−16 | 7.8501e−16 → 6.9482e−16 | 1.2862e−4 → 1.5410e−4 |
| 4 | 1201×12 | 5.9989e−16 → 5.7765e−16 | 7.1521e−16 → 7.4582e−16 | 8.6131e−5 → 1.5011e−4 |
| 5 | 801×12 | 4.7618e−16 → 5.6076e−16 | 7.9002e−16 → 6.9036e−16 | 1.0178e−4 → 1.0473e−4 |
| 5 | 1201×12 | 5.3383e−16 → 4.7388e−16 | 7.5569e−16 → 7.9691e−16 | 8.9838e−5 → 1.0835e−4 |

## Pins

After G1, the existing `m45_gap_evidence/secant.zsh` drove the original fixed-background fixture
executable at the fixture grids and trial limits. The final donor sigma values are given below.

| Fixture | Axis ratio old → new | New sigma | New T/abs(W) | New Omega_bar |
|---|---|---:|---:|---:|
| `tests/neutral/newtonian.nml` | .6845131 → .6846483015 | +4.739444 | .07963333156 | 6.698865625e-5 |
| `tests/neutral/relativistic.nml` | .8113479243 → .8114126842 | −1.618705e-8 | .04541453825 | .2953289574 |

The Newtonian sigma is unscaled, at `epsilon_bar=1e-8`. The fixed-mass preflight gave continuity
`.01885226` and enrichment axis shift `1.118854e-5`. Both are above their separate refusal settings
`.0093` and `3.6e-6` and below the production tolerances `.05` and `1e-3` respectively. The two
same-route axis-ratio pins above are the fixture changes.

## G5 sentinels and G6 targeted CTests

`cmp` matched the baseline and final captures for `test_static_tide`,
`test_static_tide_low_compactness`, `test_m0_radial`, `test_m0_rotating`,
`test_displacement_qnm`, and `test_gr_uniform`. The two raw tide profile streams and
equilibrium `properties.dat` also matched. Only two timer lines differed in the original
equilibrium capture. The versioned `extract` action removed those timers from the saved logs
and repeated the byte comparison without restarting a test.

`neutral_surface_moments_cases.sh <scratch> new final` ran the selected CTests once on the final
inputs. Result `100% tests passed, 0 tests failed out of 23`, with each refusal isolated to its
expected check. This includes the neutral rows, the manufactured check, six sentinels and two
setup fixtures. Final CTest peak RSS was 750,436,352 B, with 0 swaps. The new 1201 shooting peak
was 366,936,064 B. The full suite is reserved for the dispatcher. G1 needed no diagnosis round.

Evidence directory `/tmp/grass-neutral-moments.eJfPb6`. Under the lock, the case script's `driver`,
`crossing`, `fixtures`, `shoot`, `shoot_close`, and `sentinel` actions reproduce the baseline
captures and calibration. The new build uses `driver`, `crossing`, `fixtures`, `shoot_close`,
the existing pin secant, then `final`. `base/ctest.log` and `new/ctest.log` retain the original
CTest transcripts. `base-shoot-close.log`, `new-shoot-close.log`, and `new-pins.log` hold the
production certificates and the pin donors.
