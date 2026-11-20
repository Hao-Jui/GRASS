# Full-GR QNM MPA1_SR, fixed Mb 2.0 Msun — continuation: sequence, checks, resources

Continues [fullgr_qnm_mpa1.md](fullgr_qnm_mpa1.md). Data: [mpa1_sr_mb2_fmode.tsv](fullgr_qnm_mpa1_evidence/mpa1_sr_mb2_fmode.tsv).

## Equilibrium sequence at Mb = 2.0 Msun (401 x MDIV 21, `equilibrium_scans.log`)

Nonrotating: e_c 8.662e14, M 1.7631, R 12.018 km. Axis 0.84: e_c 8.064e14, M 1.7817, R_e 12.933 km, Omega_e/2pi
800.8 Hz, Omega_e/Omega_K 0.481, T/|W| 0.0521. Omega_e/Omega_K = 1.00007 at axis 0.50 (sub-Kepler to axis 0.505:
0.9871, T/|W| 0.1613); axis 0.502 stops with `brent_core: failed to bracket root` (B5, process-fatal `error stop`);
axes 0.48 and 0.45 converge but are super-Keplerian (1.061, 1.182). Omega_e peaks near axis 0.50 (0.86786) and
decreases below it. Mb error of the final states, all 32 models run: largest 9.03e-6 (axis 0.64), bar 1e-5;
no model other than axis 0.72 needed a second shoot pass (K2 PASS, marginal at 0.64).

## Roots (`Re f` = Re omega/2pi Hz, `Im` = Im omega 1/s; margin = complex-root admission margin)

| axis | m | e_c | M | R_e km | Omega_e Hz | Om/OmK | T/W | Re f | Im | isolation | reduced res | margin | admitted |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1.000000 | +2 | 8.662e+14 | 1.7631 | 12.018 | 0.0 | 0.0000 | 0.0000 | 1872.91 | 4.301e+00 | 1.59e+11 | 1.3e-14 | 0.399 | 1 |
| 1.000000 | -2 | 8.662e+14 | 1.7631 | 12.018 | 0.0 | 0.0000 | 0.0000 | 1872.91 | 4.301e+00 | 1.04e+11 | 2.0e-14 | 0.399 | 1 |
| 0.990000 | +2 | 8.626e+14 | 1.7642 | 12.066 | 208.1 | 0.1141 | 0.0030 | 1552.92 | 2.485e+00 | 5.61e+10 | 3.0e-14 | 0.380 | 1 |
| 0.980000 | +2 | 8.591e+14 | 1.7652 | 12.116 | 295.3 | 0.1632 | 0.0062 | 1419.48 | 1.540e+00 | 1.22e+11 | 1.7e-14 | 0.372 | 1 |
| 0.960000 | +2 | 8.520e+14 | 1.7675 | 12.218 | 416.5 | 0.2331 | 0.0125 | 1222.09 | 6.973e-01 | 9.17e+10 | 2.0e-14 | 0.365 | 1 |
| 0.940000 | +2 | 8.448e+14 | 1.7697 | 12.324 | 507.5 | 0.2874 | 0.0189 | 1062.54 | 3.553e-01 | 1.26e+11 | 9.5e-15 | 0.362 | 1 |
| 0.910000 | +2 | 8.336e+14 | 1.7732 | 12.492 | 616.0 | 0.3550 | 0.0286 | 861.46 | 1.205e-01 | 2.22e+11 | 4.2e-15 | 0.360 | 1 |
| 0.880000 | +2 | 8.222e+14 | 1.7768 | 12.673 | 704.2 | 0.4129 | 0.0386 | 683.16 | 4.902e-02 | 1.29e+11 | 6.0e-15 | 0.362 | 1 |
| 0.840000 | +2 | 8.064e+14 | 1.7817 | 12.933 | 800.8 | 0.4812 | 0.0521 | 476.47 | 7.950e-03 | 3.35e+10 | 2.7e-14 | 0.367 | 1 |
| 0.800000 | +2 | 7.902e+14 | 1.7869 | 13.221 | 880.2 | 0.5429 | 0.0660 | 289.35 | 1.035e-03 | 2.77e+10 | 3.3e-14 | 0.374 | 1 |
| 0.760000 | +2 | 7.735e+14 | 1.7922 | 13.540 | 945.9 | 0.6004 | 0.0801 | 119.98 | 2.344e-05 | 4.02e+10 | 2.2e-14 | 0.384 | 1 |
| 0.720000 | +2 | 7.564e+14 | 1.7977 | 13.898 | 1000.1 | 0.6553 | 0.0944 | -36.19 | -1.003e-06 | 5.76e+09 | 9.3e-14 | 0.396 | 1 |
| 0.680000 | +2 | 7.390e+14 | 1.8034 | 14.301 | 1044.0 | 0.7088 | 0.1089 | -178.47 | -7.404e-05 | 1.94e+09 | 1.1e-13 | 0.411 | 1 |
| 0.640000 | +2 | 7.217e+14 | 1.8091 | 14.762 | 1078.2 | 0.7624 | 0.1232 | -305.65 | 3.417e-04 | 6.42e+07 | 1.4e-12 | 0.427 | 1 |
| 0.600000 | +2 | 7.047e+14 | 1.8148 | 15.298 | 1103.3 | 0.8179 | 0.1372 | -428.69 | -1.140e-02 | 3.19e+07 | 1.9e-12 | 0.448 | 1 |
| 0.580000 | +2 | 6.967e+14 | 1.8175 | 15.602 | 1112.5 | 0.8474 | 0.1438 | -480.58 | -1.715e-02 | 2.32e+07 | 2.5e-12 | 0.459 | 1 |
| 0.560000 | +2 | 6.892e+14 | 1.8201 | 15.937 | 1119.5 | 0.8787 | 0.1500 | -530.33 | -3.489e-02 | 3.55e+07 | 1.9e-12 | 0.470 | 1 |
| 0.540000 | +2 | 6.827e+14 | 1.8224 | 16.310 | 1124.5 | 0.9132 | 0.1554 | -571.32 | -4.688e-02 | 6.54e+06 | 7.4e-12 | 0.481 | 1 |
| 0.530000 | +2 | 6.799e+14 | 1.8234 | 16.514 | 1126.2 | 0.9320 | 0.1577 | -589.71 | -3.991e-01 | 8.41e+05 | 5.3e-11 | 0.014 | 0 |
| 0.990000 | -2 | 8.626e+14 | 1.7642 | 12.066 | 208.1 | 0.1141 | 0.0030 | 2106.27 | 1.259e+01 | 2.18e+11 | 7.5e-15 | 0.442 | 1 |
| 0.980000 | -2 | 8.591e+14 | 1.7652 | 12.116 | 295.3 | 0.1632 | 0.0062 | 2204.44 | 1.623e+01 | 2.73e+12 | 7.1e-16 | 0.464 | 1 |
| 0.960000 | -2 | 8.520e+14 | 1.7675 | 12.218 | 416.5 | 0.2331 | 0.0125 | 2328.75 | 2.249e+01 | 7.98e+10 | 2.0e-14 | 0.501 | 1 |
| 0.940000 | -2 | 8.448e+14 | 1.7697 | 12.324 | 507.5 | 0.2874 | 0.0189 | 2410.55 | 2.841e+01 | 4.29e+10 | 2.3e-14 | 0.539 | 1 |
| 0.910000 | -2 | 8.336e+14 | 1.7732 | 12.492 | 616.0 | 0.3550 | 0.0286 | 2496.33 | 3.648e+01 | 3.98e+10 | 1.6e-14 | 0.597 | 1 |
| 0.880000 | -2 | 8.222e+14 | 1.7768 | 12.673 | 704.2 | 0.4129 | 0.0386 | 2550.39 | 4.460e+01 | 7.89e+10 | 5.1e-15 | 0.663 | 1 |
| 0.840000 | -2 | 8.064e+14 | 1.7817 | 12.933 | 800.8 | 0.4812 | 0.0521 | 2596.85 | 5.383e+01 | 2.54e+09 | 6.2e-15 | 0.028 | 0 |

Isolation = |mu2/mu1| of the projected pencil at the root; reduced residual bar 1e-8; the nonrotating rows are from
`mirror` (1e-12 stagnation stop). `Re f` of the m = +2 branch changes sign between axis 0.76 (119.98 Hz) and 0.72
(-36.19 Hz). K3: every root converged from the predictor (Muller 2-22 iterations; 22 at axis 0.58, 19 at 0.56, 14 at
0.64, 13 at 0.72), reduced residual <= 7.4e-12 over the admitted rows, minimum isolation 6.5e6 (axis 0.54) against the
B2 floor 10, the real projection of every admitted root is admitted (`real_projection_margin` column equals the
complex margin). Report-only: Lorenz ratio 1.1e-3 to 1.4e-2, TT ratio 0.44-0.99, rcond 1.1e-8 to 1.1e-6 (columns, admitted rows).

## Branch endpoints

- m = +2: last admitted axis 0.54 (Omega_e/2pi 1124.5 Hz, Omega_e/Omega_K 0.9132, T/|W| 0.1554, f = -571.3 Hz,
  Im omega -4.69e-2 1/s). Axis 0.52 from the predictor (-0.4600 - 6.6e-6 i): Muller `status 5`
  (NEUTRAL_BRANCH_LOST, 30 iterations, NaN), log `p_0.52_fail1`; B1 halving to 0.53: the complex root converged
  (-0.45355 - 4.885e-5 i, margin 1.35e-2, isolation 8.4e5, reduced residual 5.3e-11) and its real projection is
  refused (admitted = 0). Between 0.54 and 0.53 the margin fell from 0.481 to 0.0135, Im omega changed by x8.5 and
  the interior Delta p/H ratio rose from 0.15 to 61. Result of the admission rule; the second halving (0.535) was not
  run (it moves the endpoint by 0.005 in axis only). Mass shedding (axis ~0.50) and the equilibrium limit (axis
  0.505) were not reached: the branch ends at 0.913 Omega_K by admission.
- m = -2: last admitted axis 0.88 (Omega_e/Omega_K 0.4129, f = 2550.4 Hz, margin 0.663). Axis 0.84: root
  1.99724 + 6.589e-3 i converged (isolation 2.5e9, residual 6.2e-15), admission margin 2.84e-2, real projection refused.
  Same behaviour as the N=1 sequence (ended at axis 0.84).
- Zero crossing of Re omega(+2) between Omega_e 0.72751 (axis 0.76, Re omega 0.0923) and 0.76918 (axis 0.72, -0.0278); linear estimate 0.7595 (987 Hz),
  never evaluated at omega = 0 (no root nearer than 0.0278 code, 36 Hz).

## K4 — angular resolution, n_mu 10 against 8 (bar 1e-3 x Re omega(nonrotating) = 1.44046e-3, code units)

| Model | Omega_e matched | Re omega n_mu 8 | Re omega n_mu 10 | change | / bar | Wall s / peak GB |
|---|---|---:|---:|---:|---:|---|
| m = +2, axis 0.84 (middle) | 0.61591753 / 0.61591753 | 0.366455708 | 0.367139227 | 6.84e-4 | 0.47 | 201 / 4.54 |
| m = +2, axis 0.54 (fastest admitted) | 0.86483881 / 0.86483881 | -0.439406190 | -0.438565859 | 8.40e-4 | 0.58 | 490 / 4.54 |
| m = -2, axis 0.88 (fastest admitted, not in the brief) | 0.54157366 / 0.54157366 | 1.961510638 | 1.962754802 | 1.24e-3 | 0.86 | 204 / 4.54 |

All pass; the nonrotating row of K4 is replaced by K8 (record 1). m = +2 changes by 12.5 % in Im omega at 0.54
(-5.74e-6 -> -5.02e-6 code), report only. The m = -2 point is at 86 % of the bar: pass, not by much. Rows between the
checked models inherit angular_ok = 1 by assumption (no monotone trend demonstrated: 0.47 at 0.84, 0.58 at 0.54);
the two refused rows carry 0. The stage-5 N=1 failure (3.5 % at 0.984 Omega_K) did not occur at 0.913 Omega_K.

## K5 — 201 x 8 against 401 x 8 at the middle model, m = +2, matched (Mb, Omega_e)

201 x 8 at axis 0.8400358 (from `equilibrium 201`: Omega_e(0.84) = 0.6159766 against 0.6159175 at 401, slope -1.649
per unit axis): Omega_e 0.61591699 against 0.61591753 (8.8e-7 relative), Mb error 3.4e-7. Re omega 0.3578538 against
0.3664557: change 8.60e-3 = 5.97e-3 x Re omega(nonrotating) = 5.97 x bar. BAR MISSED (result, not a stop; order not
requested at this model). Wall 95 s, peak 1.47 GB. Evidence `checks.log`.

Nonrotating star at three radial resolutions (`root`, seeded, 8 x 8; same Mb to 1e-5):

| SDIV | Re omega | Im omega | Re f Hz | wall s / peak GB |
|---:|---:|---:|---:|---|
| 201 | 1.4590520797 | 3.09632e-4 | 1897.4 | 100 / 1.47 |
| 401 | 1.4404598260 | 5.26520e-4 | 1872.9 | 241 (with Kelvin start) / 2.92 |
| 801 | 1.4317695450 | 6.27571e-4 | 1861.6 | 311 / 5.82 |

Differences 201 -> 401 -0.018592, 401 -> 801 -0.008690 (ratio 2.14, order 1.10 in Re; Im +2.169e-4, +1.011e-4,
ratio 2.15, order 1.10). With only three points and assuming the asymptotic regime (assumption): Re omega(h -> 0) about
1.4241 (f about 1851.7 Hz), so the 401 x 8 value is about 1.1 % high and the 801 value 0.54 % high; Im omega(h -> 0)
about 7.2e-4, the 401 value about 27 % low. First-order convergence in the radial grid is consistent with the
non-analytic surface response (p^0.111) of the Gamma = 1.8 tail, a CONJECTURE not tested. The N=1 (Gamma = 2) runs
met 1e-3 in Re and 10 % in Im at SDIV 201 (`potential_qnm.nml`). Consequence for the figure: the 401 x 8 values of
Re omega carry about 1 % uncertainty and Im omega tens of percent; the splitting and the zero-crossing location are
at the same relative level.

## K6 — conjugation, middle model (`conjugate`, 1e-12)

m = +2 0.36645570781 + 9.7313e-7 i; m = -2 from -conj: -0.36645570774 + 9.7315e-7 i; |omega(-2) + conj(omega(+2))| /
|omega| = 1.96e-10 (bar 1e-9) PASS. 269 s, 2.92 GB.

## Extra observations (report only)

- `trial ratio l4/l2` (max |c(l=4 trials)| / max |c(l=2 trials)|) is 8.3e-1 at axis 0.99, 2.2e-2 at 0.98, 4.1e-2 for
  the polytrope at 0.96; the coefficient measure depends on the polynomial trial scaling and is not an angular
  content. Not investigated.
- Im omega at axis 0.72 is below the Muller spread (|Im|/spread 0.4); the signs at 0.68, 0.64, 0.60 alternate
  (-, +, -) with |Im|/spread 72, 236, 465.

## Resources (one job at a time, OMP/VECLIB/OPENBLAS 1 thread, MallocLargeCache 0, `/usr/bin/time -l`)

All jobs in [jobs.tsv](fullgr_qnm_mpa1_evidence/jobs.tsv): 401 x 8 roots 92-490 s (median about 130 s), peak 2.92 GB;
n_mu 10 4.54 GB (201-490 s); 201 x 8 1.47 GB; 801 x 8 5.82 GB (under a 9.5 GiB watchdog, 311 s). Maximum 5.82 GB,
below the 10 GiB cap. Swapouts delta (system-wide `vm_stat`): 3064 pages (48 MB) during `k1` and 432 pages during
`p_0.64`, 0 in all other jobs; a second session was compiling (clang, 2 GB RSS) and free memory was 50-51 %, so
the swapouts are not attributed to these jobs (jobs of 2.9 GB) but the zero-swapout bar was not met literally.
Total solver wall about 2.2 h, one build 1 s (incremental), no other job classes.

## UNVERIFIED

- Any independent value of the nonrotating f-mode (K0, dispatcher); the 13.8 % gap to the universal relation (formula
  from memory) is unexplained and may be a property of the star, of the radial truncation (about 1 % in Re), or of the
  solver on a Gamma < 2 tail.
- The second Cowling dip is an l = 4 f-mode (read from the frequency ratio and a seeded root, not verified).
- The radial order 1.10 and the extrapolated values (three points, nonrotating only); no rotating radial series.
- Physical content of the sign and size of Im omega at axis <= 0.72; whether axis 0.535 is admitted.
- The omega code -> rad/s factor is C/sqrt(KAPPA) (checked against the polytrope's 2160.2 Hz to 2e-5 by arithmetic;
  omega and Omega_e sharing one code unit is inferred from `harness :85` and the admission, not derived here).

Reopening: a radial-resolution series on a rotating model (801 x 8 about 5.8 GB, 5-10 min per root) if figure data
at 1e-3 are wanted; a different surface treatment for Gamma < 2 would be a `src/` change (not in this brief).
