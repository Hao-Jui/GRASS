# Rotating Dirac stage II: outer treatment for the ten-row system (design), 2026-11-22

[M] `git rev-parse --short HEAD` → `7ec7802` (detached `GRASS.wt/d10_outer`). Design only: no src, tests or wolfram
change. Labels: [M] measured (log or record cited), [P] read from code (`file:line`), [D] derived, [A] assumed.
Brief `~/.celephais/briefs/brief_d10_outer_design_opus_20261122.md` with its Continuation 1 (rulings). Ranking order
is accuracy first, cost second (owner ruling of 2026-11-20, `HANDOFF.md:3874`). Options that use a complex radius
are grouped under "needs the owner to reopen the 2026-11-20 closure" (same entry: complex-scaled exterior CLOSED).

## 1. The plain truncated edge cannot meet a 2 % damping bar

[M] D10 probe logs (`records/qnm/qnm_d10_probe_evidence.tar.zst`, `logs/n*_r*.log`, line `TRUNC_TRIAL common`),
N1 at Omega = 0, real omega = 0.72533 (code units), ten-row degree-2 block, edge rows of
`D10/dirac_harmonic_mod.f90:645-666` (decaying powers on c, a, v_E; outgoing slope on the shears):

| trial Im | 9 r_e | 19 r_e | full grid (1e9 r_e) |
|---|---:|---:|---:|
| ten-row, 401 | 4.647542e-5 | 1.175565e-5 | -1.5e-19 |
| ten-row, 801 | 4.647247e-5 | 1.175420e-5 | 6.7e-19 |
| A1 closure, 801 (a176a78 bundle) | 4.6300e-5 | 1.3537e-5 | -1.7e-20 |
| landed closure, 801 (same bundle) | 7.4814e-5 | 1.3193e-5 | 3.0e-20 |

[M] The 9 / 19 r_e ratio is 3.95 (ten-row), 3.42 (A1), 5.67 (landed); 401 -> 801 moves the value by at most
1.2e-4 relative. The degree-2 smooth response behaves the same way (Im 1.297e-3 vs 2.940e-4, Re -2.203e-3 vs
-3.027e-3 at 801). The full compactified grid radiates nothing (Im at rounding). The truncation radius, not the
resolution, sets the damping.
[A] If the edge error falls like R^-p, then p = 3 gives a 54 % error at 19 r_e, p = 2 gives 590 %, and p = 1.84
makes the true value zero; meeting 2 % at 19 r_e needs p >= 6.7.
[D] With 8 nodes per wavelength ([A] rule) on the 401 grid uniform in s, a 15 kHz wave (omega 11.537, wavelength
2.12 r_e) is resolved to R_max = 35.0 omega^-1/2 r_e = 10.3 r_e (9 r_e: 8.5 nodes per wavelength; 19 r_e: 2.1).

## 2. M1: truncated edges against the exact Zerilli exterior (OscillationTub, scratch)

Commands (scratch copy `build-test/m1_otub` of OscillationTub 40ae071; the original tree was not edited):
`cp -R src makefile`; GRASS `eos/neutral_N1_K100.dat` converted with the awk of `il_rotating_im_gap.md:99`
(Gamma0 = Gamma1 = 2, zero shear); `make clean; make`; `./build/bin/a.out > m1.log` under `/tmp/GRASS-suite.lock.d`.
0.41 s wall, 5.1 MB peak RSS, log md5 `bfae820d0275d05fe12af5c46ad426eb`. Scratch edits: `eos_name`;
`outgoing_data`, `cql` made public; the pure-fluid `AKS` takes the exact outgoing data to a radius R, replaces
Z'/Z there by a truncation condition and integrates inward to the surface; disposable driver `main.f90`; a
guard in `tov_tab` (see section 9). Exterior tolerance unchanged (relerr 1e-5, `mod_aks.f90:196-197`).

[M] Known answers first: M = 2.398476 km, R = 11.9640 km (stored 2.3984763 / 11.96430,
`il_rotating_im_gap.md:100`). Flat l = 2 impedance at lambda = r = 1 is -2.28571428571429 (stored -16/7,
`qnm_rotating_dirac_stage2_exterior.md:82`). Exact-exterior f-mode 2161.0101 Hz, 149.0934 ms against the stored
baseline 2160.2449 Hz, 149.3988 ms: +3.5e-4 in f, -2.0e-3 in tau. That is NOT reproduced to the stored digits. The
cause is not isolated; the older build used other TOV steps (`il_rotating_im_gap.md:99`), which is the leading
candidate, untested. The same interior serves every comparison below.

Four edge conditions on Z'/Z at an areal radius r (units of M, outgoing exp(-i sigma r*) under exp(i sigma t)):
v1, tortoise phase only, -i sigma/f (the analogue of today's row); v2, exact flat in areal r; v3, tortoise phase
times the exact flat envelope; v4, exact flat in isotropic r. Reflection |rho| = |u - u_bc| / |conj(u) - u_bc|.

| [M] l = 2, abs(rho), omega (code) | r_iso / r_e | v1 | v2 | v3 | v4 |
|---|---:|---:|---:|---:|---:|
| 0.72533 (F, Omega = 0) | 6 / 9 | 0.887 / 0.573 | 0.158 / 0.0786 | 0.196 / 0.0479 | 0.461 / 0.139 |
| 0.72533 | 19 / 100 | 0.126 / 4.3e-3 | 0.0197 / 2.6e-3 | 3.69e-3 / 2.2e-5 | 0.0236 / 2.6e-3 |
| 0.6015 (F, axis 0.80) | 9 / 19 | 0.754 / 0.191 | 0.095 / 0.022 | 0.0815 / 5.8e-3 | 0.206 / 0.029 |
| 0.3 (band floor) | 19 / 100 | 0.74 / 0.026 | 0.045 / 2.8e-3 | 0.0385 / 1.3e-4 | 0.093 / 2.9e-3 |
| 11.537 (15 kHz) | 3 / 9 | 0.012 / 1.8e-3 | 0.089 / 0.029 | 1.8e-3 / 9.7e-5 | 0.091 / 0.029 |

At omega 0.3 and 9 r_e, v1-v4 give 0.99 / 0.13 / 0.51 / 0.87.
[M] l = 2 f-mode (M omega 0.1085, 2.3 times the F frequency), relative error in Im omega (Re moves <= 3.4e-4):

| r_iso / r_e | v1 | v2 | v3 | v4 |
|---:|---:|---:|---:|---:|
| 6 / 9 / 19 | +3.1 / -17.0 / +2.7 % | -5.1 / +7.3 / -2.0 % | -3.9 / +1.10 / -0.045 % | -9.4 / +8.8 / -2.1 % |

[A] v3 fits abs(rho) ~ R^-3.1...-3.4 and ~ omega^-2.8; the f-mode gives delta tau / tau ~ 2.3 abs(rho), assumed
to transfer. Reading [D/A]: the best flat edge (v3) needs R >= 23 r_e at the F frequency and >= 45 r_e at
omega 0.3 for abs(rho) <= 2e-3 (about 0.5 % in tau). The 401 grid resolves those radii there (R_max 41, 64 r_e)
but not at 15 kHz, so one real edge serves the band only with frequency windows of R. M1 covers the gauge-invariant
wave only; the Dirac elliptic fields carry O(M/R) wave-phase content (exterior record :11).

## 3. Does the Hermite-Loewner survey need a polynomial pencil? [P]

No. `solve_hermite_models` / `fit_hermite` (`qnm_mode_mod.f90:1282-1384`) fit AAA rational models (support <= 16)
to sampled S, S_lambda, S_lambdalambda from `survey_split` (`:102-115`) and add back an exact quadratic part only
when the closure supplies one (`:1320-1328`). The closure is what needs it: `quadratic_block_terms` refuses an
assembly that departs from the quadratic form by > 1e-12 (`qnm_tensor_grid_mod.f90:580-647`, used at
`displacement_qnm_mod.f90:302` and by the lane's Dirac operator), and the second-derivative solve uses
`operator_terms(:,2)` (`displacement_qnm_mod.f90:810-816`). The IL closure already caches only vacuum nodes and
assembles the rest per lambda (`potential_qnm_mod.f90:1325-1353,1689`). [D] So (a2)'s auxiliary unknowns are
optional: they keep the closure untouched; the alternative is an IL-style per-lambda last collar with its own
A_lambda, A_lambdalambda. An exact boundary adds no poles to S (it reproduces the infinite-domain S); spurious
near-axis poles from an approximate one are not measured.

## 4. Candidates with the 2026-11-20 closure standing (real radius only)

Costs [D]: base 0.630 (w/80)^3 + 0.423 (w/80)^2 s per root (`qnm_rotating_dirac_stage2_exterior.md:99`, from the
measured 0.630 s per 401x80 block LU and 0.081 s per 18 right-hand sides, `qnm_algorithm_research.md:118-131`):
40.8 / 90.6 s per 40-root call at cutoff 11 / 15 (40 band roots at axis 0.80, `qnm_rotating_dirac_stage1.md:59`),
scaled by node count N/401 (block LU is linear in blocks). Memory: S1 peak 3.69 GB at 401 x 8, degree 15
(`HANDOFF.md:475`) [M], scaled the same way. Setup and survey sampling excluded.

(a1) Today's edge (decaying powers on the elliptic fields, first-order outgoing slope on G, J). Incoming rejected
only asymptotically (v1 analogue: abs(rho) 0.57 at 9 r_e); tails exact in flat space only; static, growing: yes;
polynomial: yes; 36.7 / 81.5 s at 9 r_e. REJECTED by measurement: radius drift 295 % (section 1).

(a2t) Exact flat outgoing + decaying Cauchy-subspace rows at a real edge, with the Schwarzschild tortoise phase
(the v3 form for every field), and frequency windows of R (section 2).
- Admissibility: flat-exact rejection of incoming waves and admission of tails; static limit exact in flat space;
  growing: yes (analytic for Re lambda > 0).
- Curvature residual: M1 v3, 0.1-0.5 % in tau at the largest resolvable R [A]; the Dirac elliptic part is unknown.
- Polynomial: no (rows rational in lambda, poles at the reverse-Bessel zeros). It becomes polynomial with l
  auxiliary boundary unknowns per wave harmonic (rows linear in lambda; about 120 unknowns at cutoff 15 [D]), or
  stays rational in an IL-style collar (section 3).
- Omega /= 0: exterior rotation beyond R >= 23-45 r_e is neglected, O((J,Q)/R^3) [A].
- New code: general-l flat columns of the ten-row fields in code variables (R5 has l <= 3,
  `wolfram/egal_rotating_dirac.wl:419-474`; regular l = 8 column, exterior record :27-29), edge rows, windows.
  Search `rg -ni 'outgoing_phase|sixth_difference|impedance|riccati|graph' src`: only the first-order slope
  (`qnm_tensor_grid_mod.f90:137-158`). Cost 361-392 nodes, 36.7-40.0 / 81.5-88.6 s, <= 3.6 GB [D]; windows are
  prefixes of `s_gp` (no second grid).

(a3) (a2t) plus O(M/R) column corrections: smaller R, maybe no windows, but a curved-column derivation for every l.
Not above (d1), which reaches the exact Schwarzschild exterior with the same flat columns.

(d1) Real-axis transport of the spherical exterior, from R_far(omega) in to a fixed edge R = 9 r_e.
- Start data are the (a2t) columns at R_far. The ten-row exterior ODE of each harmonic is integrated inward on a
  Schwarzschild background in graph (Riccati) form (exterior record :60). It returns B(lambda) y_R = 0 and B_lambda.
- Admissibility at Omega = 0: exact Schwarzschild to the start error. With R_far(omega) = 213 r_e (omega/0.725)^-0.83,
  v3 gives |rho| <= 1e-6 [A fit].
- Incoming contamination is bounded by exp(2 Im(omega) [phi(R_far) - phi(R)]) (exterior record :33), <= 1.65 for
  Im(omega) R_far <= 1/4: true for the band roots (stage-I roots real, `qnm_rotating_dirac_stage1.md:52`; spherical
  f-mode Im omega 8.2e-4, `il_rotating_im_gap.md:107`). A root beyond that cap is reported unresolved.
- Tails, static, growing: yes (for Re lambda > 0 the outgoing solution grows inward: stable). Polynomial: no
  (IL-style collar). Omega /= 0: spherical beyond 9 r_e, O((J,Q)/R^3) [A], measured by the R-drift.
- Reuse: the lane's `dirac_harmonic_rows` at real r on a Schwarzschild vacuum point
  (`stationary_metric_mod.f90:130-206`, no complex arithmetic); `d02pcf` (`src/tool/nag_compat_mod.f90`). New body: the graph transport (nearest, the
  discrete block Schur sweep, `qnm_algorithm_research.md:324-329`, transports a discrete condition, not an ODE graph).
- Cost: 36.7 / 81.5 s plus transport [A] (5-25 wavelengths per harmonic, 0.05-0.75 s per evaluation with its
  derivative): +3-30 s per call. Memory 3.3 GB [D].

## 5. Candidates that need the owner to reopen the 2026-11-20 closure

(b-S) A fixed complex ray from R0 = 6-9 r_e, r = R0 + exp(-i theta) rho, with the closed-form isotropic Schwarzschild
metric of the star's M on the ray.
- Admissibility: rejects incoming waves for damping angle abs(arg omega) < theta; admits tails (decaying fields
  vanish at the ray end); static: yes; growing lambda > 0: decays as cos theta. Re omega < 0 mirrors not computed.
- Polynomial: yes (same quadratic rows); quadratic cache and survey unchanged. Exact at Omega = 0 to ray
  discretisation; at Omega /= 0 the background jumps at R0 by O((J,Q)/R0^3), estimated 1e-4 at 6-9 r_e [A].
- The spherical ray decouples by harmonic: eliminate it per harmonic with `solve_block_system` at width 7 (polar).
- New code: complex radius and vacuum potentials through `prepare_point_geometry`, `linearized_ricci`
  (`stationary_metric_mod.f90:12-24,130-206,480-545`) and the lane's frame jets and rows (one body, real callers at
  zero imaginary part; complex division can move real pins at rounding level); ray nodes outside `s_gp(:n_s)` (a
  second radial grid, owner decision); (d2) as the ray stencil.
- Ray size [D, rule |lambda| h <= 0.5 or 0.25, decay to e^-14, theta = 45 deg]: 200-370 nodes for the band
  0.3-11.54. The proposal's 120 nodes hold for a narrow band only.
- Cost: dense ray 544-731 nodes, 55-74 / 123-165 s, memory 5.0-6.7 GB; ray eliminated per harmonic about
  36-38 / 79-83 s, about 3.3 GB [D].

(b-C) As (b-S) with the equilibrium exterior continued to the ray (Chebyshev interpolant in x = R0/r per angular
family; ray image within 0.18 of [0,1], nearest singularity at x >= R0/r_e [D]). Exact rotating exterior to
interpolation error, but the ray is dense in l (full cost). Below (b-S) unless (b-S)'s Omega /= 0 R0-drift fails;
Hartle-Thorne, Kerr or two-soliton exteriors (map to quasi-isotropic gauge needed) rank the same.

(b-N) The proposal's vacuum solve on the ray: a second solver for the KEH sweep's operation (`spin_integration_mod`);
the reuse rule blocks it unless (b-C) fails.

(d2) Smooth contour uniform in a real parameter, dr/dsigma = r_e/(1-sigma)^2 exp(-i theta b(sigma)), b a smooth
step: reuses `deriv_s_and_ss_1d` with a complex chain-rule factor (`perturbation_grid_mod.f90:596-616`), no corner
rows. The recommended discretisation of (b-S), not a separate treatment.

(c) The transport map of the exterior record: certified, arc plus ray contour (exterior record :45), rotating
exterior. 1001 / 2012 s per call, 3.08 / 4.54 GiB [A] (`:99-112`). Cost reference only.

Rejected:
- Hyperboloidal slicing: the Dirac / maximal gauge lives on t-slices; the all-field factor makes the elliptic tails
  unbounded (exterior record :13) [D]. A CMC-slice gauge is a new formulation.
- The full compactified grid: rcond 3.9e-17, Im at rounding (section 1) [M].

## 6. Recommendations (accuracy first)

**With the closure standing: (d1)**, built in two stages. The first stage is (a2t) itself, which is (d1) with
R_far = R.
- Stage 1: the general-l flat Dirac columns with tortoise phase as the edge rows, the IL-style collar, windows of R.
  Stop there if the test below passes.
- Stage 2: add the real-axis transport, fix R = 9 r_e and drop the windows.
- R_far is a run-defining parameter in the parameter file.
- Expected accuracy at Omega = 0: stage 1 about 0.1-0.5 % in tau [A, from M1]; stage 2 exact to about 1e-6 for
  weakly damped roots.

**If the closure is reopened: (b-S) with the (d2) contour and per-harmonic ray elimination.**

Gap:
- Accuracy for band roots [D]: none expected (both exact at Omega = 0 for Im(omega) R_far <= 1/4; both spherical
  beyond 6-9 r_e at Omega /= 0). (b-S) adds damped roots up to angle theta, needs no general-l flat columns and
  keeps the pencil quadratic.
- Cost: (d1) 40-67 / 85-112 s against (b-S) 36-38 / 79-83 s per call (dense ray 55-74 / 123-165 s).
- Implementation: (d1) changes the closure (collar) and adds a transport body plus a Wolfram derivation; (b-S)
  makes the shared vacuum metric path complex and adds a second radial grid.
- Both stay above the 60 s target at cutoff 15; no root is dropped (ruling of 2026-11-20).

## 7. Decisive tests (specified, not run; scratch first; bars registered here)

Common known answer: the N1 Omega = 0 l = 2 f-mode from the ten-row pencil (stage III from the stage-I l = 2 root)
against OscillationTub, Re within 5e-4 and tau within 2 % (design T4, `qnm_rotating_dirac_design.md:114`). Use
the refined reference 2160.241528 Hz, 149.396239 ms (`il_rotating_im_gap.md:107`).

(d1), with the closure standing:
1. Flat vacuum: the exact outgoing degree-2 column (R5, l <= 3) is reproduced at R = 9 r_e to 1e-8 relative with
   order >= 4 on 201/401/801. Wrong variant: start data without the flat envelope (v1) must miss by >= 10 %.
2. N1 probe, omega 0.725 and 0.3: trial Im with R in {9, 13} r_e (stage 2) or in the windows (stage 1), and R_far,
   2 R_far, at 401/801. Bar: spread <= 0.4 % of Im (exterior record :90, T4 radius bar) and 401 -> 801 change
   <= 1e-3. Wrong variant: today's row, measured 295 % (section 1), must stay outside.
3. The f-mode known answer above.
Fail at 1 or 3: the design is wrong. Fail at 2 in stage 1 only: build stage 2.

(b-S), if reopened:
1. Flat vacuum: the exact outgoing degree-2 column through the contour, R0 = 6 r_e, theta in {30, 55} deg, 1e-8 and
   order >= 4. Wrong variant: theta -> -theta must select the incoming column (error O(1)).
2. N1 probe, omega 0.725 and 0.3: R0 in {6, 9} r_e x theta in {30, 55} deg x ray nodes {200, 370}, 401/801. Bar:
   spread <= 0.4 % in Im. Wrong variant: theta -> -theta moves Im by >= 50 %.
3. The f-mode known answer above, unchanged across R0 and theta.
4. Later, once a rotating ten-row interior exists: R0-drift at axis 0.80 within the same 0.4 % (the Schwarzschild ray).

Cost of either test [A]: one Wolfram batch for the flat columns (needed by (d1) only beyond l <= 3), probe jobs
<= 100 s each at <= 1.74 GiB (`HANDOFF.md:13`), one stage-III root per case.

## 8. Proof obligations (later Wolfram lane, Codex)

- W1, (a2t)/(d1): the general-l flat outgoing and decaying subspace of the ten-row system in code variables (7 of 14
  polar, axial likewise), the regular l = 8 column, rank 7 at every r > 0, and the tortoise-phase form.
  Control: a wrong envelope gives a raw residual.
- W2, (d1): the Schwarzschild exterior ODE of each harmonic has an invertible leading radial matrix on [R, R_far]
  (flat orders 8/4/14/6, D1). The graph identity K' = A21 + A22 K - K A11 - K A12 K, and its lambda-derivative.
- W3, (b-S): every denominator of the ten-row rows (sigma, psi, r, d+e, 1 -/+ M/2r) is nonzero for |r| >= R0 > M/2
  on the ray. The decaying subspace at the ray end has dimension 7 (polar) for |arg lambda - pi/2| < theta, at
  lambda = 0, and for lambda > 0. Control: theta -> -theta selects the incoming subspace.
- W4, both: exact flat outgoing column values in code variables for test 1 (R5 sections reused).

## 9. Owner decisions, unverified items, found not fixed

Owner decisions: reopening the closure (section 5); ray nodes as a second radial grid ((b) only; (a2t) windows and
(d1) use prefixes of `s_gp`); complex radius in the shared vacuum metric path (b); an IL-style non-polynomial
collar in the shared closure ((a2t) without auxiliaries, (d1)); a spherical exterior beyond R or R0 at Omega /= 0.

Unverified: the Dirac elliptic-field part of the edge error (M1 is gauge-invariant Zerilli, l = 2 only); the
transfer of delta tau / tau ~ 2.3 abs(rho) to the F frequency; the R^-p model of section 1; the Omega /= 0
spherical-exterior error; the ray and transport sizing rules and every [A] cost; the f-mode known answer
(reproduced to 3.5e-4 / 2.0e-3 only).

Found, not fixed: the current OscillationTub `tov_tab` (`src/background/mod_tov_tab.f90:95-97` at 40ae071) takes a
final step past the converted N1 table, writes a NaN row, and reports M = NaN. Its loop exits only on p_o < p. The
scratch copy restores the last finite state; the original tree was not edited.
