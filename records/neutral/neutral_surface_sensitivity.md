<!-- Dispatcher header, 2026-11-21. Measurement lane (Codex sol high, brief
~/.celephais/briefs/brief_neutral_surface_sensitivity_sol_20261121.md), scratch export 232211a, no tracked edit.
Notation: sigma = neutral stationary eigenvalue (the lane wrote lambda; converted here; code headers were renamed
in e2da69c after this export). Relative links (logs/, export/, diagnosis/) pointed into the session scratch and
are not preserved. Dispatcher reading differs from the lane's headline: M3 removes a node with finite enthalpy
excess (~8e-4), i.e. interior matter — it is a wrong-mask control showing the mask matters, not a naturally
occurring error. The natural crossings give equivalent axis-ratio jumps 4e-10 (m=2, ray 12), 2e-11 (m=4, ray 11),
1.7e-6 (m=5, ray 6); the m=2 and m=4 crossings sampled sit on near-polar rays where sin^m(theta) suppresses the
mode, so they do not bound an equatorward crossing. -->

# Neutral surface sensitivity

2026-11-21 · GRASS `dev` export `232211aaddda54d08152fcfa6c8037c092c75af1`.

**Stationary m=2, 4, 5 move beyond accuracy when one supported edge node is removed. The sampled native crossing also moves m=5 beyond accuracy. Axisymmetric m=0 is insensitive in both M4 comparisons.** The registered funding trigger is met for the stationary solver.

The bar is 1e−5 on the change in $R=c_{s,c}^2\sigma$ (stationary) or $R=\sigma$ (m=0). All stationary donors give $c_{s,c}^2=0.3490554456281525$. Below, signed differences are loose minus strict, right minus left, or forced minus strict. Fractional changes use $|\sigma_{\rm ref}|$ in the denominator. Equivalent neutral-point shifts are $-\Delta\sigma/(d\sigma/d(r_p/r_e))$, with the mean of the two bracket slopes. M3 equivalents are linear extrapolations beyond the sampled spacing.

## Fixtures and known answer

Uniform GR, N=1, K=100. The stationary cases each use their own recorded donor at $\bar\epsilon=0.34$. Grid dimensions count stationary angular rays for m≥2 and equilibrium rays for m=0. The original stationary driver ran before switching on the neutral convergence path. The original m=0 test passed 22 assertions.

| m | Axis ratio | Grid, trials (J,K) | Archived σ | Export σ | Archived T/\|W\| | Export T/\|W\| |
|---:|---:|---|---:|---:|---:|---:|
| 2 | 0.7084664973 | 401×12, (6,3) | −5.748781645730840e−6 | −5.749279147019913e−6 | 0.06847518258815347 | 0.06847687001230787 |
| 4 | 0.8601910271 | 801×12, (4,2) | +2.735147825385228e−8 | +2.901093023224608e−8 | 0.03345600715789385 | 0.03345602833500071 |
| 5 | 0.8893702081 | 801×12, (4,2) | +8.958987285025723e−9 | +1.079444060760288e−8 | 0.02633500339503742 | 0.02633513744618573 |
| 0 | 0.9900000000 | 401×41, (3,1) | +1.1893e−9 (post-tail) | +2.20990650303e−9 | 0.00231218950 | 0.00231218950 |

Archived neutral fixture digits are stale. Same-donor integration with the old full-grid rule recovered archived stationary T/|W| within 7.90e−13, 3.24e−13 and 7.07e−14. The cause of the σ differences is unattributed. The current m=2 repeats returned identical σ and T/|W| bit patterns (`BED81D3DD180ABDF`, `3FB187B33D3C3CFA`) and byte-identical eigenfunction files that also matched the original export output. [Archived m=2](export/records/neutral/m45_gap_evidence/roots_summary_cont2.log#L5), [m=4/5](export/records/neutral/m45_gap_evidence/roots_summary.log#L4), [m=0](export/records/eos/eos_tail_results.md#L622), [quadrature change](export/records/core/surface_mb.md#L116), [repeat A](logs/full_repeat_a.log), [repeat B](logs/full_repeat_b.log).

## M1 · stationary tolerance pairs

| m | σ, 1e−7 | σ, 1e−12 | T/\|W\|, 1e−7 / 1e−12 | Equator index, flag loose / strict | Last supported indices, both donors, in ray order |
|---:|---:|---:|---|---|---|
| 2 | +2.17806272507e−4 | +2.38695509697e−4 | 0.0684750076079 / 0.0684749791583 | 201, on / on | 200 198 194 189 185 180 177 173 171 169 167 167 |
| 4 | −8.14110129418e−4 | −8.09679506567e−4 | 0.0334556471678 / 0.0334556443768 | 401, on / on | 400 399 397 393 390 386 382 379 376 373 372 371 |
| 5 | −4.47843809498e−4 | −4.44694849916e−4 | 0.0263349977523 / 0.0263349961326 | 401, on / on | 400 399 398 395 392 389 387 384 381 379 378 377 |

The nominal equatorial s=0.5 node is at s=0.4999999995 on the equilibrium grid. The entire stationary mask is identical within each pair. M1 is blind to mask changes, and M2/M3 carry the mask reading. The relative coefficient 2-norm changes are 2.14e−6, 3.27e−7 and 2.70e−7 for m=2, 4 and 5. Full coefficients are in the [m=2](logs/m2_m1_strict.log), [m=4](logs/m4_m1_strict.log), and [m=5](logs/m5_m1_strict.log) run logs and their loose/forced counterparts. [Neutral equilibrium route](export/src/theory/rotation_solver_mod.f90#L48), [stationary support test](export/src/neutral/nonaxisymmetric/stationary_f_mode_mod.f90#L118), [stationary residual scaling](export/src/neutral/neutral_constraint_mod.f90#L104).

## M2 · sampled stationary crossings

Three geometry-only scouts and four full solves per fixture. The coarse endpoints isolated one ray change, and all four refined support masks agree within each side. The last supported index increases from i−1 to i at the listed ray j. The crossing coordinate interpolates the signed enthalpy excess between the coarse endpoints.

| m, ray j, node i | Axis ratio | Raw σ | T/\|W\| |
|---|---:|---:|---:|
| 2, 12, 167 | 0.7080343256181 | +2.10536871560e−1 | 0.0685616799903 |
| 2 | 0.7080438789989 | +2.05872531572e−1 | 0.0685597660497 |
| 2 | 0.7080629857603 | +1.96546279516e−1 | 0.0685559379179 |
| 2 | 0.7080725391410 | +1.91884154800e−1 | 0.0685540266179 |
| 4, 11, 372 | 0.8596110311780 | +2.94302158031e−1 | 0.0335972193716 |
| 4 | 0.8596177067187 | +2.90905313420e−1 | 0.0335955898364 |
| 4 | 0.8596310578000 | +2.84111562972e−1 | 0.0335923307311 |
| 4 | 0.8596377333406 | +2.80714648649e−1 | 0.0335907011609 |
| 5, 6, 390 | 0.8894624274995 | −6.18665091619e−2 | 0.0263124994524 |
| 5 | 0.8894664359012 | −6.45367786066e−2 | 0.0263115215728 |
| 5 | 0.8894744527044 | −6.87489924931e−2 | 0.0263095658036 |
| 5 | 0.8894784611061 | −7.14194139318e−2 | 0.0263085879140 |

| m | Crossing axis | Fitted σ left / right at crossing | Slopes dσ/d(axis), left / right |
|---:|---:|---|---|
| 2 | 0.7080534323796 | +0.201208191584 / +0.201208404232 | −488.239727 / −488.007844 |
| 4 | 0.8596243822593 | +0.287508468810 / +0.287508477296 | −508.849363 / −508.859806 |
| 5 | 0.8894704443028 | −0.0672070480513 / −0.0660785710543 | −666.168135 / −666.206054 |

[Bracket selection and support checks](logs/stationary-brackets-summary.txt) · [Full reduction](logs/measurement-reduction.txt).

## M3 · frozen stationary controls

The donor fields and global quantities compare byte for byte with M1 strict. Exactly one support flag changes from on to off on ray 1, μ=0.0640568928626. The dropped nodes have finite positive enthalpy excess, so these controls test removing matter inside the fitted surface.

| m | Dropped node | Enthalpy excess before removal | σ strict → forced | Branch overlap strict → forced |
|---:|---:|---:|---|---|
| 2 | 200 | 7.95827218e−4 | +2.38695509697e−4 → −5.73632774523e−1 | 0.99101246 → 0.99077140 |
| 4 | 400 | 8.82246812e−4 | −8.09679506567e−4 → −7.31348517409e−2 | 0.99735679 → 0.99744677 |
| 5 | 400 | 9.87856851e−4 | −4.44694849916e−4 → −6.23126848721e−2 | 0.99763433 → 0.99771184 |

## M4 · axisymmetric tolerance pair and pinned-node crossing

Fixed fixture enthalpy $h_c=0.49195231645432$ ($e_c=2.585803609828017	imes10^{15}\,\mathrm{g\,cm^{-3}}$), strict common seed, and the fixture's radial branch profile. The strict measured σ differs from the original continued value by −2.25e−10. The bracket changes native node (ray 40, index 200) from vacuum to pinned, both skipped by the native local fluid map. The equatorial node remains pinned. A pinned-to-active crossing was outside this bracket. [Pin loop](export/src/neutral/axisymmetric/axisymmetric_neutral_mod.f90#L172), [fixture branch](export/tests/neutral/test_m0_rotating.f90#L85), [bracket log](logs/axisymmetric-bracket-summary.txt).

| Case | Axis ratio | Tol | T/\|W\| | Raw σ | Pinned / FD crossings |
|---|---:|---:|---:|---:|---:|
| Loose | 0.9900000000000 | 1e−7 | 0.00231218879493 | −2.79104994248e−8 | 1 / 0 |
| Strict, bracket left 2 | 0.9900000000000 | 1e−12 | 0.00231218949681 | +1.98454908425e−9 | 1 / 0 |
| Left 1 | 0.9900049103677 | 1e−12 | 0.00231105180698 | +2.43723326559e−7 | 1 / 0 |
| Right 1 | 0.9900063294399 | 1e−12 | 0.00231072316570 | +3.13943383753e−7 | 2 / 0 |
| Right 2 | 0.9900070160542 | 1e−12 | 0.00231056427715 | +3.46290511727e−7 | 2 / 0 |

Crossing at axis 0.9900058144791. The two fitted σ values are +2.88232984021e−7 and +2.89683037770e−7. The signed slopes are +0.0492302800 and +0.0471110567. Branch overlaps are 0.99891208–0.99891285.

## Shifts and readings

| m | Test | Raw Δσ | Fractional Δσ | ΔR | \|ΔR\| / bar | Equivalent Δ(axis ratio) | Reading |
|---:|---|---:|---:|---:|---:|---:|---|
| 2 | M1 | −2.08892372e−5 | −8.75141607e−2 | −7.29150200e−6 | 0.729 | −4.27949586e−8 | Marginal, mask fixed |
| 2 | M2 | +2.12647818e−7 | +1.05685467e−6 | +7.42258788e−8 | 0.00742 | +4.35643220e−10 | Insensitive |
| 2 | M3 | −5.73871470e−1 | −2.40419885e+3 | −2.00312962e−1 | 20,031 | −1.17566791e−3 | Moves beyond accuracy |
| 4 | M1 | −4.43062285e−6 | −5.47206989e−3 | −1.54653303e−6 | 0.155 | −8.70705107e−9 | Marginal, mask fixed |
| 4 | M2 | +8.48598569e−9 | +2.95156025e−8 | +2.96207952e−9 | 0.000296 | +1.66766419e−11 | Insensitive |
| 4 | M3 | −7.23251722e−2 | −8.93256797e+1 | −2.52454952e−2 | 2,525 | −1.42133282e−4 | Moves beyond accuracy |
| 5 | M1 | −3.14895958e−6 | −7.08116944e−3 | −1.09916149e−6 | 0.110 | −4.72683966e−9 | Marginal, mask fixed |
| 5 | M2 | +1.12847700e−3 | +1.67910514e−2 | +3.93901041e−4 | 39.4 | +1.69393404e−6 | Moves beyond accuracy |
| 5 | M3 | −6.18679900e−2 | −1.39124593e+2 | −2.15953588e−2 | 2,160 | −9.28687909e−5 | Moves beyond accuracy |
| 0 | M4 pair | −2.98950485e−8 | −1.50638998e+1 | −2.98950485e−8 | 0.00299 | +6.20606887e−7 | Insensitive, pin set fixed |
| 0 | M4 crossing | +1.45005375e−9 | +5.03083904e−3 | +1.45005375e−9 | 0.000145 | −3.01024212e−8 | Insensitive |

## Resources and scope

| Class | Jobs | Total wall / CPU (s) | Max RSS (bytes) |
|---|---:|---:|---:|
| Original build, EOS, fixtures and prior quadrature diagnosis | 10 | 103.31 / 111.99 | 345833472 |
| Disposable builds and original-path repeats | 5 | 12.27 / 12.04 | 287686656 |
| M1 stationary neutral | 6 | 18.81 / 18.66 | 245612544 |
| M2 geometry / neutral | 9 / 12 | 2.39 / 2.32; 37.29 / 37.16 | 79265792 / 244858880 |
| M3 stationary neutral | 3 | 9.35 / 9.33 | 244301824 |
| M4 axisymmetric neutral | 5 | 21.44 / 21.28 | 158580736 |

All timed jobs ran serially under the shared lock and `/usr/bin/time -l`, with zero swaps and a 10 GiB RSS watchdog. Wall excludes lock waits. No loose donor refused. No adapter, static-tide or radial-neutral sensitivity test, new root solve, or additional crossing ran. The m=0 radial reference setup is reused from the fixture.

[Disposable stationary runner](measure/run-stationary-first.sh), [bracket runner](measure/stationary-brackets.py), [disposable m=0 runner](measure/run-axisymmetric-first.sh), [m=0 bracket runner](measure/axisymmetric-bracket.py), [timing launcher](run-locked.sh). The drivers reuse both original fixture paths, the stationary support loop, and the axisymmetric pin loop. No Fortran procedures added and no main-checkout files changed. Checkout HEAD was `977e3ec27ea69aa5ca57789515e08811e0ad9143` at restart and advanced independently to `c3947116f35e8ec937679cc85d9ade743c92794b`.

## M5–M6 · equatorward crossings

Same strict export and fixtures. Checkout HEAD at follow-up was `ac725223b108f2d90ad04a3d948b9ef8bc1264cd`. Each two-sided linear fit uses four donors with the M2 spacing rule. The offsets use the mean side slopes, with $\sigma$ denoting the stationary eigenvalue. M5’s curvature estimate was 7.845e-06 in raw σ. The equivalent offsets extrapolate the local fits beyond the sampled spacing. m=2 beyond accuracy. m=4 beyond accuracy. m=5 beyond accuracy. m=2 5 scouts/4 neutral, m=4 5 scouts/4 neutral, m=5 5 scouts/4 neutral, 41.52 s wall/41.27 s CPU, peak 0.230 GiB, zero swaps. ¹Signed $c_{s,c}^2\Delta\sigma$ and its absolute ratio to 1e−5. [Scout, four-point data, and fit logs](logs/equatorward-results.txt).

| Test, mode | Crossed (ray, node) | Axis ratio | $\sigma_L$ / $\sigma_R$ | Slopes $d\sigma/d$(axis), L / R | $\Delta\sigma$ (fractional) | Scaled jump / bar¹ | Equivalent Δ(axis) / Δ(T/\|W\|) |
|---|---|---:|---|---|---:|---:|---|
| M5, m=2 | (3, 194) | 0.7063279567226 | +6.90233403153e-01 / +9.71992464899e-01 | -4.94191864e+02 / -5.00920811e+02 | +2.817590617e-01 (+4.0820838e-01) | +9.834953486e-02 / 9834.95 | +5.662857456e-04 / -1.125078689e-04 |
| M6, m=4 | (3, 397) | 0.8561646638030 | +2.00161787393e+00 / +2.03899913803e+00 | -5.08588990e+02 / -5.09246724e+02 | +3.738126410e-02 (+1.8675525e-02) | +1.304813380e-02 / 1304.81 | +7.345245133e-05 / -1.790314758e-05 |
| M6, m=5 | (2, 400) | 0.8935977479665 | -2.81728708286e+00 / -2.77369972302e+00 | -6.75607697e+02 / -6.76622813e+02 | +4.358735984e-02 (+1.5471394e-02) | +1.521440531e-02 / 1521.44 | +6.446735155e-05 / -1.570453998e-05 |
