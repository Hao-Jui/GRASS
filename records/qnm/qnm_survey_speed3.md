# m=0 QNM survey speed step 3

2026-11-20. Release comparison against `a45e41b8d5fea5e8bcc855c667a0bb0002d94009`.

## Floors on demand

`src/qnm/qnm_mode_mod.f90:855–874` chooses the first trial with a finite,
valid Gram matrix and condition at or below `gram_cutoff`. The orders are
`(8,0), (5,0)` for a sphere and `(5,2), (5,3), (7,2)` for rotation.
`qnm_mode_mod.f90:468–476` requires exact frequency equality and a checked
condition for certification cache hits. Sampling retains the existing cache
tolerance.

`qnm_mode_mod.f90:728–786` starts at `tolerance_min` (`1e-10` by default).
Exhausting the budget above tolerance triggers the existing five-point stencil
centred on the last checked frequency, followed by one retry at
`max(tolerance_min, floor_factor*floor)`. The exact cache entry supplies the
first retry check. The same path handles both imaginary signs. Refusals go
through the existing bisection and incomplete-window path (`:927–945`).

`floor_attempts` records each stencil centre, ray, value and success. The
aggregate counts include calls in failed stencils. `floors` holds up to the
first four successful real-band measurements and `ray_floors` holds the last
successful measurement for each sign. Unused entries are zero (`:896–911`).

The test reads the floor and trial fields and uses the selected orders for its
surface-weight check (`tests/qnm/test_qnm_band_survey.f90:72–80,118–139`).
`survey_displacement_background` forwards the selected orders at
`src/qnm/quasiradial/displacement_qnm_mod.f90:142` through
`src/core/analysis_mod.f90:362–364` to the block header at
`src/core/miscellaneous_mod.f90:218–221`.

## Reuse and reproduction

No added functions. The survey reuses `certify`, `sample_survey_pencil` and
`measure_survey_floor` in `qnm_mode_mod.f90:728,455,951`, with the existing
displacement callback and shared operator at `displacement_qnm_mod.f90:978–1014`.
The search across the code, tests and prior survey drivers was

```sh
rg -n 'subroutine (measure_survey_floor|sample_survey_pencil|certify|survey_qnm_band|evaluate_survey_trial)\(' src tests "$scratchpad/survey_diag" -g '*.f90' -g '!build*/**'
rg -n 'floor_evaluations|floor_factorizations|ray_floors|gram_condition|selected_set|%floors' src tests
```

Scratch harness, namelists, raw logs and comparison script are in
`/private/tmp/grass-qnm-speed3.ghs6bS`. The baseline uses a detached export of
the pinned tree with logging for condition-checked cache hits at unequal
frequencies. The census instruments the Part 1 certifier in scratch. Both
use the frozen CI parameter panel, the same equilibrium setup and one thread.

`rg '^CERT_CACHE_NEAR ' logs/base-{a,b}.log` returned zero matches. The
baseline needed 9 and 56 checked calls on the spherical and rotating stable
polytropes respectively. In those runs, the exact-cache change cannot alter
the sampled value supplied by a cache hit.

## 401 × 8 results

Eight real windows. The low-density case uses the block's 15 kHz limit. Counts
are floor / sample / certification. Seconds include equilibrium and setup.
GRASS runs held the suite lock. Other host workloads ran during timing.
Peak model RSS was 1.85 GiB, and the swap-out counts were unchanged.

| Model (`e_c` in `1e15 g/cm³`) | Dev → selected | Root check | Calls, dev → new | Wall s | CPU s |
|---|---|---|---|---:|---:|
| a, sphere 2.0 | (8,0) | 6 byte-identical | 40/67/9 → 0/67/9 | 99.82 → 80.54 | 99.69 → 80.36 |
| b, axis 0.80, 2.0 | (5,2) | 32 byte-identical | 60/93/56 → 0/93/56 | 251.10 → 216.29 | 250.98 → 216.05 |
| c, sphere 0.89164 | (5,0) → (8,0) | 6 → 8, forced dev byte-identical | 40/49/9 → 0/49/11 | 81.84 → 63.49 | 81.63 → 63.28 |
| d, sphere 2.616481053 | (8,0) | Both F rays identical to the [archive](qnm_survey_degree6.md) | 50/101/22 → 5/101/23 | 159.63 → 130.15 | 159.09 → 130.08 |
| d, axis 0.80, 2.48289206089887 | (5,2) | Both F rays within the [archive](qnm_survey_robustness_3.md) tolerance | 70/113/60 → 0/113/60 | 303.84 → 238.10 | 303.26 → 237.71 |
| e, SLy_SRq sphere 2.0 | (5,0) → (8,0) | 4, forced dev byte-identical | 40/93/13 → 10/69/15 | 136.33 → 96.03 | 136.20 → 95.97 |

The unstable sphere had one real-band stencil at `5.691732284465−1.69004182345e-5 i`
with floor `2.6554e-14`, zero ray stencils and one incomplete real-band leaf.
The unstable axis model had zero stencils and one incomplete real-band leaf.
The `+i` and `−i` relative F gaps were `8.144e-11` and `1.198e-11` (bar `1e-10`).
The SLy_SRq EOS MD5 is `ce6cc60a31ca995b20888d2f55ba76ce`. Its maximum
gap to forced dev divided by tolerance was zero, versus 0.982 for the earlier
degree comparison. Two real stencils measured at `3.615214915722−0.056878546923i`
and `3.438027743724+0.054767459465i` gave `5.0663e-13` and `5.1582e-13`.
Both kept the tolerance at `1e-10` and both candidates were discarded.

| Mode | c, shift from [block print](quasiradial_block.md), Hz | e, shift from [archived (5,0)](qnm_survey_degree6.md), code units |
|---|---:|---:|
| F | `+2.32094e-4 − 9.62259e-5 i` | `−7.20744e-5 + 1.24891e-5 i` |
| H1 | `−1.49874e-5 − 1.06660e-6 i` | `−3.48724e-4 − 4.28403e-5 i` |
| H2 | `−1.14164e-3 − 5.73335e-6 i` | `−5.27964e-3 − 4.27316e-4 i` |
| H3 | `−5.93051e-2 − 7.48300e-5 i` | `−1.43538e-2 + 6.52209e-4 i` |
| H4 | `−7.79479 + 2.02544e-3 i` | |
| H5 | `−110.943 − 5.94538e-3 i` | |

## 201 × 6 reference

The three band-test pins move with the approved change of trial order.
`logs/base-ci-forced.log` has the forced `(8,0)` dev run at the CI inputs.
The table gives the old pin and the forced dev complex frequency in code units.

| Mode | Old `(5,0)` pin | Dev forced `(8,0)` | Forced-dev shooting gap |
|---|---|---|---:|
| F | `1.10971212539676 − 2.97170035358947e-5 i` | `1.10971299928268108 − 3.01061518048952765e-5 i` | `2.60546e-4` |
| H1 | `3.04144320663554 − 4.60962171133056e-6 i` | `3.04144319512819550 − 4.61707128146124726e-6 i` | `1.39448e-4` |
| H2 | `4.54964178461566 − 3.54840399149419e-6 i` | `4.54964074448359845 − 3.56823354723722579e-6 i` | `1.21484e-4` |

`ctest-band.log` reports zero complex gaps to all three pins, zero default
floor calls and 29 checks passed in 31.00 s. The `1e-30` refusal used six
stencil evaluations and kept an incomplete leaf. The synthetic tests also
covered both ray signs, a refused stencil and exact cache reuse.

## Certification census and Part 2 decision

`ruby "$lane/report.rb" census` grouped true checks by candidate. The slope
for every step was the centred derivative of the indicated model. A second
check was required when the first relative step exceeded `1e-10`. Every
second check passed. There were no third checks or condition refusals.

| Model | Returned roots | Paths with 1 / 2 / 3 checks | True calls | Predicted secant savings |
|---|---:|---:|---:|---:|
| Sphere | 6 | 3 / 3 / 0 | 9 | 0 |
| Axis 0.80 | 32 | 16 / 20 / 0 | 56 | 0 |

The axis census includes four degree-12 duplicate certificates for roots
19–22, each within `4.62e-11` relative of the retained root. They used eight
of the 56 calls. Their two estimates, in root order, were `(2.3482e-7,
4.6085e-11)`, `(1.0541e-8, 3.8528e-12)`, `(7.6387e-8, 6.6022e-13)` and
`(6.0836e-7, 2.9160e-11)`. A secant estimate passed at all 20 second frequencies, where
the model estimate already passed. Part 2 had no qualifying saving and no
implementation. A 20% reduction requires 12 saved calls. Twelve of the 20
second checks would have to pass at the first checked frequency to reach
that target via first-check improvements. Even the twelfth-smallest first
estimate in those paths was `1.0597e-8` (106 times the tolerance).

### Stable sphere

| Root | Re omega | Model degree | True calls | Relative estimates, in order |
|---:|---:|---:|---:|---|
| 1 | 0.725291648088 | 6 | 2 | 1.4291e-06, 1.7414e-11 |
| 2 | 3.57350676775 | 12 | 2 | 1.1948e-09, 2.4645e-14 |
| 3 | 5.4486664117 | 12 | 2 | 9.5360e-08, 2.0165e-12 |
| 4 | 7.20556909069 | 12 | 1 | 1.2888e-12 |
| 5 | 8.91229074163 | 6 | 1 | 3.3137e-11 |
| 6 | 10.5925004696 | 6 | 1 | 1.4604e-11 |

### Stable axis 0.80

| Root | Re omega | Model degree | True calls | Relative estimates, in order |
|---:|---:|---:|---:|---|
| 1 | 1.65169250239 | 6 | 1 | 1.6618e-11 |
| 2 | 1.32427977116 | 6 | 1 | 2.7058e-12 |
| 3 | 0.975378137817 | 6 | 1 | 4.0949e-11 |
| 4 | 0.815904863092 | 6 | 2 | 2.5759e-09, 1.8487e-12 |
| 5 | 0.779286364855 | 6 | 2 | 2.8258e-10, 7.8844e-12 |
| 6 | 0.748386263554 | 6 | 2 | 5.5732e-09, 6.9735e-13 |
| 7 | 0.667811332769 | 6 | 2 | 2.5845e-09, 3.5942e-13 |
| 8 | 0.627644465116 | 6 | 2 | 2.4643e-08, 4.2420e-12 |
| 9 | 0.599849249732 | 6 | 2 | 2.2833e-06, 5.3156e-11 |
| 10 | 0.568708844077 | 6 | 2 | 3.4695e-08, 1.5490e-12 |
| 11 | 0.532540697928 | 6 | 2 | 1.2757e-09, 2.4332e-11 |
| 12 | 0.48164175723 | 6 | 2 | 1.6196e-09, 5.4832e-12 |
| 13 | 0.391726866514 | 6 | 1 | 2.1504e-11 |
| 14 | 2.95668840446 | 6 | 2 | 4.6774e-08, 8.1292e-14 |
| 15 | 2.35779446119 | 6 | 2 | 5.7529e-09, 5.5227e-15 |
| 16 | 1.71591117927 | 6 | 2 | 2.2102e-08, 2.1818e-13 |
| 17 | 4.0359133707 | 12 | 2 | 2.9462e-10, 8.4811e-14 |
| 18 | 3.64563881449 | 12 | 2 | 2.0242e-09, 9.7374e-15 |
| 19 | 4.54125532426 | 12 | 2 | 1.0597e-08, 7.2437e-14 |
| 20 | 5.22629222923 | 12 | 2 | 2.0648e-10, 4.8417e-12 |
| 21 | 5.83425869125 | 12 | 1 | 9.0380e-13 |
| 22 | 5.47491621401 | 12 | 1 | 1.0885e-12 |
| 23 | 7.22539865036 | 12 | 1 | 1.5573e-13 |
| 24 | 6.98163173195 | 12 | 1 | 3.5123e-12 |
| 25 | 6.50662895942 | 12 | 1 | 8.1662e-12 |
| 26 | 8.65564007423 | 12 | 1 | 7.6432e-12 |
| 27 | 8.28331348931 | 12 | 1 | 3.1193e-11 |
| 28 | 7.8783092753 | 12 | 1 | 7.8096e-13 |
| 29 | 10.1489804484 | 6 | 1 | 1.4503e-11 |
| 30 | 9.6306840644 | 6 | 1 | 5.4511e-11 |
| 31 | 9.34744026859 | 6 | 1 | 5.8766e-11 |
| 32 | 10.959529988 | 6 | 1 | 2.9393e-12 |

Release CTest passed all nine QNM rows and `test_quasiradial_block`.
The block's three shooting pins passed at `(8,0)`. Logs are `ctest-band.log` and `ctest-suite.log`.
