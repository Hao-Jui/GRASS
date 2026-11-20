# m=0 QNM band survey degree-6 exit

_2026-11-20 · Base `243fc5f01aba0011d8406f2a5c2f70970f3b3f0e` · 401 × 8 closure, 21 background angles_

## ⚙️ Survey rule

The tail is the joint Frobenius norm of the last two coefficient matrices of the
Gram-diagonally scaled degree-6 fit, divided by the largest coefficient norm.
The exit requires finite norms, a positive denominator and tail ≤ `tail_limit=1e-4`.

```mermaid
flowchart LR
    accTitle: Band survey degree selection
    accDescr: A passing coefficient tail sends the coarse candidates to certification. Otherwise the nested fit supplies candidates and checks convergence before certification.
    coarse[Fit and polish degree 6] --> tail{Tail meets the cutoff?}
    tail -->|Yes| certify[Certify the polished candidates]
    tail -->|No| fine[Fit and match degree 12]
    fine --> certify
```

In `src/qnm/qnm_mode_mod.f90`, lines 557–558 supply DCT-I coefficients, lines 381–392 compute the tail and branch,
lines 395–404 handle the fine match, and line 415 calls the certificate. Failure clears convergence at line 710
and enters existing bisection at lines 922–929. Lines 30 and 885–888 set 12 equal initial real windows.
Lines 34 and 819–825 set and validate the cutoff. Imaginary rays use separate windows.

No new routines. `rg -n 'fill_cheb_fit_stats|norms\(k\) = sqrt|cheb_coeffs_dct1' src tests` found the same matrix norm
at `src/qnm/qnm_mode_mod.f90:603`. The scalar tail at `src/tool/cheb_mod.f90:281–285` uses three modes and a whole-vector norm.

## 📏 Estimator measurements

All four estimator runs used [0.3, 11.6], with both imaginary rays [0.02, 0.60] in magnitude for the unstable case. Central densities were
2.0e15 g/cm³ and 2.616481053e15 g/cm³ for the unstable case. EOS MD5s were `672a8a1fbbd060f0ac746c7d63fa1c2d`
for the N=1, K=100 polytrope and `ce6cc60a31ca995b20888d2f55ba76ce` for SLy_SRq.

E′ requires E6 ≤ 0.002 and matched polished candidates in every window with
tail ≤ 1e-4. All 40 eligible windows pass (sphere 10/12, axis 0.80 9/14,
unstable 11/16, SLy_SRq 10/12). Their largest E6 is 4.89077e-5, 40.89× below
the E′ bar and 408.93× below the landed 0.02 bound. The measured worst tail/E6
is 0.0950627 on the unstable +i ray. At that observed ratio, the cutoff
corresponds to E6 ≈ 1.052e-3, a factor of 19.01 below 0.02. The real-band
minimum is 0.506224 in the ineligible unstable parent [5.00833, 5.95000].

The copied table reports the original E bar, including its single failure. Ray 0 is real. Ray ±1 gives the sign of the imaginary segment.

| Model | Ray | Limits | Tail | E6 | Tail / E6 | Coarse / fine | Match | E bar |
|---|---:|---|---:|---:|---:|---:|:---:|:---:|
| sphere |  0 | [0.30000000, 1.24166667] | 4.30397968e-08 | 4.14472159e-10 | 103.842 | 1 / 1 | yes | pass |
| sphere |  0 | [1.24166667, 2.18333333] | 2.09104724e-07 | 1.76593974e-09 | 118.41 | 0 / 0 | yes | pass |
| sphere |  0 | [2.18333333, 3.12500000] | 5.25654528e-07 | 1.28747682e-08 | 40.8283 | 0 / 0 | yes | pass |
| sphere |  0 | [3.12500000, 4.06666667] | 1.00400663e-05 | 4.35731773e-07 | 23.0419 | 1 / 1 | yes | pass |
| sphere |  0 | [4.06666667, 5.00833333] | 1.03170718e-03 | 1.83033497e-04 | 5.63671 | 0 / 0 | yes | pass |
| sphere |  0 | [5.00833333, 5.95000000] | 5.95745331e-03 | 2.49273021e-03 | 2.38993 | 1 / 1 | yes | pass |
| sphere |  0 | [5.95000000, 6.89166667] | 6.39082469e-05 | 4.37472717e-06 | 14.6085 | 0 / 0 | yes | pass |
| sphere |  0 | [6.89166667, 7.83333333] | 2.27019467e-06 | 7.71848362e-08 | 29.4124 | 1 / 1 | yes | pass |
| sphere |  0 | [7.83333333, 8.77500000] | 9.00309005e-07 | 1.04754628e-07 | 8.59446 | 0 / 0 | yes | pass |
| sphere |  0 | [8.77500000, 9.71666667] | 1.17815237e-06 | 8.87957130e-08 | 13.2681 | 1 / 1 | yes | pass |
| sphere |  0 | [9.71666667, 10.65833333] | 9.13465844e-07 | 6.92328631e-08 | 13.1941 | 1 / 1 | yes | pass |
| sphere |  0 | [10.65833333, 11.60000000] | 5.31559908e-07 | 4.96775107e-08 | 10.7002 | 0 / 0 | yes | pass |
| rotating |  0 | [0.30000000, 1.24166667] | 1.49701913e-07 | 1.59199955e-09 | 94.0339 | 11 / 11 | yes | pass |
| rotating |  0 | [1.24166667, 2.18333333] | 8.51175868e-07 | 9.38318131e-09 | 90.7129 | 3 / 3 | yes | pass |
| rotating |  0 | [2.18333333, 3.12500000] | 1.40089179e-06 | 1.75458938e-07 | 7.98416 | 2 / 2 | yes | pass |
| rotating |  0 | [3.12500000, 4.06666667] | 1.36004974e-04 | 8.08233492e-06 | 16.8274 | 2 / 2 | yes | pass |
| rotating |  0 | [4.06666667, 5.00833333] | 4.76967118e-02 | 2.19669354e-02 | 2.1713 | 1 / 1 | yes | pass |
| rotating |  0 | [4.06666667, 4.53750000] | 3.06453375e-04 | 2.11540867e-05 | 14.4867 | 0 / 0 | yes | pass |
| rotating |  0 | [4.53750000, 5.00833333] | 8.94370916e-03 | 2.45025345e-03 | 3.65012 | 1 / 1 | yes | pass |
| rotating |  0 | [5.00833333, 5.95000000] | 5.52175381e-03 | 1.48051048e-03 | 3.72963 | 3 / 3 | yes | pass |
| rotating |  0 | [5.95000000, 6.89166667] | 1.95145983e-05 | 6.76624439e-07 | 28.8411 | 1 / 1 | yes | pass |
| rotating |  0 | [6.89166667, 7.83333333] | 2.53813774e-05 | 6.24531680e-07 | 40.6407 | 2 / 2 | yes | pass |
| rotating |  0 | [7.83333333, 8.77500000] | 1.63494906e-05 | 4.22827675e-07 | 38.667 | 3 / 3 | yes | pass |
| rotating |  0 | [8.77500000, 9.71666667] | 4.98726141e-06 | 1.07316630e-07 | 46.4724 | 2 / 2 | yes | pass |
| rotating |  0 | [9.71666667, 10.65833333] | 3.68653523e-06 | 9.73344881e-08 | 37.8749 | 1 / 1 | yes | pass |
| rotating |  0 | [10.65833333, 11.60000000] | 1.77462588e-06 | 3.62232747e-08 | 48.9913 | 1 / 1 | yes | pass |
| unstable |  0 | [0.30000000, 1.24166667] | 5.05323572e-08 | 4.14014662e-10 | 122.055 | 0 / 0 | yes | pass |
| unstable |  0 | [1.24166667, 2.18333333] | 2.33112549e-07 | 2.11663892e-09 | 110.133 | 0 / 0 | yes | pass |
| unstable |  0 | [2.18333333, 3.12500000] | 5.65520729e-07 | 3.25373462e-08 | 17.3807 | 0 / 0 | yes | pass |
| unstable |  0 | [3.12500000, 4.06666667] | 1.35004252e-05 | 2.24519424e-07 | 60.1303 | 1 / 1 | yes | pass |
| unstable |  0 | [4.06666667, 5.00833333] | 1.71841526e-03 | 2.96434534e-04 | 5.79695 | 0 / 0 | yes | pass |
| unstable |  0 | [5.00833333, 5.95000000] | 3.07778010e-01 | 6.07987234e-01 | 0.506224 | 1 / 1 | yes | pass |
| unstable |  0 | [5.00833333, 5.47916667] | 2.39245164e-01 | 1.64223838e-01 | 1.45682 | 0 / 0 | yes | pass |
| unstable |  0 | [5.47916667, 5.95000000] | 8.47427367e-03 | 1.58635313e-03 | 5.34198 | 1 / 1 | yes | pass |
| unstable |  0 | [5.95000000, 6.89166667] | 3.11119170e-04 | 3.08455311e-05 | 10.0864 | 0 / 0 | yes | pass |
| unstable |  0 | [6.89166667, 7.83333333] | 6.16389916e-06 | 5.99490381e-08 | 102.819 | 1 / 1 | yes | pass |
| unstable |  0 | [7.83333333, 8.77500000] | 2.00622955e-06 | 1.42472345e-07 | 14.0815 | 0 / 0 | yes | pass |
| unstable |  0 | [8.77500000, 9.71666667] | 2.30862988e-06 | 1.32228210e-07 | 17.4594 | 1 / 1 | yes | pass |
| unstable |  0 | [9.71666667, 10.65833333] | 1.70408834e-06 | 1.09385791e-07 | 15.5787 | 0 / 0 | yes | pass |
| unstable |  0 | [10.65833333, 11.60000000] | 8.99869529e-07 | 7.57421104e-08 | 11.8807 | 1 / 1 | yes | pass |
| unstable |  1 | [0.02000000, 0.60000000] | 4.64929957e-06 | 4.89077269e-05 | 0.0950627 | 1 / 1 | yes | FAIL |
| unstable | -1 | [0.02000000, 0.60000000] | 3.48639533e-09 | 8.46541862e-10 | 4.1184 | 1 / 1 | yes | pass |
| sly |  0 | [0.30000000, 1.24166667] | 1.42401714e-07 | 1.47231241e-09 | 96.7198 | 0 / 0 | yes | pass |
| sly |  0 | [1.24166667, 2.18333333] | 9.57690767e-07 | 2.46876288e-08 | 38.7923 | 1 / 1 | yes | pass |
| sly |  0 | [2.18333333, 3.12500000] | 5.48992252e-05 | 7.99690458e-06 | 6.86506 | 0 / 0 | yes | pass |
| sly |  0 | [3.12500000, 4.06666667] | 4.25003137e-04 | 1.55320496e-04 | 2.7363 | 0 / 0 | yes | pass |
| sly |  0 | [4.06666667, 5.00833333] | 1.46057371e-04 | 1.43956487e-05 | 10.1459 | 0 / 0 | yes | pass |
| sly |  0 | [5.00833333, 5.95000000] | 2.28672249e-05 | 9.74204326e-07 | 23.4727 | 1 / 1 | yes | pass |
| sly |  0 | [5.95000000, 6.89166667] | 1.11838156e-05 | 2.40573394e-07 | 46.4882 | 0 / 0 | yes | pass |
| sly |  0 | [6.89166667, 7.83333333] | 3.71696651e-05 | 9.83318611e-07 | 37.8002 | 0 / 0 | yes | pass |
| sly |  0 | [7.83333333, 8.77500000] | 3.51770754e-05 | 9.08123953e-07 | 38.736 | 1 / 1 | yes | pass |
| sly |  0 | [8.77500000, 9.71666667] | 9.61423600e-06 | 2.56420760e-07 | 37.494 | 0 / 0 | yes | pass |
| sly |  0 | [9.71666667, 10.65833333] | 2.08553090e-06 | 1.08956130e-07 | 19.141 | 1 / 1 | yes | pass |
| sly |  0 | [10.65833333, 11.60000000] | 1.32071274e-06 | 7.72501631e-08 | 17.0966 | 0 / 0 | yes | pass |

## 📊 Rule-on results

Root matching used the larger per-root relative certification tolerance and equal pole and equator node counts.
The trial sets and all floors matched exactly. The unstable incomplete real child [5.00833333333333, 5.47916666666667]
persisted. Both unstable rays exited at degree 6. SLy_SRq passed marginally at 98.2% of the allowed gap.

| Model | Roots matched / base (rule-on total) | Max. gap / tolerance | Incomplete base → rule | Splits base → rule | Early exits | Calls base → rule (floor/coarse/fine/cert) | Wall / CPU base → rule (s) |
|---|---:|---:|---:|---:|---:|---|---|
| sphere | 6/6 (6) | 0.704529 | 0 → 0 | 0 → 0 | 10 | 40/73/72/7 → 40/73/12/9 | 167.91 / 167.56 → 106.62 / 106.43 |
| rotating | 32/32 (32) | 0.880636 | 0 → 0 | 1 → 1 | 9 | 60/81/84/36 → 60/81/30/44 | 298.50 / 297.99 → 237.56 / 237.48 |
| unstable | 7/7 (7) | 0.533817 | 1 → 1 | 1 → 1 | 11 | 50/95/96/13 → 50/95/30/16 | 205.10 / 204.83 → 154.29 / 154.27 |
| sly | 4/4 (4) | 0.982009 | 0 → 0 | 0 → 0 | 10 | 40/73/72/4 → 40/73/12/8 | 142.82 / 142.71 → 100.78 / 100.75 |

Calls totalled 190/322/324/60 → 190/322/84/77, a net saving of 223. Each degree-6 fit uses seven nodes,
with endpoint reuse. A fine fit adds six, while a certificate costs at most three true evaluations per candidate.
Selected trial sets in table order were (8,0), (5,2), (8,0), and (5,0).

## 🪟 Window count scan

| Model | Initial windows | Roots matched / at 12 (total) | Incomplete | Bisections | Early exits | Calls floor/coarse/fine/cert | Wall / CPU (s) |
|---|---:|---:|---:|---:|---:|---|---|
| Sphere | 12 | 6/6 (6) | 0 | 0 | 10 | 40/73/12/9 | 106.62 / 106.43 |
| Sphere | 8 | 6/6 (6) | 0 | 0 | 5 | 40/49/18/9 | 90.85 / 90.81 |
| Sphere | 6 | 6/6 (6) | 0 | 1 | 4 | 40/45/24/13 | 97.04 / 96.99 |
| Sphere | 4 | 6/6 (6) | 0 | 1 | 1 | 40/33/30/17 | 96.98 / 96.95 |
| Axis 0.80 | 12 | 32/32 (32) | 0 | 1 | 9 | 60/81/30/44 | 237.56 / 237.48 |
| Axis 0.80 | 8 | 32/32 (32) | 0 | 1 | 4 | 60/57/36/56 | 232.28 / 232.26 |
| Axis 0.80 | 6 | 32/32 (32) | 1 | 1 | 2 | 60/45/36/60 | 225.99 / 225.95 |
| Axis 0.80 | 4 | 32/32 (32) | 1 | 1 | 0 | 60/33/36/65 | 219.65 / 219.52 |

Recommend `tail_limit=1e-4` and eight initial windows for the measured bands. The minimum with full root parity and complete windows
was four for the sphere and eight at axis 0.80. Eight gave the lowest measured wall time for both qualifying sets. The default is 12.
The 4-window sphere parent [3.125, 5.950] had tail 4.45e-2 and E6 6.90e-2. Both children passed after the split (max E6 1.71e-2).
At axis 0.80 the 6- and 4-window runs stopped with incomplete children [4.06667, 5.00833] and [4.53750, 5.95000],
with tails 4.77e-2 and 8.54e-2 and E6 2.20e-2 and 8.69e-2. The latter is an initial window at 8, giving it room to split
into children with tails 2.92e-2 and 3.77e-4 and max E6 1.66e-2. The high tails sent those fits to the degree-12 check.

## 🧪 Regression tests

Nine QNM rows and two fixtures passed in 334.02 s wall and 333.01 s CPU. The sampled-root row passed all 26 checks. All non-survey root
lines matched speed step 1 byte for byte. The band-survey row passed 22 checks in 41.25 s. The largest F–H2 relative pin gaps were
2.59759e-4 to shooting (bar 2e-3) and 5.46846e-13 to the original sampler (bar 1e-9). The affine and quintic [1, 2] probes
took 8 and 14 search calls respectively, each including one certificate (`tests/qnm/test_qnm_band_survey.f90:172`).

## 🔁 Reproduction and timing

From `/private/tmp/grass-qnm-degree6.bX5dzr`. Scratch `base` and `with-rule` contain the pinned archive plus `instrument.rb` and the
rule overlay in `with-rule`. Commands for E and R, then T and W (`qnm_survey-W` links to `qnm_survey-R`).

```sh
/bin/zsh locked.zsh logs/E-build.activity /bin/zsh build.zsh "$PWD/base" "$PWD/E-build" grass_ci_lib
/bin/zsh driver-build.zsh E
/bin/zsh run.zsh E sphere rotating unstable sly
/usr/bin/ruby check.rb E logs/E-{sphere,rotating,unstable,sly}.log > E-windows.md
/bin/zsh locked.zsh logs/R-build.activity /bin/zsh build.zsh "$PWD/with-rule" "$PWD/R-build" grass_ci_lib
/bin/zsh driver-build.zsh R
/bin/zsh run.zsh R sphere rotating unstable sly
/usr/bin/ruby compare-results.rb R sphere rotating unstable sly > R-table.md
/bin/zsh run-tests.zsh /Users/horay/ptmp/GRASS.wt/qnm_speed
/bin/zsh run.zsh W sphere-8 sphere-6 sphere-4 rotating-8 rotating-6 rotating-4
/usr/bin/ruby compare-results.rb W sphere rotating > W-table.md
```

Each build and solve held `/tmp/GRASS-suite.lock.d`. Two build workers, one solve thread, CPU = user + system.
The eight-second process samples showed no other GRASS solve. Raw activity, wall, CPU, peak RSS and swap readings are in `logs/`.

| Timed runs | Other observed activity |
|---|---|
| E and R sphere | E Celephais Clang/Ninja and `egalerkin_belt_physical`, WebKit, WindowServer. R Wolfram, Chrome, WebKit, WindowServer. |
| E and R axis 0.80 | E Celephais `egalerkin_belt_physical`, Wolfram, WebKit, WindowServer, Spotlight, inference. R Wolfram, WebKit, WindowServer, `agy`. |
| E and R unstable | E Chrome, WebKit, WindowServer. R Wolfram, media and photo analysis, Spotlight, inference. |
| E and R SLy_SRq | E Chrome, WebKit, WindowServer. R Wolfram, media analysis, inference. |
| W sphere 8 / 6 / 4 | Wolfram, Claude, WindowServer / Wolfram, Spotify / Wolfram. |
| W axis 0.80, 8 / 6 / 4 | Wolfram, WindowServer / Wolfram, Spotlight, inference / Wolfram, WindowServer, Safari. |
| E build / link | WindowServer / none sampled. |
| R build and link | Wolfram, Chrome. |
| T build / CTest run | Wolfram / Wolfram, Claude, Spotlight. |

Peak RSS was 2.40 GB. System swapouts stayed at 136736.
