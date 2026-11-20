# Floor-selected trial sets at 401×8

## Rule F

```text
Rule R of qnm_survey_robustness.md:7 with two changes:
(1) Trial set: from the candidate list of the model class, drop sets with
    cond(G) > 1e15, measure the floor n of each remaining set with the A1 stencil
    (five calls, 1e-9 relative shifts) at omega = 0.6, 3.0, 7.1, 10.5, and take the
    set with the lowest median floor. Candidates: nonrotating (8,0), (5,0);
    rotating (7,2), (5,3), (5,2).
(2) Tolerance max(1e-10, 4n) with n clamped log-linear through the selected set's
    four floors (real band). Imaginary rays: one floor per sign at the ray midpoint
    (0.31 i, -0.31 i), tolerance max(1e-10, 4n).
The floor calls count in the cost of the survey (report them separately and summed).
```

_Base `65778443b4c8f8072308ae88d1ad0857cd4dd0c8`, 2026-11-20. [M] measured, [P] protocol, arithmetic or interpretation._

All logs and commands are relative to `$W=$S/floorrule3`, where `S=/private/tmp/claude-501/-Users-horay-ptmp-GRASS/7b9f980c-6b04-4847-963a-de3beb916ebc/scratchpad/survey_diag/robust401`. Run `/bin/zsh ./build_diagnostics.zsh` and each driver command serially with `/usr/bin/time -l`, `VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 GFORTRAN_UNBUFFERED_ALL=1`. Reused `$S/diagnosis2` and its reference archive. The `rg` search for `pencil_stencil|prepare_trial|subroutine survey|displacement_root_tolerance|survey_direction|radial_reference` located the existing stencil, setup, survey, threshold, ray dispatch and interior-profile selection. The disposable driver changes dispatch and parameters. New functions: none.

[P] Compare the median of four positive finite relative floors, using the mean of the two middle values. The old table comparator is the clamped log-linear `n` in `qnm_survey_robustness.md:7`, evaluated at the new anchor frequencies. Floors, thresholds and counts are dimensionless except where indicated. Peak RSS is decimal GB. Spherical matches require both ray node counts and complex gap `|ω−σ|/|ω| ≤ 0.01` for F1, and the S4 real-gap screen for the lower-density case. Rotating representatives use the S1 strongest dominant overlap criterion ≥0.70; shifts compare Re ω to the archived nonrotating closure roots (`qnm_survey_robustness.md:15–17`, `$S/known_roots.dat`).

## F1. Nonrotating regression and lower-density branch

[M] `./qnm_diag floor_real neutral_N1_K100 2e15 1` (`f1_floor.log`).

| Trial | nt | cond₂ G | n(0.6) | n(3.0) | n(7.1) | n(10.5) | Median [P] |
|---|---:|---:|---:|---:|---:|---:|---:|
| (8,0) | 9 | 8.644907e+11 | 7.75914e-13 | 1.15323e-13 | 7.75274e-12 | 2.15158e-8 | 4.264327e-12 |
| (5,0) | 6 | 2.567762e+7 | 7.10389e-13 | 1.85430e-14 | 3.07305e-12 | 3.47625e-10 | 1.891720e-12 |

| n / old n [P] | 0.6 | 3.0 | 7.1 | 10.5 |
|---|---:|---:|---:|---:|
| Old n | 4.22644e-11 | 1.55958e-11 | 6.64264e-11 | 2.71861e-9 |
| (8,0) | 1.836e-2 | 7.394e-3 | 1.167e-1 | 7.914e+0 |
| (5,0) | 1.681e-2 | 1.189e-3 | 4.626e-2 | 1.279e-1 |

[M] `./qnm_diag band neutral_N1_K100 2e15 1 5 0 7.10389E-13 1.85430E-14 3.07305E-12 3.47625E-10` (`f1_band.log`). (5,0) has the lowest median. 6 roots, 152 true calls, 182.104 s survey, 188.14 s process. Incomplete none. With floors: 40+152 = 192 calls, 248.78 s. All six references matched (`qnm_survey_diagnosis.md:191–200`).

| Ref. | Pencil σ [M, archive] | Re ω | Im ω | Nodes P/E | Gap [P] | Estimate / tolerance |
|---|---:|---:|---:|---|---:|---|
| F | 0.7251304 | 0.725293045 | -1.3703e-6 | 0/0 | 2.243e-4 | 3.9640e-11 / 1.0000e-10 |
| H1 | 3.5735343 | 3.573510263 | -5.1576e-5 | 1/1 | 1.592e-5 | 1.9123e-13 / 1.0000e-10 |
| H2 | 5.4484861 | 5.448697725 | -6.9997e-7 | 2/2 | 3.884e-5 | 6.8092e-13 / 1.0000e-10 |
| H3 | 7.2051601 | 7.205898145 | 7.9330e-6 | 3/3 | 1.024e-4 | 1.2480e-12 / 1.0000e-10 |
| H4 | 8.9111017 | 8.920878611 | 1.0717e-5 | 4/4 | 1.096e-3 | 2.3534e-11 / 1.5467e-10 |
| H5 | 10.5899480 | 10.608744386 | 2.6284e-5 | 5/5 | 1.772e-3 | 1.9553e-11 / 1.3905e-9 |

[P] The (8,0) fallback did not trigger because all references matched. Selection of (5,0) triggers the one lower-density rerun under F1.

[M] Lower density, `./qnm_diag floor_real neutral_N1_K100 0.89164e15 1` and `./qnm_diag band neutral_N1_K100 0.89164e15 1 5 0 6.25687E-13 1.50503E-14 7.99935E-12 1.59306E-09` (`f1_low_floor.log`, `f1_low_band.log`). Chosen (5,0), 5/5 S4 radial-pencil references matched (`qnm_survey_robustness.md:119–133`). 6 roots, 152 true calls, 175.525 s survey, 181.59 s process. Incomplete none. With floors 40+152 = 192 calls, 239.73 s.

| Trial | nt | cond₂ G | n(0.6) | n(3.0) | n(7.1) | n(10.5) | Median [P] |
|---|---:|---:|---:|---:|---:|---:|---:|
| (8,0) | 9 | 1.050488e+12 | 8.38620e-13 | 1.53278e-14 | 1.76832e-11 | 2.82426e-8 | 9.260910e-12 |
| (5,0) | 6 | 3.076569e+7 | 6.25687e-13 | 1.50503e-14 | 7.99935e-12 | 1.59306e-9 | 4.312518e-12 |

[M] F–H4 Re ω by order: 1.109464722, 3.041053879, 4.549123894, 5.978811306, 7.379750390. Extra roots (Re ω, pole/equator nodes): 8.835385782 5/5.

## F2. Axis 0.99

[M] `./qnm_diag floor_real neutral_N1_K100 2e15 0.99` (`f2_floor.log`), then `./qnm_diag band neutral_N1_K100 2e15 0.99 5 2 5.23397E-13 2.33342E-16 8.23148E-13 1.47929E-10` (`f2_band.log`). Chosen (5,2). 17 roots, 192 true calls, 296.516 s survey, 302.60 s process. Incomplete [0.300000000, 0.770833333]. With floors 60+192 = 252 calls, 416.30 s. S1 had the single incomplete leaf [0.300000000, 0.770833333] (`qnm_survey_robustness.md:18–21`).

| Trial | nt | cond₂ G | n(0.6) | n(3.0) | n(7.1) | n(10.5) | Median [P] |
|---|---:|---:|---:|---:|---:|---:|---:|
| (7,2) | 42 | 1.804466e+14 | 1.24162e-12 | 1.21529e-13 | 2.75807e-12 | 1.73673e-9 | 1.999845e-12 |
| (5,3) | 45 | 2.098826e+12 | 5.13738e-13 | 6.16784e-16 | 8.86566e-13 | 1.47854e-10 | 7.001520e-13 |
| (5,2) | 32 | 1.415541e+11 | 5.23397e-13 | 2.33342e-16 | 8.23148e-13 | 1.47929e-10 | 6.732725e-13 |

| Ref. | Re ω | Im ω | Overlap | Nodes P/E | ΔRe (%) [P] | Estimate / tolerance |
|---|---:|---:|---:|---|---:|---|
| F | 0.719126436 | -6.8781e-6 | 1.00000 | 0/0 | -0.8500 | 6.7713e-13 / 1.0000e-10 |
| H1 | 3.544251533 | 6.1330e-5 | 0.84581 | 0/1 | -0.8187 | 5.0227e-13 / 1.0000e-10 |
| H2 | 5.427610225 | 4.3143e-6 | 0.94006 | 2/2 | -0.3864 | 5.0096e-13 / 1.0000e-10 |
| H3 | 7.179222825 | 1.2388e-6 | 0.91952 | 3/3 | -0.3656 | 2.1804e-13 / 1.0000e-10 |
| H4 | 8.889961271 | 1.3978e-5 | 0.89158 | 4/4 | -0.2505 | 2.8722e-12 / 1.0000e-10 |
| H5 | 10.576483128 | 7.3415e-6 | 0.83598 | 5/5 | -0.1512 | 4.2485e-11 / 5.9172e-10 |

[P] PASS under the six-reference and ≤2% bars. 11 band roots lack an assigned radial partner (full vectors of overlaps in `f2_band.log`).

## F3. Unstable axis 0.80

[M] `./qnm_diag floor_real neutral_N1_K100 2.48289206089887e15 0.80` (`f3_floor.log`), `./qnm_diag floor_imag neutral_N1_K100 2.48289206089887e15 0.80 5 2` (`f3_im_floor.log`), then `./qnm_diag band_rays neutral_N1_K100 2.48289206089887e15 0.80 5 2 4.01175E-09 1.76763E-14 2.69509E-11 4.54027E-09 1.17040E-12 9.14473E-13` (`f3_band_rays.log`). Chosen (5,2). Ray floors 1.17040e-12 at +0.31i and 9.14473e-13 at −0.31i. Each ray tolerance 1e-10. One [0.02,0.60] window per sign, with at most one bisection.

| Trial | nt | cond₂ G | n(0.6) | n(3.0) | n(7.1) | n(10.5) | Median [P] |
|---|---:|---:|---:|---:|---:|---:|---:|
| (7,2) | 42 | 2.758892e+14 | 8.09086e-8 | 1.02023e-12 | 5.88440e-10 | 1.24702e-8 | 6.529320e-9 |
| (5,3) | 45 | 3.881797e+12 | 4.76177e-9 | 6.21021e-12 | 8.24369e-11 | 6.80508e-9 | 2.422103e-9 |
| (5,2) | 32 | 2.199471e+11 | 4.01175e-9 | 1.76763e-14 | 2.69509e-11 | 4.54027e-9 | 2.019350e-9 |

[M] band 25 roots, 329 true calls, 574.351 s. imag+ 1 roots, 15 true calls, 22.399 s. imag- 1 roots, 14 true calls, 21.102 s. Floor 70 + survey 358 = 428 calls, 757.52 s total. Incomplete leaves [0.770833333, 1.241666667], [1.241666667, 1.712500000], [1.712500000, 2.183333333], [4.537500000, 5.008333333], [11.129166667, 11.600000000]. Imaginary endpoints are magnitudes. Real-band overlap assignments H1, H2, H4, H5.

| Ray | Re ω | Im ω | Nodes P/E | F overlap | Lorenz | TT | Relative gap to A3 [P] | Estimate / tolerance |
|---|---:|---:|---|---:|---:|---:|---:|---|
| imag+ | 1.50031e-14 | 0.139710914243 | 0/0 | 0.998525 | 2.441e-2 | 8.279e-2 | 1.0125e-10 | 8.0053e-11 / 1.0000e-10 |
| imag- | -9.99284e-15 | -0.139710385365 | 0/0 | 0.998525 | 8.180e-3 | 8.432e-2 | 2.0764e-11 | 3.1719e-11 / 1.0000e-10 |

[P] PASS. 2/2 window results match A3 within 1e-8 relative, and 0 extra positive-ray certificates. A3 comparison uses the full complex roots from `$S/diagnosis2/a3.log` (`qnm_survey_robustness_2.md:64–69`). The falsifier is a missing sign, a larger gap or an extra positive certificate.

| Real-band Re ω | Im ω | Nodes P/E | Overlaps F,H1–H5 | Lorenz | TT | Estimate / tolerance |
|---:|---:|---|---|---:|---:|---|
| 0.405030841 | -6.4431e-9 | 2/4 | 0.0652, 0.0446, 0.0284, 0.0194, 0.0172, 0.0170 | 1.416e-1 | 2.439e-2 | 1.4805e-8 / 1.6047e-8 |
| 0.508662548 | 1.6887e-8 | 1/6 | 0.0973, 0.0676, 0.0439, 0.0263, 0.0108, 0.0032 | 2.821e-1 | 4.119e-3 | 1.0736e-8 / 1.6047e-8 |
| 0.572464536 | -1.1950e-8 | 1/6 | 0.0298, 0.0217, 0.0157, 0.0106, 0.0086, 0.0084 | 3.121e-1 | 8.569e-3 | 8.1438e-9 / 1.6047e-8 |
| 0.605030598 | -9.2348e-10 | 2/2 | 0.0897, 0.0653, 0.0449, 0.0278, 0.0160, 0.0126 | 1.501e-1 | 6.864e-3 | 1.0059e-8 / 1.5638e-8 |
| 0.644837670 | -1.2700e-8 | 2/1 | 0.0696, 0.0521, 0.0342, 0.0186, 0.0116, 0.0084 | 9.301e-2 | 1.127e-1 | 2.0394e-9 / 1.2745e-8 |
| 0.703560756 | 1.0790e-8 | 1/3 | 0.1156, 0.0865, 0.0588, 0.0302, 0.0086, 0.0022 | 1.749e-1 | 1.452e-1 | 4.3280e-9 / 9.4250e-9 |
| 0.790385827 | 6.9317e-9 | 2/2 | 0.1033, 0.0815, 0.0507, 0.0242, 0.0101, 0.0032 | 1.231e-1 | 3.082e-1 | 2.6590e-10 / 6.0328e-9 |
| 1.833841749 | 9.5441e-4 | 0/0 | 0.1964, 0.2176, 0.1037, 0.0488, 0.0275, 0.0096 | 2.809e-3 | 5.904e-1 | 1.4258e-13 / 1.0000e-10 |
| 2.512100713 | 6.6433e-5 | 0/1 | 0.0423, 0.1310, 0.0102, 0.0297, 0.0116, 0.0018 | 7.029e-3 | 4.667e-1 | 2.7629e-13 / 1.0000e-10 |
| 3.068275564 | 7.0181e-5 | 0/1 | 0.3676, 0.8612, 0.4564, 0.1771, 0.0988, 0.0407 | 4.253e-3 | 1.141e-1 | 1.6281e-13 / 1.0000e-10 |
| 3.798380371 | 1.0346e-4 | 1/2 | 0.2503, 0.4949, 0.5129, 0.2086, 0.0637, 0.0478 | 2.951e-3 | 1.277e-1 | 2.8226e-12 / 1.0000e-10 |
| 4.258744047 | 3.3590e-5 | 1/2 | 0.0668, 0.1031, 0.3764, 0.0517, 0.0524, 0.0286 | 1.774e-2 | 1.169e-1 | 1.5645e-12 / 1.0000e-10 |
| 4.743391753 | 5.9625e-6 | 1/2 | 0.1384, 0.2168, 0.7267, 0.4321, 0.0871, 0.0763 | 6.260e-3 | 4.406e-2 | 7.1380e-12 / 1.0000e-10 |
| 5.515209887 | 5.4190e-7 | 2/3 | 0.0259, 0.0375, 0.1444, 0.0348, 0.1213, 0.0458 | 3.360e-2 | 7.198e-2 | 1.9028e-11 / 1.0000e-10 |
| 5.700821545 | -3.4680e-6 | 2/3 | 0.0817, 0.1212, 0.3888, 0.6438, 0.2601, 0.0557 | 2.918e-3 | 3.105e-2 | 1.2029e-12 / 1.0000e-10 |
| 6.093846359 | 5.3499e-5 | 2/3 | 0.0379, 0.0599, 0.1310, 0.6126, 0.2755, 0.0005 | 1.879e-2 | 4.283e-2 | 4.0534e-12 / 1.0000e-10 |
| 6.846947702 | -5.5647e-6 | 2/3 | 0.0140, 0.0215, 0.0435, 0.2227, 0.1909, 0.1681 | 2.938e-2 | 9.286e-2 | 2.7678e-11 / 1.0000e-10 |
| 7.271962698 | -1.2049e-5 | 3/4 | 0.0267, 0.0419, 0.0799, 0.3599, 0.8596, 0.3256 | 2.960e-3 | 7.942e-2 | 1.1320e-10 / 1.3972e-10 |
| 7.538244976 | 3.5463e-6 | 3/3 | 0.0036, 0.0048, 0.0066, 0.0766, 0.1223, 0.0083 | 1.702e-2 | 4.678e-2 | 5.6674e-11 / 2.0875e-10 |
| 8.274761131 | 3.5623e-7 | 2/5 | 0.0011, 0.0019, 0.0036, 0.0075, 0.0864, 0.0248 | 3.836e-2 | 1.482e-1 | 4.3893e-10 / 6.3377e-10 |
| 8.640907361 | 4.1563e-5 | 4/5 | 0.0083, 0.0137, 0.0234, 0.0675, 0.4085, 0.8509 | 2.150e-2 | 7.780e-2 | 1.1229e-10 / 1.1008e-9 |
| 9.037136584 | 2.7261e-5 | 4/4 | 0.0010, 0.0013, 0.0009, 0.0039, 0.0603, 0.1542 | 3.287e-2 | 5.195e-2 | 5.5133e-10 / 2.0007e-9 |
| 9.783990058 | 5.2982e-7 | 4/6 | 0.0006, 0.0009, 0.0015, 0.0026, 0.0239, 0.0714 | 3.348e-2 | 1.372e-1 | 3.0378e-9 / 6.1696e-9 |
| 9.988142478 | -8.4664e-7 | 4/6 | 0.0021, 0.0035, 0.0056, 0.0066, 0.0578, 0.4329 | 1.617e-2 | 1.099e-1 | 2.9878e-9 / 8.3936e-9 |
| 10.507956213 | -1.9693e-5 | 5/6 | 0.0002, 0.0004, 0.0008, 0.0031, 0.0020, 0.0133 | 1.604e-2 | 7.475e-2 | 1.2190e-8 / 1.8161e-8 |

## F4. Stable axis 0.80, archived log only

[M] `cat "$S/diagnosis2/a2.log"` using `ROB_SEG`, `CAND`, `Q5_CERT`, `ROB_ROOT` and `ROB_OVERLAP`. Best estimates minimise estimate/tolerance. Refused-candidate minima omit candidates that eventually certified.

| Incomplete child | Held-out error | Polished 6→12 | Certified | Best overall estimate / tolerance | Best refused estimate / tolerance |
|---|---:|---:|---:|---|---|
| [0.300000000, 0.770833333] | 2.62887e-11 | 8→8 | 2 | 2.2209e-10 / 1.5016e-9 (0.148×) | 1.0711e-9 / 1.0521e-9 (1.018×) |
| [0.770833333, 1.241666667] | 5.16869e-11 | 3→2 | 1 | 9.8170e-11 / 3.8622e-10 (0.254×) | 1.1748e-9 / 7.8092e-10 (1.504×) |
| [1.241666667, 1.712500000] | 1.65509e-10 | 2→2 | 1 | 9.0264e-11 / 1.0000e-10 (0.903×) | 2.9407e-10 / 1.0000e-10 (2.941×) |

[P] All three pass the 0.02 held-out bound and each loses at least one certificate at degree 12. The middle child also fails degree matching by candidate count (3→2). Equal counts in the other two children establish only count agreement.

| Re ω in [5.0,6.6] | Im ω | Nodes P/E | Overlaps F,H1–H5 |
|---:|---:|---|---|
| 5.226292229 | 4.2721e-7 | 2/3 | 0.01833, 0.02862, 0.10485, 0.02693, 0.09921, 0.06241 |
| 5.474916214 | 8.2544e-7 | 2/3 | 0.08495, 0.13587, 0.42962, 0.60719, 0.18781, 0.00041 |
| 5.834258691 | 2.4741e-5 | 2/3 | 0.04048, 0.06802, 0.16748, 0.64259, 0.19820, 0.04914 |
| 6.506628959 | -1.4466e-6 | 2/3 | 0.01421, 0.02320, 0.05498, 0.22661, 0.14044, 0.12639 |

## F6. MPA1_SR versus SLy_SR

[M] `md5 -q /Users/horay/ptmp/GRASS/eos/MPA1_SR.dat`, `cp /Users/horay/ptmp/GRASS/eos/MPA1_SR.dat eos/MPA1_SR.dat`, `md5 -q eos/MPA1_SR.dat`. Both hashes `3f4045ae10275f3d3e6e3c17954d6672` (`f6_md5.log`). `./qnm_diag eosseed MPA1_SR 1e15 1 201`, `./qnm_diag eosseed MPA1_SR 1e15 1 401`, `./qnm_diag pencil MPA1_SR 1e15 1 801` (`f6_{201,401,801}.log`). Each loader printed largest adjacent Δln(dp/de) 1.2713E-03 and issued no stiffness warning (`src/core/eos_mod.f90:104–113`). SLy_SR reported 1.1955E-03. All pencil σ_F² > 0 and all seed certificates below use nodes 0/0. The density fallback did not trigger.

[P] B2 selects the lowest σ² with zero interior nodes, interior/full peak ≥0.1 and interior roughness ≤0.1, excluding the last four fluid points (`qnm_survey_driver.f90:365–388`). Use σ=√σ² to seed displacement closure with (8,0), nt=9, n_mu=8, coefficient form on and B2's Rule R tolerance. SLy_SR values at 2.0e15 are from `qnm_survey_robustness_2.md:126–153` and `$S/diagnosis2/b2_{201,401,801}.log`. The table reports measured masses, σ² and closure frequencies. Gap = 100|ω−σ|/|ω|.

| EOS | n_s | Mass (M☉) | σ_F² | σ_F [P] | Re ω | \|Im ω\| | Gap (%) [P] | Estimate / tolerance |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| MPA1_SR | 201 | 2.004932919 | 5.090510122 | 2.2562158855 | 2.1466296962 | 5.1342302e-2 | 5.6359 | 1.1723e-11 / 1.0000e-10 |
| MPA1_SR | 401 | 2.004270397 | 5.014965920 | 2.2394119584 | 2.1805119846 | 2.2516541e-2 | 2.8917 | 4.7729e-11 / 1.0000e-10 |
| MPA1_SR | 801 | 2.004244943 | 4.931484283 | 2.2206945497 | — | — | — | — |
| SLy_SR | 201 | 1.989342119 | 2.262770159 | 1.5042506967 | 1.3796861168 | 7.5291887e-3 | 9.0448 | 5.6137e-11 / 1.2692e-10 |
| SLy_SR | 401 | 1.988789605 | 2.086812215 | 1.4445802901 | 1.3946517962 | 2.9112006e-3 | 3.5861 | 4.0796e-11 / 1.2609e-10 |
| SLy_SR | 801 | 1.988795290 | 2.017394524 | 1.4203501413 | — | — | — | — |

[M/P] Negative spike criterion as in B2's profile evidence. Count σ²<0 with maximum second difference one node inside the aligned surface (n_s div 2) and interior/full peak <0.1. Standard filter uses full-grid roughness ≤0.1 (driver line 385). All listed Im ω are positive. All 19 MPA1_SR negatives at 201 peak in curvature at node 100, and 16 also pass the small-interior criterion.

| EOS | n_s | F roughness full / interior | F interior/full peak | Negative / spikes | Largest negative interior/full peak | Filter admits F |
|---|---:|---|---:|---:|---:|---|
| MPA1_SR | 201 | 0.188979 / 8.07729e-4 | 0.879415 | 19/16 | 1.00000e+0 | no |
| MPA1_SR | 401 | 0.368261 / 1.60420e-3 | 0.894048 | 15/15 | 2.89308e-3 | no |
| MPA1_SR | 801 | 0.293653 / 2.16041e-3 | 0.923801 | 13/13 | 4.28302e-4 | no |
| SLy_SR | 201 | 0.341984 / 3.00944e-3 | 0.866098 | 21/21 | 6.32003e-2 | no |
| SLy_SR | 401 | 0.254790 / 2.13355e-3 | 0.915521 | 19/19 | 5.69306e-4 | no |
| SLy_SR | 801 | 0.276960 / 2.16953e-3 | 0.946058 | 20/20 | 2.85553e-4 | no |

| EOS | σ_F 201→401 (%) | σ_F 401→801 (%) | ω complex distance 201→401 (%) | Re ω change (%) | \|Im ω\| change (%) |
|---|---:|---:|---:|---:|---:|
| MPA1_SR | −0.745 | −0.836 | 2.072 | 1.578 | −56.144 |
| SLy_SR | −3.967 | −1.677 | 1.135 | 1.085 | −61.334 |

[P] Same problem by the specified thresholds. Both MPA1_SR changes at 201→401 exceed 0.2% and its 401 gap exceeds 1%. The closure moves more than the pencil on that step, while the pencil moves more for SLy_SR. [M] MPA1_SR Gram cond₂ 1.329089e+12 at 201 and 1.329011e+12 at 401. Both seeds certify in 11 true calls each.

## F5. Verdict and cost

| Model | Trial / cond₂ G | Median floor | Found / expected | Incomplete | Floor + search calls | Wall (s) | CPU (s) | Peak RSS (GB) | Verdict |
|---|---|---:|---|---|---:|---:|---:|---:|---|
| F1 nonrotating | (5,0) / 2.567762e7 | 1.891720e-12 | 6/6 | 0 | 40+152=192 | 248.78 | 248.08 | 2.900 | PASS |
| F2 axis 0.99 | (5,2) / 1.415541e11 | 6.732725e-13 | 6/6 | 1 | 60+192=252 | 416.30 | 415.71 | 3.567 | PASS |
| A2 axis 0.80 stable | (5,2) / 2.206850e11 | 2.598955e-10 | 5/6 (H3 missed) | 3 | 60+324=384 | 715.46 | 714.01 | 3.589 | FAIL |
| F3 axis 0.80 unstable | (5,2) / 2.199471e11 | 2.019350e-9 | 2/2 F rays | 5 real, 0 rays | 70+358=428 | 757.52 | 756.61 | 3.786 | PASS |
| F6 MPA1_SR | (8,0) fixed / 1.329011e+12 (401) | — | 2/2 F seeds | — | 0+22=22 | 94.17 | 93.98 | 2.540 | FAIL (resolution and gap) |

| Additional cost or F6 breakdown [M] | Floor + search calls | Wall | CPU | Peak RSS |
|---|---:|---:|---:|---:|
| Scratch build | 0+0=0 | 4.21 | 4.12 | 0.170 |
| F1 lower density | 40+152=192 | 239.73 | 239.37 | 3.584 |
| F6 grids 201 / 401 / 801 | 0+11 / 0+11 / 0+0 | 10.61 / 24.06 / 59.50 | 10.55 / 24.04 / 59.39 | 1.269 / 2.540 / 0.248 |

[P] Keep the 0.02 held-out limit and one bisection. Every F4 child meets the model-error bound and has certificate refusals at `max(1e-10,4n)`. Impose the ≥0.70 reference coverage check separately before marking a stable rotating band complete. F6 exceeds both the 0.2% refinement bar and 1% same-grid gap bar.

[P] Stable H3 under other trial sets or tolerances, completeness inside flagged windows, full-band Rule F for either tabulated EOS, 801-point closure, and the continuum gap remain untested. [M] Wall and CPU are process sums. A2 uses `$S/diagnosis2/{a1_stable,a2}.log`. F6 wall includes three radial QZ solves. Removed this lane’s `local_build` (292 KiB) and executable (1124 KiB), retaining sources, EOS copy and logs (`du -sk local_build qnm_diag`).
