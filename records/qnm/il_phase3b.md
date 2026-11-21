# IL potential QNM band survey, phase 3b: projection model as the search stage — NO-GO

_2026-11-21 · GRASS Release, GCC, Accelerate · detached base `0eaf78f` · scratch only, no production edit_

**Result.** On the nonrotating band [0.3, 11.5] at 401×8, a Galerkin reduced-basis model of the metric response
reaches a largest relative S error of 9.4e-7 with 6 Hermite snapshots. The pre-registered bar was 1e-9 with at
most 6 snapshots, so the verdict is NO-GO. Nothing was run for the rotating star and nothing was built
(brief `~/.celephais/briefs/brief_il_phase3b_opus_20261121.md`, turn-2 ruling 2). The certification census
found 10 roots taking 2 calls, 1 root taking 1 call and none taking 3. The exact-slope certification (D1) stays
unbuilt (ruling 1).

Labels: [M] measured here, [C] read from code, [P] counted and not measured. Walls are loaded-host
observations at one thread.

## Setup

- Background and resolution as in lane 3a: N=1 K=100, e_c 2.0e15, SDIV 401, MDIV 21, n_mu 8, m = 2,
  trial set (8,1), nt = 18. There are n = 32001 complex metric unknowns. EOS MD5 `672a8a1fbbd060f0ac746c7d63fa1c2d`.
- Scratch tree `git archive 0eaf78f` with a 261-line patch (`il_phase3b_evidence/step0.patch`; namelist and the two run logs beside it).
  - `evaluate_potential_form` keeps U and U' after its derivative solve.
  - It records the row scale of one assembly as R0 (taken at ω = 5.9, the band centre).
  - When the model is on, it replaces the factorised solve with the Galerkin system V^H R0 A(λ) V y = V^H R0 b.
    It uses the production assembly at λ, applied by block products to an orthonormal basis V. It returns
    U_m = V y to the production projection and reports the residual |R0(A U_m − b)|_F / |R0 b|_F.
  - `certify` prints one line per true evaluation.
  - The harness gains a disposable mode `step0`.
- Basis: the columns [U_k, U'_k] are normalised to unit length and passed through an SVD (`zgesvd`). Left
  singular vectors above 1e-13 σ_max are kept.
- Held-out points: 20 real frequencies ω_i = 0.3 + 11.2 (i − 0.37)/20, compared with the true pencil.
  S error = |S_model − S|_F / |S|_F.
- Greedy step: snapshots start at {0.3, 5.9, 11.5}. The next snapshot is the largest-residual node among the 49
  level-2 nodes of the rational stage (8 windows, degree 6), excluding nodes already used.
- Known-answer check at K = 3 [M]: the model reproduces the true pencil at the three snapshots to 1.5e-14,
  8.1e-15 and 1.2e-13 (residuals 1.0e-11 to 9.1e-11).
- The phase-2 dS check validates U' indirectly. dS is the projection of the same U', and it matched central
  differences to 1.4e-10 at 401×8 (`il_phase2.md:99-114`).

## Certification census (production survey, scratch build with one print line) [M]

| Calls per root | Roots | First-call estimates |
|---:|---:|---|
| 1 | 1 | 9.21e-11 (root 10.52669) |
| 2 | 10 | 1.39e-10 … 4.62e-8 |
| 3 | 0 | — |

The survey found 33 sample calls and 21 certification calls, with 0 floor calls and 54 LU. Survey wall
59.60 s, setup 3.41 s; process wall 60.0 s, CPU 59.8 s, peak RSS 0.68 GB. The 11 roots equal the 3a table
(`il_phase3a.md:84-94`) within its printed digits: the largest relative gap is 2.2e-13.

Ten of the 11 roots rejected their first true evaluation because the surrogate candidate was 1.4e-10 to 4.6e-8
away. Each then took one step and accepted the second evaluation. An exact slope changes neither count.

## Step 0: K against error and residual, nonrotating [0.3, 11.5] [M]

| K | snapshot added | columns | rank at 1e-13 / 1e-10 / 1e-8 / 1e-6 | max S error | max residual | model evaluation (s) | greedy pass (s) |
|---:|---:|---:|---|---:|---:|---:|---:|
| 3 | 0.3, 5.9, 11.5 | 108 | 108 / 108 / 108 / 104 | 9.25e-4 | 3.88e-2 | 0.383 | 17.55 |
| 4 | 8.7937822174 | 144 | 144 / 144 / 137 / 115 | 1.36e-6 | 6.02e-4 | 0.432 | 19.42 |
| 5 | 2.7500000000 | 180 | 180 / 175 / 153 / 122 | 4.91e-7 | 7.81e-5 | 0.511 | 22.47 |
| 6 | 7.2062177826 | 216 | 214 / 196 / 162 / 123 | 9.40e-7 | 1.57e-4 | 0.571 | — |

S error per held-out point (residual in brackets for K = 6):

| ω | K = 3 | K = 4 | K = 5 | K = 6 |
|---:|---:|---:|---:|---:|
| 0.6528 | 6.88e-6 | 3.65e-7 | 1.34e-8 | 1.78e-8 (4.98e-6) |
| 1.2128 | 2.29e-5 | 9.70e-7 | 1.47e-8 | 1.76e-8 (1.01e-5) |
| 1.7728 | 3.70e-5 | 1.29e-6 | 7.09e-9 | 7.14e-9 (6.45e-6) |
| 2.3328 | 4.79e-5 | 1.36e-6 | 1.34e-9 | 1.12e-9 (1.36e-6) |
| 2.8928 | 5.46e-5 | 1.25e-6 | 1.53e-10 | 1.05e-10 (1.54e-7) |
| 3.4528 | 5.63e-5 | 1.02e-6 | 3.25e-9 | 1.94e-9 (3.14e-6) |
| 4.0128 | 5.15e-5 | 7.20e-7 | 8.81e-9 | 4.62e-9 (7.48e-6) |
| 4.5728 | 3.93e-5 | 4.18e-7 | 1.36e-8 | 6.48e-9 (9.75e-6) |
| 5.1328 | 2.01e-5 | 1.59e-7 | 1.13e-8 | 5.31e-9 (7.61e-6) |
| 5.6928 | 2.19e-6 | 1.15e-8 | 2.90e-9 | 1.65e-9 (1.40e-6) |
| 6.2528 | 9.11e-6 | 3.60e-8 | 1.51e-8 | 6.43e-9 (4.30e-6) |
| 6.8128 | 8.17e-5 | 1.69e-7 | 1.32e-7 | 7.56e-9 (4.85e-6) |
| 7.3728 | 2.62e-4 | 2.74e-7 | 2.00e-7 | 1.33e-9 (1.74e-6) |
| 7.9328 | 5.39e-4 | 1.97e-7 | 1.32e-7 | 4.97e-8 (1.32e-5) |
| 8.4928 | 7.98e-4 | 4.50e-8 | 4.37e-8 | 3.27e-8 (9.26e-6) |
| 9.0528 | 9.25e-4 | 7.20e-8 | 9.48e-8 | 5.94e-8 (8.53e-6) |
| 9.6128 | 8.38e-4 | 8.17e-7 | 4.68e-7 | 3.33e-7 (6.34e-5) |
| 10.1728 | 5.34e-4 | 1.25e-6 | 4.91e-7 | 9.40e-7 (1.57e-4) |
| 10.7328 | 2.10e-4 | 1.02e-6 | 4.90e-7 | 6.53e-7 (7.27e-5) |
| 11.2928 | 1.92e-5 | 1.42e-7 | 7.33e-8 | 7.59e-8 (8.24e-6) |

- The largest error fell from K = 3 to K = 4 to K = 5 (9.25e-4, 1.36e-6, 4.91e-7) and rose at K = 6 to 9.40e-7.
  At K = 6 the largest errors sit at 9.6 to 10.7 (3.3e-7 to 9.4e-7). Below 9.1 every point is under 6e-8,
  and 2.3 to 5.7 is under 7e-9.
- The residual tracks the S error only loosely: S error / residual ranges from 6.2e-4 to 9.2e-3 over the K = 6
  points. The largest residual among the greedy candidates at K = 5 was at 7.206, while the largest held-out
  error was at 10.17.
- The residual stayed at or above 1.5e-7 at every held-out point for K ≤ 6. The 1e-8 residual bar of the
  original brief was never reached.
- The model roots against the 3a roots were not computed: they were only required once the bar was met.
- Process: wall 128.5 s, CPU 128.5 s, peak RSS 1.28 GB. Snapshots with derivative took 1.058 to 1.067 s;
  plain true evaluations 0.909 s (mean of 20); the SVD 0.23 to 0.64 s.

## Arithmetic with measured pieces

The baseline on this host is the census survey: 59.60 s, so the bar is 0.65 × 59.60 = 38.7 s (3a: 39.2 s). The
fixed part is setup 3.41 s plus 21 certification calls at (59.60 − 3.41)/54 = 1.041 s, i.e. 25.3 s. The model
then has to serve the 33 sample requests.

| Model evaluation | K | S error | wall without guard or greedy | vs baseline |
|---|---:|---:|---:|---:|
| Straightforward (per-λ assembly and block products), measured 0.571 s | 6 | 9.4e-7 | 25.3 + 6.4 + 0.6 + 18.8 = 51.1 s | 0.86 |
| Precomputed fixed-R0 terms, counted 0.1 s, setup 2.5 s [P] | 6 | 9.4e-7 | 25.3 + 6.4 + 2.5 + 3.3 = 37.5 s | 0.63 |
| Precomputed fixed-R0 terms [P] | 4 | 1.4e-6 | 25.3 + 4.2 + 2.5 + 3.3 = 35.3 s | 0.59 |

Measured one-time costs of choosing snapshot placement: the greedy step costs 17.5 to 22.5 s per added
snapshot over 44 to 46 candidates. The per-request residual guard costs at least 0.38 s per request by the
straightforward route.

Both are excluded from the table. Either one alone takes the precomputed rows over the bar. Under the
registered bar (S error ≤ 1e-9 with K ≤ 6) no row qualifies.

## Interpretation (not measured)

- Two candidate causes for the error stalling above 9.6 from K = 4 onwards:
  - the fixed row scale R0, taken at 5.9, against the λ² growth of the vacuum rows near 11.5;
  - singularities of U (zeros of det A) beside the upper band, of the kind measured for m = 0 at a distance of
    0.5 to 0.9 (HANDOFF 2026-11-20, Taylor-moment entry).
  Neither cause was tested. Neither changes the verdict: a λ-dependent row scale or least squares rules out the
  precomputed terms, and then each model evaluation needs the per-λ products measured at 0.38 to 0.57 s.
- Research measured 1e-9 at K = 4 to 5 (`il_algorithm_research_2.md:38-46`) on 201×8, on a band of width 4,
  with a per-λ row scale. This full band is 2.8× wider and the model uses a fixed scale. The difference
  between the two settings is therefore not attributed.

## Reopening conditions

- If the owner accepts a model accuracy of about 1e-6 in S, with the true certification as the only accuracy
  guarantee, the precomputed fixed-R0 rows come to 0.59 to 0.63 of the baseline without a guard. That is
  marginal, within 10 % of the bar.
- Reopening would need three things first:
  - the precomputed evaluation built and measured;
  - a guard costing at most about 3 s per survey;
  - a survey sampled from the model returning the same roots with at most 21 certification calls. The
    candidates would then sit 1e-6 from the roots instead of 1e-9, which may cost a third call per root.
- Per-window models were not measured.

## Not done

Following ruling 2 after NO-GO: no rotating direct band, no reflected-edge window, no cost measurement of a
precomputed evaluation (c), no model roots, no D2-D4 build and no production edit. G0 and G2-G5 do not apply
because nothing landed.

## Reproduction

```sh
git archive 0eaf78f | tar -x -C scratch/s0_src   # then apply scratch/step0.patch
cp /Users/horay/ptmp/GRASS/eos/neutral_N1_K100.dat scratch/s0_src/eos/; mkdir -p scratch/s0_src/{Cont,Res}
cd scratch/s0_src && cmake -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build -j 2 --target test_potential_qnm
build/tests/test_potential_qnm ../s0_nonrot.nml survey   # census (S0_CERT lines)
build/tests/test_potential_qnm ../s0_nonrot.nml step0    # model study (S0_* lines)
```

The namelist `scratch/s0_nonrot.nml` sets SDIV=401, MDIV=21, n_mu=8, j_max=8, k_max=1, survey_band=0.3,11.5,
survey_spherical_trials=8,1,6,1, step0_kmax=6 and step0_bar=1e-9. Builds and runs held
`/tmp/GRASS-suite.lock.d`, one job at a time, with `OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
MallocLargeCache=0`. Swap use stayed at 1394 MB throughout. Logs are in `scratch/logs/` (untracked).
