# IL potential QNM solver: mathematical optimisation study — 2026-11-22

Part 1 of 2 ([part 2](il_math_study_2.md): proposals 5-8, rejected directions, failed predictions, unverified
items, resources, reproduction).

Brief `~/.celephais/briefs/brief_il_math_study_fable_20261122.md` with the acceptance rulings. Base `b0487f1`,
worktree `GRASS.wt/il_math_study`. Research only: no `src/`, `tests/`, panel or CMake file of the worktree changed.
Functions added to production: none.
Labels: [D] identity checked to rounding (here always by exact numerical check, no Wolfram run), [M] measured here,
[C] read from code, [P] projected from measured pieces, [H] hypothesis.
Instrument: a scratch copy of `b0487f1` under `build/study_src` with timer calls inserted by
`il_math_study_evidence/instrument.py` (anchors asserted line by line), the unchanged harness
`tests/qnm/test_potential_qnm.f90` in `survey` and `root` mode, and the disposable driver
`il_math_study_evidence/il_study.f90`. Release, GCC, Accelerate, one BLAS thread.
Host: loaded throughout (1-minute load average 58 at the first survey, 3.8-6.5 afterwards). Shares, LU counts and
call counts are the primary numbers; every wall is a loaded single run.
Models: N=1 K=100, e_c 2.0e15, sphere; MPA1_SR, baryon mass 2.0 Msun, axis 0.88 (Omega_e 0.5420,
0.413 Omega_K). Both 401 x 8 rays, MDIV 41, equilibrium tolerance 1e-12, m = 2, trials (8,1), nt = 18,
band [0.3, 11.5], surrogate LOEWNER.

## 1. Cost map [M]

### 1.1 One survey

| | N1 sphere, m = +2 | MPA1 axis 0.88, m = +2 | MPA1 axis 0.88, m = -2 |
|---|---:|---:|---:|
| roots | 11 | 10 | 8 |
| Hermite samples / native samples | 9 / 0 | 9 / 43 | 9 / 0 |
| certification calls / floor calls | 18 / 0 | 17 / 0 | 17 / 5 |
| metric LUs | 27 | 69 | 26 + 5 |
| survey wall, s (loaded) | 55.2 | 101.3 | 55.9 |

Stage totals inside those surveys (N1: one survey of 27 LUs; MPA1: both signs plus the harness's reflection check,
104 LUs, 158 s timed). Per-call figures are the mean of the stage.

| Stage (`file:line` at `b0487f1`) | N1 s | N1 % | MPA1 s | MPA1 % | per call, s |
|---|---:|---:|---:|---:|---:|
| block LU, `factor_block_tridiagonal` (`perturbation_grid_mod.f90:883`) | 16.39 | 29.7 | 66.35 | 42.0 | 0.61-0.64 |
| - `zgetrs` on the upper block (:916) | 10.58 | 19.2 | 42.49 | 26.9 | 3.0-3.1 ms per block |
| - `zgetrf` (:911) | 3.63 | 6.6 | 14.60 | 9.2 | 1.03-1.07 ms |
| - `zgemm` (:908) | 2.18 | 4.0 | 9.25 | 5.9 | 0.62-0.68 ms |
| assembly, `assemble_qnm_metric_band` (`potential_qnm_mod.f90:1746`) | 10.09 | 18.3 | 40.45 | 25.6 | 0.34-0.39 |
| condition estimate (`perturbation_grid_mod.f90:817-835`) | 7.13 | 12.9 | 11.87 | 7.5 | 0.30-0.40 |
| block solves, 18 right-hand sides (:840) | 6.99 | 12.7 | 15.51 | 9.8 | 0.086-0.089 |
| derivative right-hand sides and jets (`potential_qnm_mod.f90:1769-1807`, without their solves) | 3.5 | 6.3 | 5.1 | 3.2 | 0.13 |
| setup (`prepare_potential_qnm`, :580) | 4.21 | 7.6 | 9.90 | 6.3 | 4.2-5.0 per setup |
| projection (:1821-1895), incl. 750 / 1163 Cowling-only calls | 2.53 | 4.6 | 5.39 | 3.4 | 0.003-0.004 |
| Hermite fits and scans (`qnm_mode_mod.f90:1282`) | 2.11 | 3.8 | 2.70 | 1.7 | 1.1-1.4 per pass |
| row scaling and copies (`perturbation_grid_mod.f90:782-811`) | 1.01 | 1.8 | 3.67 | 2.3 | 0.035 |
| U jets (:1763-1768) | 1.01 | 1.8 | 3.01 | 1.9 | 0.03-0.04 |
| node blocks and sources (:1689-1741), surface rows (:1942), admission (:873-911) | 0.58 | 1.1 | 2.22 | 1.4 | 0.02 |

- An evaluation with S, S' and S'' costs about 1.5 s: LU 40 %, assembly 25 %, three solve sets 17 %.
  A certification call adds the condition estimate: about 1.9 s.
- Certification holds 64 % of the N1 survey wall (35.1 s: 18 calls for 11 roots; 7 roots take two calls).
- The condition estimate is 7 block solves of one right-hand side at 0.043 s each [M, seeded-root run].
- Assembly split [M]: jet-map loop (`qnm_tensor_grid_mod.f90:467-504`) 79-81 %, allocation and zero fill of
  23.2e6 entries (:407-420) 8-9 %, row scale (:550) 10-11 %.
- Setup split, N1 / MPA1 rotating: vacuum terms (`potential_qnm_mod.f90:1353`) 2.38 / 2.41 s; grid nodes
  (:1362-1368) 0.57 / 0.90 s; surface product points (:1369-1381) 0.17 / 0.34 s; quadrature nodes (:1382-1389)
  0.76 / 1.20 s; everything before the form (:598-681) 0.32 / 0.10 s.

The largest single item is not a kernel. On MPA1 axis 0.88 the direct band used 52 samples for 10 roots because
the nine-sample Hermite fit was refused and the survey resampled natively (section 2.2).

### 1.2 One seeded root

N1 sphere, seed 1.6615 + 8.2e-4 i, default Newton driver: 4 evaluations (3 with S', then the final one with
condition estimate, residual, Lagrangian ratio and classification), 4 LUs, root 1.6615261911495 + 8.1929542149e-4 i,
last step 1.6e-14. Solver wall about 6.5 s after removing a 4.6 s instrumentation artefact (the fill count runs
inside the first assembly); setup 4.25 s. The final evaluation is one of the four LUs and is made at a point
1.6e-14 from the last Newton iterate (`potential_qnm_mod.f90:2116-2118`, :2142-2154).

## 2. Ranked proposals

Savings are fractions of the measured end-to-end wall of the stated job. Nothing below is implemented.

| # | Proposal | Mechanism | Saving | Status | Risk |
|---|---|---|---|---|---|
| 1 | Skip the reflected branch at Omega = 0 | reflected pencil is bitwise the direct pencil | 50 % of the spherical non-radial block | identity [D], saving [P] | none found |
| 2 | Refused Hermite fit adds nested samples instead of discarding | 9 LUs thrown away, 43 native samples taken | 38 % of the MPA1 0.88 two-sign survey | [M] with 13 samples; nested rule [P] | sample count is not a certificate |
| 3 | Second certification call and seeded final call from the Taylor pencil | S(omega_2) is known to rounding from S, S', S'' at omega_1 | 24 % of the N1 survey; about 20 % of a seeded root | pencil identity [M]; saving [P] | drops the second independent LU |
| 4 | Skip the mixed-derivative products off the surface support | coefficient is roundoff at 96-98 % of the nodes | 8-10 % of survey and root | [M] exactness and time | shared assembly, bits move |
| 5 | Return the Newton-corrected root | accepted root is the evaluated point, step not applied | Im error 1e-4 -> rounding on one-call roots | [M] | none found |
| 6 | Degree guards on a node subsample | guards re-evaluate proven polynomial identities | about 35 % of setup | [C] counts x [M] stage times | weaker runtime guard |
| 7 | Smaller trial set from the larger pencil | sub-pencil is bitwise the principal submatrix | a setup and a survey in the fallback path; free truncation estimate | [D] | none found |
| 8 | One-node blocks in the LU | fewer flops, more of them in `zgemm` | about 10 % of an evaluation | kernel [M] 1.40x | shared body, weaker pivoting |

### 2.1 Proposal 1 — the reflected branch at Omega = 0 is a duplicate

Identity. With lambda = i omega, at Omega = 0: S_m(conj lambda) = -conj S_m(lambda), i.e.
-conj(S_m(-conj omega)) = S_m(omega). The reflected survey callback evaluates exactly the left side
(`potential_qnm_mod.f90:438-439`, :452-455, :483-484, :516-520). Together with the landed relation
S_{-m}(omega) = -conj(S_m(-conj omega)) (`il_phase3a.md` D4; `check_potential_pencil_reflection`, :328) this gives
S_{-m} = S_m at Omega = 0: the second branch of `survey_potential_background` (:188-211) repeats the first.

Measured [D by exact check], 201 x 8, five frequencies 1.2 .. 10.5 with Im omega = 1e-4 omega
(`reflect_201_axis*.log`):

| Omega_e | -conj(S_m(-conj w)) vs S_m(w) | S_{-m}(w), independent setup, vs S_m(w) | S_{-m}(w) vs -conj(S_m(-conj w)) |
|---:|---:|---:|---:|
| 0 | 0 exactly (all five) | 2.7e-16 .. 2.7e-14 | 2.7e-16 .. 2.7e-14 |
| 0.0547 (axis 0.999) | 0.052 .. 0.20 | 0.052 .. 0.20 | 3.0e-16 .. 3.3e-14 |
| 0.1724 (axis 0.99) | 0.18 .. 0.84 | 0.18 .. 0.84 | 2.8e-16 .. 7.0e-15 |

- Condition: Omega_e = 0 exactly. The defect is first order in Omega (0.20 at 0.0547, 0.84 at 0.1724, omega = 1.2):
  s = -i u^t (lambda + i m Omega) (`potential_closure_mod.f90:58`) mixes real and imaginary parts of lambda.
- Not proven symbolically. The zero is bitwise, which complex arithmetic gives only if every lambda enters through
  operations that commute with conjugation; that is the content of the identity on this discretisation.
- Code [C]: the loop runs both branches whatever `rotating` is (:188-211); `survey_nonradial_background` (:228)
  calls it for every star.
- Saving [P]: half of the spherical "Non-radial modes" block, 83.6 s -> about 42 s (HANDOFF 2026-11-22, same
  model and grid); nothing for rotating stars.
- Im(omega): unchanged, the copied list is the list the second survey would return.
- Existing body: `survey_potential_background`; copy `results(1)`, `bands(:,1)` and the work counters when
  `.not. rotating`. No new function.
- Validation test: spherical non-radial block row; both lists byte-identical to the present output, LU count
  halved. Wrong variant that must fail: the same copy at axis 0.999 (roots differ at order m Omega).
- Falsifier: a nonzero gap in column 2 at Omega = 0. Checked: 0 at five frequencies.

### 2.2 Proposal 2 — a refused Hermite fit should be refined, not discarded

Observation [M], MPA1 axis 0.88, direct band: the nine-sample Hermite-2 fit has training residual 1.2754e-5
against the bar 1e-5 (`qnm_mode_mod.f90:1347-1350`), so the band is refused; the nine evaluations with S, S', S''
are dropped (`context%cached = 0`, :1779) and the rational stage takes 43 fresh samples (:1780).

| MPA1 axis 0.88 | 9 samples (landed default) | 13 samples | change |
|---|---:|---:|---:|
| direct: samples + certification = LUs | 52 + 17 = 69 | 13 + 13 = 26 | -62 % |
| direct: survey wall, s | 101.3 (96.7 on the repeat) | 53.7 | -47 % |
| direct: first training residual | 1.28e-5 (refused) | 1.60e-8 | |
| reflected: LUs | 9 + 17 + 5 floor = 31 | 13 + 10 = 23 | -26 % |
| reflected: survey wall, s | 55.9 | 44.1 | -21 % |
| both signs, s | 157.2 | 97.8 | -38 % |
| roots found, direct / reflected | 10 / 8 | 10 / 8 | max relative gap 6.0e-11, max abs Im gap 4.5e-10 |

N1 sphere with 13 samples: 13 + 12 = 25 LUs against 9 + 18 = 27, 49.8 s against 55.2 s, the same 11 roots
(gap 9.2e-11).

- Mechanism: the refusal is a marginal miss of a fixed bar by a model built on a sample count tuned on N1
  (`il_loewner_survey.md`: training gaps 4.5e-6 and 5.6e-6 at axis 0.88 and 0.80, already within a factor 2 of
  the bar). The data needed to decide are in hand; the route discards them.
- Proposal: on a first-pass residual above the bar, add the 8 interleaving Chebyshev-Lobatto points (the 9-point
  set is nested in the 17-point set) and refit; return the band to native windows only if the 17-point fit is
  refused too. [P] direct band 17 + about 13 = 30 LUs against 69. A fixed default of 13 is the cheaper variant
  measured above; the record `il_loewner_survey.md` already warns that no sample count is a certificate, so the
  refinement rule is the one to build.
- Correctness: unchanged. Every root is still certified by true evaluations; the guard fit and the incomplete-window
  rule are untouched.
- Im(omega): unchanged in kind; with 13 samples more roots are accepted on their first call, which makes
  proposal 5 matter more.
- Existing body: `hermite_band` (`qnm_mode_mod.f90:1145`) already appends training samples per window (:1241-1250);
  the refusal branch at `survey_qnm_band` :1774-1781. No new function.
- Validation test: MPA1 axis 0.88, both signs: 10 and 8 roots within 1e-10 of the present ones, direct band at
  most 32 LUs. Wrong variant that must fail safely: start from 5 samples; the survey must refine or fall back and
  still return 10 and 8 roots (the withheld-proposal test G5 of `il_loewner_survey.md` stays as it is).
- Falsifier: a root lost or gained with more samples. Checked for 13 samples on two backgrounds: none.
  Not checked: the nested 17-point rule itself, SLy_SRq, other axis ratios.

### 2.3 Proposal 3 — the second certification call computes a known number

Observation [C]: in the Hermite route a first-pass certification call already returns S, S' and S''
(`train_hermite`, `qnm_mode_mod.f90:693-696`). `certify` (:1059) takes its step from a finite difference of the
model (:1081-1090), moves by 1.4e-10 .. 8.8e-9 relative (N1; up to 2.5e-6 for the MPA1 root beside the band) and
factorises again at the new point (:1076).

Measured [M] (`taylor_n1_sphere.log`, `taylor_mpa1_axis088.log`): reference roots by exact-slope Newton to
stagnation; then one evaluation at omega_1 = omega_ref (1 + d (0.8 + 0.6 i)) and the Taylor pencil at omega_ref
against the true pencil there (relative Frobenius), and the root of the Taylor pencil against omega_ref (absolute).

| offset d | N1, 11 roots: T2 gap | T1 gap | T2 root: Re, Im | MPA1 0.88, 6 roots: T2 gap | T1 gap | T2 root: Re, Im |
|---:|---:|---:|---|---:|---:|---|
| 1e-9 | 2.6e-13 | 2.6e-13 | 8.7e-14, 8.3e-15 | 1.3e-13 | 1.3e-13 | 8.3e-14, 2.9e-14 |
| 1e-8 | 2.2e-13 | 2.2e-13 | 5.6e-14, 5.6e-15 | 1.7e-13 | 1.7e-13 | 1.0e-13, 9.9e-14 |
| 1e-7 | 2.7e-13 | 2.7e-13 | 1.1e-14, 1.4e-14 | 1.3e-13 | 7.5e-13 | 8.6e-14, 4.6e-14 |
| 1e-6 | 2.9e-13 | 2.0e-12 | 3.1e-14, 5.4e-15 | 1.4e-13 | 7.5e-11 | 7.7e-14, 4.4e-14 |
| 1e-4 | 3.8e-12 | 2.1e-8 | 1.9e-12, 5.2e-12 | 1.0e-9 | 7.5e-7 | 3.9e-12, 5.8e-12 |

- The 1e-13 level is the reproducibility of S itself at omega near 10 (the gap does not fall with d); below
  omega = 9 the second-order gap is 1.5e-15 .. 1.3e-14.
- Weakly damped l = 4 roots, N1: f (2.486049, Im 8.853e-8) and p1 (4.857381, Im 3.592e-7): second-order root
  within 5.9e-15 and 2.4e-15 in Im for d <= 1e-6, i.e. 7e-8 and 7e-9 of Im.
- Root beside the band, MPA1 m = -2: native -1.96423 + 5.40e-3 i, 0.009 above the clearance edge 1.95496 and
  0.024 above the pole hull 1.94005: second order 2.3e-15 .. 5.1e-15 for d <= 1e-6; first order 7.5e-13 at 1e-7
  and 7.5e-11 at 1e-6. First order is the wrong variant, and it fails the 1e-11 bar there.
- Prediction registered at acceptance: gap <= 1e-12 at the production offsets. Held. Falsifier (gap > 1e-11, Re
  and Im separately): not triggered for d <= 1e-6 at second order.

Proposal. When a certification evaluation at omega_1 returns a step with |step| <= 1e-6 |omega| and
|step| <= 1e-3 of the distance to the nearest node pole (`pole_distance`, `potential_qnm_mod.f90:487-501`), apply
the acceptance test of `certify` to T2(omega) = S + dl S' + dl^2 S''/2 instead of a new evaluation, and return the
root of T2. Outside those limits, evaluate as now.

- Guarantee kept: every retained root has a true metric LU within 1e-6 |omega| of it, with that LU's status,
  admission margin and condition estimate; the accepted step estimate is <= 1e-10 on a pencil that differs from
  the true one by the measured Taylor remainder (<= 3e-13 here, against the 1e-9 pencil bar of the phase gates).
- Guarantee given up: the second, independent factorisation. A silently wrong LU at omega_1 would no longer be
  contradicted by a second one. The band residual of that LU (`skip_residual`) is the cheap substitute: 0.064 s.
- Changed fact against "exact-slope certification saves no call" (HANDOFF 2026-11-21, `il_phase3b.md`): that
  census kept the rule "accept only at an evaluated point"; S'' did not exist then; here the rule itself changes
  and the measure is the pencil. Against "frozen-LU certification reuse": no refinement and no stale factor is
  used, so the stalled row-scaled residual of that ruling does not enter.
- Saving [P from measured counts]: N1 sphere, 7 of 27 LUs with their condition estimates, 13.4 of 55.2 s (24 %).
  MPA1 0.88 with 9 samples: 7 of 69 direct, at least 8 of 31 reflected. With 13 samples (proposal 2) only 3 and 2
  second calls remain, so the two proposals overlap: with both, N1 needs 9 + 11 = 20 LUs (27 now), or 13 + 11 = 24
  with 13 samples.
- Seeded roots, same mechanism: `final_evaluation` (:2142) factorises at a point 1.6e-14 from the last Newton
  iterate. Diagnostics from the retained factor of that iterate would save one of four LUs, [P] about 20 % of the
  solver wall. Needs the evaluation to keep its factor and solutions; not designed here.
- Im(omega): improves on one-call roots (proposal 5), unchanged otherwise.
- Existing bodies: `certify` (`qnm_mode_mod.f90:1059`), `evaluate_hermite_pencil` (:983) for a matrix-valued
  model, `smallest_qnm_eigenvalue` with left vector (:238). The Taylor pencil is a three-term sum; the root on it
  is `newton_qnm_root` (:377). No new numerical body.
- Validation test: N1 sphere and MPA1 0.88 surveys: every root within 1e-12 relative (Re) and 1e-13 absolute
  (Im) of the present two-call root, LU count = samples + roots. Wrong variant that must fail: first order on
  the MPA1 m = -2 band (7.5e-11 at 1e-6).
