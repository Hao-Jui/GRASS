# m=0 QNM survey speed, step 1

2026-11-20. Base `3f4fe5500b487e0ce5b8af2c04e9f42ed9eab03d`. Both 401×8
surveys use an N=1, K=100 EOS (MD5 `672a8a1fbbd060f0ac746c7d63fa1c2d`),
central density 2.0 × 10¹⁵ g/cm³, [0.3, 11.6], the landed defaults
and 21 background angular points. The rotating background has axis ratio 0.80.
The timing comparison uses the pinned base tree and the same survey inputs.

- **S1.** `qnm_mode_mod.f90:431,481,730,959` distinguishes sampling from
  certification and tracks whether each cached pencil passed the condition check.
  `quasiradial/displacement_qnm_mod.f90:913–951,443` forwards the switch to
  `perturbation/perturbation_grid_mod.f90:288–401`. Sampling returns `rcond=-1`
  for an unestimated condition and still refuses singular LU and non-finite
  solutions. Certification requires a condition-checked pencil and retains the
  64 ε gate. Seeded, classification and potential callers retain
  their diagnostic defaults.
- **S2.** `qnm_mode_mod.f90:828–868,930–979` prepares the candidates, visits
  each real stencil point across admitted sets, then retains the selected trial.
  `quasiradial/displacement_qnm_mod.f90:56–83,217–236,836–953` keeps the
  guarded coefficient blocks and one stencil-frequency factor in the survey
  state. Each set keeps its own RHS, projection and scalar floor fit. Search
  and ray evaluations use their own factors. `perturbation_grid_mod.f90:328–408`
  reuses the existing block factorisation and inverse.
- **S3.** `quasiradial/displacement_qnm_mod.f90:944–951` skips the survey-only
  residual. `perturbation_grid_mod.f90:314,362–428` gates the unfactored block
  copies, RHS norm and residual products. The solve and finite checks still run.

The reuse search was `rg -n 'block_tridiagonal|block_inverse|quadratic_block|solve_block_system|survey_(trial|floor|pencil)' src tests`.
The existing guarded coefficient fit (`qnm_tensor_grid_mod.f90:446`), block
LU and inverse (`perturbation_grid_mod.f90:435,475`) and the displacement
projection (`displacement_qnm_mod.f90:466`) cover the production operations.
New routines are limited to the test callbacks `prepare_probe` and `evaluate_probe`
(`tests/qnm/test_qnm_band_survey.f90:173,189`). The nearest scalar-pencil
fixture (`tests/qnm/test_qnm_sampled_roots.f90:139`) has no condition-checked
block solve. The new callbacks use the production solver on a 2×2 diagonal block.

## B1 · Printed identity and work counts

Each comparison diffs the full-precision ledger, four floors and every
certified root with its estimate, tolerance and node counts. Both models returned
status 0 and zero incomplete windows. The baseline and S1 factor counts come
from one fresh factor per evaluation. The final counts are measured at the solve.
S1 alone matched all eight spherical lines. The final tree matched all eight
spherical and all 34 rotating lines.

```text
sphere  SHA-256 b22c88e79b45d8ab740bd77a1a674e3d336e25db8cc59489da93b0c9200fbbf7
axis    SHA-256 b7a9a86c69bd3bcf34c981a90c1b4e036af9233f4e3346faa439b9fd5b2797dd
```

| Model | Selected set | Roots | Floor / search evaluations | Base floor / search factors | Final floor / search factors |
|---|---|---:|---:|---:|---:|
| Sphere | (8,0) | 6 | 40 / 152 | 40 / 152 | 20 / 152 |
| Axis 0.80 | (5,2) | 32 | 60 / 201 | 60 / 201 | 20 / 201 |

```text
sphere 7.00942123769384616E-13 1.67955131128446009E-14 2.13599126246997587E-14 1.89682894256392469E-14
axis   4.39837936152809542E-13 1.09521933895389435E-14 4.74333571903638586E-12 3.62763845206008119E-12
```

## B2 · Refusals

`test_qnm_band_survey.f90:144–168` puts a scalar root on an unchecked sample
node. The certificate must evaluate it with the condition gate enabled. A
separate execution places a singular block at a sampling node and checks the
failure, factor count and `rcond=-1` sentinel.

```text
SURVEY_CONDITION certificate status and rcond   4   4.4408920985006183E-16
SURVEY_CONDITION singular sample status, LU count and rcond   4  1  -1.0000000000000000E+00
```

Both returned `NEUTRAL_LINEAR_FAILURE` and zero roots. The certificate's
reciprocal condition estimate is below 64 ε = 1.4210854715202004 × 10⁻¹⁴.

## B3 · Targeted rows

```sh
rows='^test_(qnm_(pointwise|tensor_grid|block_sweep|sampled_roots|band_survey)|potential_qnm(_rotating)?|displacement_qnm|m0_rotating_qnm)$'
/bin/zsh ./locked.zsh ctest --test-dir ./final-build -j 1 -V --output-on-failure -R "$rows"
awk -f root-lines.awk log/final-rows.log > log/final.root-lines
diff -u log/base.root-lines log/final.root-lines
```

All nine requested rows and both CTest fixtures passed in 374.92 s.
No reference pins moved. All 35 printed root lines matched the base.
Root-line SHA-256 `cb8d8b344600b79978f8b74dce10911a2c8548ecd8fb0309c96da9c5051c0eed`.

## B4 · Wall, CPU and peak RSS

Release GNU Fortran 15.2.0, Accelerate, FFTW. Builds used two workers and runs used
one thread. Every build and run held `/tmp/GRASS-suite.lock.d` and used
`/usr/bin/time -l`. CPU is user plus system time. Preflight
`pgrep -fl 'ninja|gfortran|qnm_'` matched the dispatcher watch shell tag for
the sphere. At the axis 0.80 preflight it also matched a shell waiting for the
suite lock to configure its build. Neither preflight showed an active compiler,
Ninja, or other QNM solve.

| Stage | Model | Wall (s) | CPU (s) | Peak RSS (bytes) |
|---|---|---:|---:|---:|
| Base | Sphere | 253.25 | 252.77 | 3529981952 |
| S1 | Sphere | 185.85 | 185.43 | 3699736576 |
| S1–S3 | Sphere | 151.43 | 151.12 | 2346680320 |
| Base | Axis 0.80 | 427.32 | 426.67 | 3636936704 |
| S1–S3 | Axis 0.80 | 285.23 | 284.98 | 2197585920 |

Wall fell by 101.82 s (40.2%) on the sphere and 142.09 s (33.3%) at axis 0.80.
The sphere falls within the predicted 150–165 s. Axis 0.80 is 14.77 s below
the lower end of the 300–320 s prediction. Swap-outs stayed at 136736 across
both final jobs. The preflights reported 1426.44 MiB of existing swap and
`JetsamEvent-2026-11-20-141542.ips` as the latest Jetsam report.

The scratch driver uses `system_clock` at survey and callback boundaries. The
floor column includes evaluation of all admitted sets. Sampling and certification
columns count actual closure calls. Remaining survey time includes cache and
window logic. Kernel-level shares below are estimates from the prior profile.

| Model | Background (s) | Trial setup (s / calls) | Floor (s / calls) | Sampling (s / calls) | Certification (s / calls) | Other survey (s) |
|---|---:|---:|---:|---:|---:|---:|
| Sphere | 0.175 | 5.892 / 3 | 18.932 / 40 | 117.964 / 145 | 8.166 / 7 | 0.114 |
| Axis 0.80 | 0.212 | 6.033 / 4 | 44.584 / 60 | 177.242 / 165 | 50.167 / 36 | 6.976 |

## Remaining cost and next savings

- Using the old per-call LU timings with the final factor counts gives about
  98.3 s of LU on the sphere (65% of final wall) and 122.0 s at axis 0.80 (43%).
  Projection retains its previous workload, 20.4 s (13%) and 85.5 s (30%)
  at the old per-call rates. The condition estimator still runs at the 7 and
  36 certification calls, about 2.6 s and 12.5 s at the old rates.
  [Per-call profile](qnm_survey_profile.md#-measured-wall-split)
- Four workers have an ideal upper bound of 102.7 s (68%) and 166.4 s (58%)
  saved, taking three quarters of the measured floor and unchecked sampling
  times. The bound assumes full batches and no worker or bandwidth overhead.
  Reopen with funding for private workspaces and ordered cache updates if
  single-thread wall remains limiting. Concurrent wall and peak RSS are unmeasured.
- A degree-6 stop would conditionally remove up to 72 and 78 fine samples from
  the old call census. At the current unchecked mean, that is 58.6 s (39%)
  and 83.8 s (29%), overlapping the worker bound. Reopen only if the owner
  changes the digit-identity requirement, since matching and certification
  depend on the fit. [Evaluation census and ranked savings](qnm_survey_profile.md#-evaluation-census)

Evidence under `/private/tmp/grass-qnm-speed1.lvmyAw`. `run-surveys.zsh`
builds each scratch driver and times each model through `locked.zsh`.
`compare.zsh` extracts `F1_LEDGER`, `F1_FLOORS`, `F1_ROOT` and
`F1_INCOMPLETE` from the logs and uses `diff -u`.
