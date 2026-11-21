# IL potential QNM solver, pointwise evaluation — 2026-11-21

Base `d241d2e9a74726e039ebc04b2459a7ef9c6ebbf0`. Detached worktree, Release (CMake's `-O3 -march=native`), CI parameter panel and Accelerate BLAS/LAPACK.
One job at a time under `/tmp/GRASS-suite.lock.d`, build `-j 2`, runtime
`OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MallocLargeCache=0`.
Timings are loaded-host observations. The earlier 401x8 profile measured about 5.5 s/evaluation and 0.67 s/LU; 2.9 s/evaluation was the projection in [research part 2](il_algorithm_research_2.md#9-findings-ranked-by-measured-effect-on-a-401x8-root-or-survey).

## Reproduction

- Archived source from `git archive d241d2e | tar -x -C scratch/base_src`. Build each tree with
  `cmake -B build -DCMAKE_BUILD_TYPE=Release` then `cmake --build build -j 2`.
  Initial EOS copy MD5 `672a8a1fbbd060f0ac746c7d63fa1c2d`, equal in both trees.
- Disposable `scratch/il_bench.f90` starts from [il_bench.f90](il_algorithm_evidence/il_bench.f90).
  `dump` uses one prepared background per model and prints `Z16.16` words for frequency, mu and the complex pencil in column order.
  `profile` retains the original production wall markers and runs only those calls.
  Each driver links its tree's `libgrass_ci.a` and uses the CI modules and Release flags.
- First standalone base invocation exited 2 before evaluation
  (`sphere_mod.f90:217`, could not open `./Cont/checkTOV.dat`).
  EOS loading and spherical iterations had already printed. The runner now creates
  `Cont/` and `Res/` in the selected tree, as the CTest fixture does (`tests/CMakeLists.txt:167–169`).
- Seeded root instrument is a scratch copy of `test_potential_qnm.f90` with a
  `system_clock` span around `solve_potential_qnm`, a `Z16.16` dump of the real and
  imaginary root words, and the three statuses from `pole_proximity`.

## Reuse and callers

Routines added to production: zero. Search run:

```sh
rg -ni 'connection.change|metric.gradient|helicity.frame|metric.jets.from.units|outgoing.phase|skip.rcond|skip.residual|matmul\(drr|transpose\(dtt' src/qnm src/perturbation src/neutral src/tool
rg -ni '\bcall\s+(solve_block_system|qnm_node_block|evaluate_qnm_metric_rows|linearized_ricci|helicity_field_jets|field_jets)\b' src tests records/qnm/il_algorithm_evidence
```

Nearest bodies and callers below use base line numbers. Production call paths that opt in are shown in the step notes.

| Body | Base call sites |
|---|---|
| `solve_block_system`, `perturbation_grid_mod.f90:288` | `potential_qnm_mod.f90:241`, `displacement_qnm_mod.f90:707`, `test_qnm_block_sweep.f90:60`; research replica `il_bench_mod.f90:138,296,298,301,304,309,1015,1390,1400,1490` |
| `qnm_node_block`, `qnm_tensor_grid_mod.f90:165`, contains the calls to frame (:63) and phase transform (:135) | `potential_qnm_mod.f90:212,262`, `qnm_tensor_grid_mod.f90:343`, `qnm_mode_mod.f90:1596`, `test_qnm_tensor_grid.f90:551,565,568`; `il_bench_mod.f90:105,158,247,456,510,767,794,928` |
| `evaluate_qnm_metric_rows`, `qnm_metric_rows_mod.f90:20` | `potential_qnm_mod.f90:276`, `qnm_tensor_grid_mod.f90:200`, `qnm_mode_mod.f90:1600`, `test_qnm_pointwise.f90:67,140,149,153,170,343,344,360,363,368,369,403,407,434`; `il_bench_mod.f90:172,516,935` |
| `linearized_ricci`, `stationary_metric_mod.f90:469` | `stationary_metric_mod.f90:446`, `qnm_metric_rows_mod.f90:44`, `test_stationary_metric.f90:180`, `test_qnm_pointwise.f90:91,96` |
| `complete_jets`, `qnm_metric_rows_mod.f90:111` | `qnm_metric_rows_mod.f90:41,93` |
| `helicity_field_jets`, `qnm_mode_mod.f90:1519` | `potential_qnm_mod.f90:249`, `qnm_mode_mod.f90:1590`; `il_bench_mod.f90:145` |
| `field_jets`, `perturbation_grid_mod.f90:530` | `perturbation_grid_mod.f90:180`, `axisymmetric_neutral_mod.f90:172,647`, `stationary_f_mode_mod.f90:152,174,175,209,210,211,290,292,504,505,506`, `displacement_qnm_mod.f90:902,903,905,906`, `qnm_mode_mod.f90:1541,1543`, `potential_qnm_mod.f90:102` |
| `metric_jets_from_units`, `qnm_mode_mod.f90:1549` | `potential_qnm_mod.f90:275`, `qnm_mode_mod.f90:1599`; research replica uses the same operation |

## Changes

1. `potential_qnm_mod.f90:241` uses the existing `skip_rcond` and `skip_residual` flags
   according to the requested outputs. A search evaluation can now proceed when the condition
   estimate alone would have refused it. The final evaluation (`:383`) requests both and
   still refuses below `64*epsilon(1._wp)` (`perturbation_grid_mod.f90:397`), as in the m=0
   precedent `1457f5b`. Block factorization and finite solved-RHS checks still apply.
   - `potential_qnm_mod.f90:398,407` (Muller and sampled search), `test_potential_qnm.f90:209,676`,
     `test_qnm_sampled_roots.f90:174`, `il_bench.f90:92`, and `il_bench_mod.f90:1129`
     omit both diagnostics on a reached metric solve.
   - `test_potential_qnm.f90:255,340` keep the estimate and omit the residual.
     `:167` uses Cowling. `:265,267,272,278,283,853,856` return before the solve.

2. `potential_qnm_mod.f90:264–265` takes the unit-jet path at quadrature nodes.
   `qnm_tensor_grid_mod.f90:165–212` reuses the existing frame and outgoing phase
   transform and skips all 60 metric-row evaluations when only jets are requested.
   `displacement_matter_block` (`displacement_qnm_mod.f90:351–369`, precedent `5bfc755`)
   uses the frame directly. The IL quadrature also needs the phase transform.
3. `potential_qnm_mod.f90:212–213,279–280` requests only the gradient, both for the
   fluid-grid matter block and for quadrature trials. `qnm_metric_rows_mod.f90:45–83`
   skips the harmonic Hessian, Lorenz and reduced-row work. The shared connection
   variation in `stationary_metric_mod.f90:486–510` skips its derivative and Ricci
   contractions. Assembly still evaluates the vacuum rows once at each grid node
   (`qnm_tensor_grid_mod.f90:350`). A scratch pointwise check compared all 128
   gradient words between full and gradient-only paths on two geometries for
   m=0, 2, 3. Six comparisons passed, in a run that printed
   `qnm_pointwise: 34 passed, 0 failed`. The wrapper's first summary match omitted
   the leading whitespace. The existing run log supplied the result.
4. `potential_qnm_mod.f90:249–251,272–280` interpolates only jets 1–3. The sums in
   `metric_jets_from_units` keep their original order, with exact zeros in input slots
   4–6. The transformed slots 4–6 are set to finite zeros for the closure check
   (`potential_closure_mod.f90:133–136`). `qnm_mode_mod.f90:1519–1545` forwards the
   first-order request to both real and imaginary `field_jets` calls. The common
   routine (`perturbation_grid_mod.f90:530–546`) skips the three second-order
   products and zero-fills their slots. Root classification (`qnm_mode_mod.f90:1591`)
   still requests all six.

## G1 · Pencil and mu

N=1 K=100, e_c=2.0e15 g/cm³, `tests/qnm/potential_qnm_rotating.nml`, SDIV=401,
n_mu=8, j_max=8, k_max=1, nt=18. For each seed the four points are omega_0,
omega_0*(1.01+0.002i), 0.97*omega_0, omega_0*(1.05−0.01i).
For each model, the driver runs
`il_bench tests/qnm/potential_qnm_rotating.nml dump 401 8 8 1 Re Im axis m`,
requires four point labels and 1296 complex entries, and keeps only `^ILB_HEX_`.
`bash scratch/compare.sh base stepN` compares the three dumps using `cmp`.

| Model | m | omega_0 | Step 1 | Step 2 | Step 3 | Step 4 |
|---|---:|---|---|---|---|---|
| Nonrotating | +2 | 1.6615 + 8.2e-4 i | 4/4 | 4/4 | 4/4 | 4/4 |
| Axis 0.84 | +2 | 0.5158 + 1e-6 i | 4/4 | 4/4 | 4/4 | 4/4 |
| Axis 0.88 | −2 | 2.289 + 6.06e-3 i | 4/4 | 4/4 | 4/4 | 4/4 |

All 12 comparisons at each step were byte-identical for both S and mu. Each
model's dump is 57364 bytes. Step 3's maximum relative Frobenius gap was 0.
Base SHA-256 in table order:

```text
c30781dc202046dfd4784f7946b092f9772dd29f5ec0adcd67195a6dabe8f11a
a59609d949bbae06b5d9629fdef5ed53f8e008c923d36191f7719ddedbb2a797
f0edca7d44712024015ff956045e4370905629cddc4ac99fa25cf7dea7e97fd6
```

## G2 · Selected CTest rows and sentinels

```sh
ctest --test-dir build -V -j 1 -R '^test_(potential_qnm(_rotating)?|qnm_(tensor_grid|pointwise|block_sweep)|static_tide|displacement_qnm)$'
```

For comparisons, take the test program's stdout between `Output:` and
`<end of output>` in CTest's `Testing/Temporary/LastTest.log`, dropping the
delimiter and lines matching `^(PQNM_COST|DQNM_COST|STATIC_CPU_SECONDS) `.
Compare the result with `cmp`.

| CTest row | Final assertions passed | Stdout against base |
|---|---:|---|
| `test_potential_qnm` | 12 | `cmp` exit 0, 70 lines |
| `test_potential_qnm_rotating` | 25 | `cmp` exit 0, 28 lines |
| `test_qnm_tensor_grid` | 86 | CTest pass |
| `test_qnm_pointwise` | 183 | CTest pass |
| `test_qnm_block_sweep` | 25 | CTest pass |
| `test_static_tide` | 26 | `cmp` exit 0, 49 lines |
| `test_displacement_qnm` | 26 | `cmp` exit 0, 76 lines |

Both CTest commands reported 9/9 including the two fixtures. Suite walls were
100.73 s base and 84.09 s final. Both EOS copies still had the initial MD5.

## G3 · Wall

Loaded host, serial base then final for each model. The driver command was
`il_bench tests/qnm/potential_qnm_rotating.nml profile 401 8 8 1 Re Im axis m 3`
at the two omega_0 in the G1 table (nonrotating and axis 0.84).
The paired root command was
`test_potential_qnm tests/qnm/potential_qnm_rotating.nml root 401 8 8 1.6615 8.2e-4`
using the scratch instrument. The root-only clock includes the solver's
final evaluation and classification. The process wall includes the three
pole probes and equilibrium setup.

| Measurement | Base wall (s) | Final wall (s) |
|---|---|---|
| Nonrotating m=+2, three `ILB_PROD` evaluations | 5.587, 5.578, 5.556 | 3.139, 3.140, 3.147 |
| Axis 0.84 m=+2, three `ILB_PROD` evaluations | 5.504, 5.929, 5.984 | 2.964, 2.995, 2.976 |
| Nonrotating seeded root, solver including classification | 33.970071 | 19.726776 |
| Same root executable, process wall | 50.80 | 30.20 |

Both roots converged in 2 reported iterations, status 0. Root words were
`3FFA95832E57F3B2 3F4ADF90AF5871EB` in both builds
(1.6615020571037 + 8.2010807699678e-4 i).
After removing only the two timing markers (`PQNM_COST`, `PQNM_ROOT_WALL`),
the seeded root's `PQNM_` lines matched with `cmp`.

## G4 · Refusals and condition estimates

The `refusals` and `rotating_ci` lines came from the G2 rows. The pole probes
came from the G3 root invocation. Each entry below is identical on base and final.

| Case | Status | Printed rcond |
|---|---|---|
| Zero lambda, nonrotating and rotating | 6 in both cases | — |
| Nonfinite omega and nonfinite start | 1 in both cases | — |
| Nonrotating harness inertial-window refusal | 6 | — |
| Phase transition and scalar–tensor theory | 1 in both cases | — |
| Rotating `rotating_ci` excluded-band frequency | 6 | — |
| Nonrotating and rotating CI final evaluations | 0 in both cases | `2.931E-06`, `2.988E-06` |
| Seeded root final evaluation | 0 | `5.819E-07` |
| `pole_proximity` at root times 0.999, 1, 1.001 | 0, 0, 0 | `5.820E-07`, `5.819E-07`, `5.818E-07` |

## Resources and scope

Peaks from `/usr/bin/time -l` in bytes. For a row with multiple inputs the
largest observed value is shown.

| Job | Base peak RSS | Final peak RSS |
|---|---:|---:|
| Release CMake configure | 67862528 | 67665920 |
| Release build, `-j 2` | 315883520 | 320602112 |
| G1 dump, 401x8, three models | 703037440 | 458489856 |
| G2 CTest, serial | 1428127744 | 1428160512 |
| G3 profile, both models | 703102976 | 458375168 |
| G3/G4 seeded root process | 703021056 | 697466880 |

The step-1/2/3 builds peaked at 315916288, 320651264 and 320749568 bytes.
Their G1 dumps peaked at 458522624, 458440704 and 458440704 bytes. The step-3
standalone gradient check took 0.08 s and peaked at 6537216 bytes. Swap sampled
1394.44 MiB used before dispatch and after the timing pairs. The 10 GiB and
three-hour stops were never reached.

Scope excludes precomputed interpolation weights, banded derivative products,
coefficient form, rearranged sums, and changes to the m=0 closure. Cowling
continues to bypass the metric work. The incoming-phase flag still passes
through the shared phase transform. The full suite is for dispatcher harvest.
