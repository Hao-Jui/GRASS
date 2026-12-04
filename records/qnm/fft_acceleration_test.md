# Registered 401 weak test projection

Base `fe31939fbf3e72e4dcb1acaba717289c768bef90`. Scratch worktree only.

1. Stage the registered warm displacement donor, EOS, panel and driver. Reuse the existing trial family and whitening in the trial slot. Route the reduced test view through the existing charge, lapse and stencil owners while retaining native Cowling and source assembly.
2. Observe the first physical order-two training key with one factor and its solved jets. Compare raw and whitened tests, each ray, the complete weak return, the three pencil orders and the one-column action. Apply the registered absolute-sum and Frobenius bars and the lapse-slope adverse control. Report fitted rows without an entrywise stop. Preserve the first failing primary site if a bar is missed.
3. A passing identity allows one A/B pair and, only above the performance and catalogue bars, one B/A pair. Two qualifying displacement pairs allow the corresponding IL work at 401.

Each process has a 5.5 GiB peak estimate. Collect swap and memory pressure before launch, use one BLAS thread, and stop at any swapout, 10 GiB RSS or the 4 h wall limit. The dispatcher reported 9/9 Wolfram passes in `HANDOFF.md`.

## D401 inputs and commands

SLy_HP, `chi=.100`, trials `(12,2)`, 401 × 16. The hashes below were verified against the staged files before the identity run.

| File | MD5 |
|---|---|
| Original warm donor `Res/res.rst` | `cfbffa2e986105adc9214259a5a683fc` |
| Archived rows-only EOS `eos/SLy_HP.dat` | `ca03260a9b88f700e2cef9a919b69256` |
| Archived `para_panel.f90` | `f5f4daa0a2a4d041726db809cb61afdb` |
| Original `survey_time_timed.f90` | `a4948d143d94cf2507ce155cfb315dfb` |
| Scratch `survey_time` executable | `380932a9e6078c376af865413735a7ee` |
| Warm-shoot output restart | `c8ee4319143cabb3887925813954373d` |

From `/Users/horay/ptmp/GRASS.wt/fft_qnm`, the input staging and build commands were:

```sh
mkdir -p build/fft_qnm_inputs
cp /private/tmp/grass-survey-counts.WVJpUx/source/src/para_panel.f90 build/fft_qnm_inputs/para_panel.f90
cp /private/tmp/grass-survey-counts.WVJpUx/baseline/eos/SLy_HP.dat build/fft_qnm_inputs/SLy_HP.dat
cp /private/tmp/claude-501/-Users-horay-ptmp-GRASS/a68909b8-7087-4509-85a8-ff66bbbc2839/scratchpad/slyhp_fmode/gamma158/rotation/Res/res.rst build/fft_qnm_inputs/donor.rst
cp /private/tmp/grass-moment-reuse.dMdUrT/reference/survey_time_timed.f90 build/fft_qnm_inputs/survey_time_timed.f90
md5 build/fft_qnm_inputs/*
cmake --preset release -DGRASS_PARAMETER_PANEL="$PWD/build/fft_qnm_inputs/para_panel.f90"
/usr/sbin/sysctl vm.swapusage
/usr/bin/memory_pressure -Q
uptime
/usr/bin/time -l cmake --build build -j 4 > build/fft_qnm_inputs/build.log 2>&1
/bin/zsh -f records/qnm/fft_acceleration_d401.zsh link
/bin/zsh -f records/qnm/fft_acceleration_d401.zsh identity
```

The launcher staged fresh inputs and ran this command in `build/fft_qnm_identity`:

```sh
OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 /usr/bin/time -l /Users/horay/ptmp/GRASS.wt/fft_qnm/build/fft_qnm_inputs/survey_time SLy_HP 0.100 1.0 2.0 401 2
```

Release build used GNU Fortran 15.2.0, Accelerate BLAS/LAPACK and FFTW 3.3.10. Build exit 0, 51.35 s wall, 178.35 s user+system, 579,125,248 B maximum RSS as reported by `time`. Identity used 11.23 s wall, 10.55 s user + 0.47 s system, and 3,497,541,632 B (3.257 GiB) maximum RSS. Load at launch 6.71/7.85/8.01, memory free 61% → 57%, swap used 207.62 MiB throughout, and swapouts 890283 → 890283. The full `command`, `input.md5`, `log`, `time`, `resources`, `exit` and `output.md5` are in `build/fft_qnm_identity`.

## Initial observation superseded by dispatcher ruling

```text
D401_KEY   1.15365359396628513E+001 -0.00000000000000000E+000  0.00000000000000000E+000  1.15365359396628513E+001   64003      16     820      67
 D401_FIRST_TEST_FAILURE           1           1           1           4          40   7.2142466856382691E-006   7.2142466856653191E-006   1.4428493371303587E-005
ERROR STOP D401 test identity
```

The native evaluator reached the first order-two training key at `omega=11.5365359396628513` and `lambda=i*omega`, with 64,003 metric unknowns, 820 fitted slots per ray, 67 selected trials and 43 reduced test coordinates. The observer stopped on ray 1, fitted slot 1, raw component 4 (`d_theta xi^theta`), column 40 (ordinary polar family, `k=1,j=0`). At this entry the recorded basis scale `abs(native) + abs(V) abs(E_raw)` is `1.4428493371303587e-5`. Raw real gap `2.704999717056608e-17`, allowed `1.4428493371303586e-17`, ratio `1.8747624214434642`, scalar relative difference `3.749524842893957e-12`. The values are real. This is the largest scaled gap at the first inspected raw site and carries no claim about later sites. Source `displacement_qnm_mod.f90:1423–1438`.

The native component is constructed with the positive power of the radius. The corresponding packed row uses the shifted Chebyshev difference at `displacement_qnm_mod.f90:368–371`. Near-origin subtraction and rounding in the DCT-I coefficient are possible contributors. The single registered run did not distinguish them. The basis-level scale above uses the completed point rows. The pre-cancellation physical-return scale remained unmeasured. Fortran printed IEEE invalid, divide-by-zero, overflow and underflow flags on the deliberate exit. Their source is unverified.

The dispatcher withdrew this verdict. The finished-row scale omitted the absolute terms in `T_i(z)-(-1)^i`. The original raw gap and exit remain observations, with no registered identity verdict.

## Step 1 registered rerun

The physical basis, arm selection, inputs and worktree base were held fixed. Three existing scratch routines remain. The additional code in this turn is for the rerun observer and its absolute-sum inputs. The observer carries `abs(T_i)+1` through the two packed polar channels and uses separate derivative products for the radial-slope channel. The native and lifted bounds include absolute charge products, whitening, interpolation, phase, lapse, Leibniz, Gram and D0 terms. The action applies the same solved columns and their jets to the registered deterministic coefficients with single-output GEMMs. Only the factored helicity-1, order-zero lapse-slope term is disabled for the adverse control.

```sh
/usr/bin/time -l cmake --build build -j 4 > build/fft_qnm_inputs/build-ruling.log 2>&1
/bin/zsh -f records/qnm/fft_acceleration_d401.zsh link
/bin/zsh -f records/qnm/fft_acceleration_d401.zsh identity2
# From build/fft_qnm_identity2, the staged command was
OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 /usr/bin/time -l /Users/horay/ptmp/GRASS.wt/fft_qnm/build/fft_qnm_inputs/survey_time SLy_HP 0.100 1.0 2.0 401 2
```

The one rebuild reached 100% in 15.56 s wall and 37.29 s CPU. The timing wrapper returned 1 on its sandboxed `kern.clockrate` read after the build completed. The relink succeeded and the binary MD5 was `73d8ccc0dd6beab27d107e6d5359c7a1`. The executable used the original staged donor, EOS, panel and driver MD5s above and produced warm restart `c8ee4319143cabb3887925813954373d`. Identity exit 0, wall 12.44 s, 12.04 s user + 0.27 s system, 4,247,781,376 B (3.956 GiB) peak RSS. Launch load 3.58/4.63/5.82, free memory 64% → 65%, swap used 207.62 MiB and swapouts 890283 → 890283. Raw evidence is in `build/fft_qnm_identity2`; macOS IEEE flags on exit were again unlocalised.

At the same first key, all 16 × 820 × 4 × 67 raw and whitened entries were profiled. Ordinary relative gap divides by the larger finished entry magnitude. Primitive relative gap divides by the absolute sum including the Chebyshev difference terms and the absolute whitening coefficients. Site order is ray, slot, component, trial.

| Test row and denominator | Slots 1–9 | Slots 10–99 | Slots 100–820 | Worst site |
|---|---:|---:|---:|---|
| Raw, finished-entry magnitude | 1.744e-4 | 1.267e-9 | 1.460e-9 | 10, 1, 1, 27 |
| Raw, primitive sum | 3.141e-15 | 3.504e-15 | 4.338e-15 | 2, 800, 2, 63 |
| Whitened, finished-entry magnitude | 1.056e-9 | 2.554e-9 | 4.554e-8 | 6, 727, 2, 65 |
| Whitened, primitive sum | 2.207e-15 | 2.435e-15 | 2.562e-15 | 2, 800, 2, 57 |

The raw slot-1 maximum is a `2.929e-20` gap between two entries near `-1.679e-16`, with primitive scale `1.964e-4`. The whitened maximum at slot 727 is a `1.948e-13` gap on primitive scale `9.825e3`. At the finished-row maxima, the primitive-scaled gaps are `1.491e-16` and `1.983e-17`, respectively. The raw maximum drops more than five orders of magnitude past the first decade. The far-out whitened spike also disappears against the primitive scale. These profiles support cancellation and rounding and give no evidence of a packing error. No packing correction was made.

The shared centre has four active stencil visits on every ray. Last nonzero-weight fitted slots span 792–820. The native and factored contractions both retain all ten helicities. Each Re/Im allowance was `1e-12*B + 16*tiny`. Entries passed the finite/zero-scale checks and each relative Frobenius gap stayed below `1e-11`. The table takes each maximum independently over the relevant orders and, for per-ray results, rays.

| Comparison | Max Re/allowance | Max Im/allowance | Max absolute Re gap | Max absolute Im gap | Max relative Frobenius |
|---|---:|---:|---:|---:|---:|
| 16 per-ray metric returns | 1.873e-4 | 2.678e-4 | 5.746e-12 | 7.388e-12 | 7.145e-13 |
| Summed metric return | 2.847e-5 | 2.093e-5 | 6.631e-12 | 9.979e-12 | 3.221e-13 |
| S, S′, S″ | 7.968e-5 | 2.035e-4 | 6.629e-12 | 9.981e-12 | 2.835e-13 |
| One-column pencil action | 6.947e-7 | 6.947e-7 | 1.808e-12 | 2.649e-12 | 1.714e-13 |

Worst scaled component was Im on ray 7, order 0. Worst Frobenius was ray 5, order 0. The complete per-ray and per-order records are the 57 `D401_GAP` lines. The adverse control failed as required, with max Re/Im gap ratios `3.156e8 / 9.244e8` and maximum raw complex gap `7.8993`. `D401_IDENTITY_PASS` appeared once. This authorizes the registered native-then-factored survey pair.

## Step 2 D401 survey pair

One warm shoot followed by A (native) then B (factored) against the same background in one process. Both arms used the same link, library and one-thread settings. The launcher recorded `sysctl vm.swapusage`, `memory_pressure -Q`, load and swapout counts before launch. The in-process arm marker delimits each wall/CPU clock and the watchdog supplies sampled RSS per arm, while `time -l` supplies exact process peak RSS.

```sh
/bin/zsh -f records/qnm/fft_acceleration_d401.zsh link "$PWD/build/fft_qnm_inputs/survey_pair"
/bin/zsh -f records/qnm/fft_acceleration_d401.zsh AB
/usr/bin/ruby build/fft_qnm_inputs/compare_pair.rb build/fft_qnm_AB > build/fft_qnm_AB/comparison
# From build/fft_qnm_AB, the staged command was
OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 /usr/bin/time -l /Users/horay/ptmp/GRASS.wt/fft_qnm/build/fft_qnm_inputs/survey_pair SLy_HP 0.100 1.0 2.0 401 13
```

Pair binary MD5 `a5bb2840a711692371d5a430c1487779`. Donor, EOS, panel and archived driver matched the input MD5s above. The output restart matched `c8ee4319143cabb3887925813954373d`. The survey process exited 0. The separate catalogue comparator exited 1.

| Arm | Survey wall (s) | Survey CPU (s) | Peak sampled RSS (GiB) | Load at arm start |
|---|---:|---:|---:|---|
| A | 89.190559 | 89.021330 | 3.799 | 4.12 / 4.37 / 5.55 |
| B | 85.777296 | 85.599376 | 3.986 | 6.14 / 4.86 / 5.61 |

**B/A wall = 0.961731, a 3.8269% saving.** Whole process wall 176.24 s, CPU 175.73 s (174.59 user + 1.14 system), peak RSS 4,280,451,072 B (3.987 GiB). Preflight load 3.87/4.33/5.54, free memory 65% → 63%, swap used 207.62 MiB throughout and swapouts 890283 → 890283.

| Touched phase, CPU seconds | A | B |
|---|---:|---:|
| Projection setup | 2.255 | 2.268 |
| Test-row packing | 0.000 | 0.028551 |
| Value stencil scatter | 3.889 | 2.387 |
| Derivative maps and scatter | 6.006 | 3.789 |
| Reduced contractions | — | 1.029 |
| Ray lift | — | 0.027591 |
| Reduced guard | — | 0.000170 |
| TT evaluator and readout | 11.913 | 10.398 |

Native contractions were not isolated by the reduced-path contraction clock. Both arms recorded 28 survey factors, 5 fresh TT factors, 16 jet-marked and 19 condition-checked factorizations in the observer categories, which overlap. No reduced fallback. Contraction counts by order 0/1/2 were 47/70/90 native and 752/1120/1440 reduced. Lift counts were 0/0/0 and 752/560/480. Arms ran inside one process, so the second arm's module counters and phase times were computed by subtracting the first arm's values. Survey factor totals are per arm directly.

Both arms completed with status 0, (12,2), 19 modes, zero incomplete/fallback windows, identical ordered pole/equator node labels, final certification status and Taylor flags, and matching recorded floor decisions. The nonzero pole Im signs and TT availability agreed. All accepted certificates had the same correction-admissibility result. Per-root truncation estimates are disabled in this production survey call (`displacement_qnm_mod.f90:194–197`, `qnm_mode_mod.f90:2006–2009`).

| Worst gap | Mode (pole, equator) | Gap | Bar or comparison |
|---|---|---:|---|
| Re absolute | 18 (4,4) | 2.8244e-13 | 1e-12, pass |
| Re component relative to allowance | 2 (5,7) | 2.6343e-13 | 2e-13, **fail** |
| Im absolute | 18 (4,4) | 2.7452e-13 | 1e-12, pass |
| Im relative | 1 (7,6) | 7.5938e-5 | 1e-6, **fail** |
| TT relative | 1 (7,6) | 2.5801e-8 | 3e-8, pass |

Mode 1 Im changed from `1.1408457026141232e-10` to `1.1407590690088446e-10`. Mode 2 Re changed from `0.24418267198409907` to `0.24418267198436250`. Modes 2 (5,7), 3 (7,8) and 13 (2,2) also failed Im relative, with `4.9964e-6`, `2.5979e-6` and `1.4286e-6` respectively. The largest certificate key movement was `5.668e-11` (mode 5, 12,14), largest relative rcond change `4.615e-11` (mode 5), and largest correction-estimate gap `1.394e-12` (mode 2). Full native and factored mode and certificate lines, input/output hashes, commands, RSS samples, preflight and timing are in `build/fft_qnm_AB`.

**D401 closed by the catalogue bars. I401 closed by the displacement prerequisite.** The first wall improvement cleared 3% and is a single-pair result. A reverse pair, the IL identity and timings, the 801 run and profiling runs were ineligible. The IL paper estimate remains 2.98%.

Unexercised small controls: standalone endpoint derivative, interior Lobatto crossing, zero/repeated/padded-site fixtures, scalar trial, near-zero signed-sum fixture, zero TT vector, nonfinite omitted column, tied selection, invalid weights/dimensions, NaN/Inf, vanishing derivative and failed basis admission. The integrated D401 comparison covered the upper Chebyshev endpoint, shared centre and cut-adjacent stencil visits. No new fixtures were built. The catalogue stop precluded further existing-test calls. IL pole-clearance/refusal, reflection and nesting were also unexercised.

## Scratch additions

The Fortran diff against `fe31939` is +742/−64 lines, +678 net, across two files. The initial scratch arm had +608 net lines. The dispatcher-authorized row and primary-check instrumentation adds 70 net observer/support lines, with the same three routines:

- `ray_chebyshev_rows` in `trial_functions_mod.f90:253`. Nearest bodies are Clenshaw value and derivative at `cheb_mod.f90:180,198`. The scratch body supplies every basis value and derivative at each fitted radius together.
- `displacement_weak_return` in `displacement_qnm_mod.f90:1345`. Nearest body is the native full-map GEMM block at base `displacement_qnm_mod.f90:1312–1342`. The scratch routine calls the existing stencil and derivative owners, multiplying solved columns in one ray before applying its lift.
- `observe_displacement_weak_return` in `displacement_qnm_mod.f90:1425`. Nearest body is the native TT action comparison in `tests/qnm/test_m0_rotating_qnm.f90:263–319`. The first-key observer reuses the assembled factor and solved jets at both widths.

Reuse search: `rg -n 'shifted_jacobi_sequence|radial_family|cheb_coeffs_dct1|cheb_diff_coeffs|barycentric_diff_matrices|displacement_projection_matrix|add_potential_weak_projection' src tests`. A separate search for an existing Chebyshev transpose or ray factorization covered GRASS `src` and `records/qnm` and the Formosa and OscillationTub source directories. The closest ray design was `records/qnm/qnm_perf_stage3_astra.md:206`.
