# SLy_HP fitted spectra, 2026-12-02

CLOSED on time. Native enumeration cost 15.330399 s. The measured regional route spent 40.921576 s on boundary counts alone, 25.591177 s slower than native and 28.591177 s below the required saving. Each call's count cost exceeds its own dense cost. Even an oracle selecting the cheaper measured path per call would always select dense and save 0 s, before any overhead. This verdict covers the measured cleared-numerator winding route.

## Capture

Worktree HEAD `3342b469663228e00ea2d87708b785b43f5c9590`. `git status --short` empty. `diff -qr src /private/tmp/grass-survey-counts.WVJpUx/source/src` empty and root CMake files byte-identical. The archived library uses the same Release flags and Accelerate as this run. Its unmodified source compared equal, including the panel. Only the scratch copy of qnm_mode_mod was instrumented.

Commands from this scratch directory

```sh
perl instrument.pl native_qnm_mode_mod.f90 > qnm_mode_mod.f90
/usr/bin/time -l /bin/zsh build.zsh
/bin/zsh /private/tmp/grass-fit-spectra.Nt1csK/capture.zsh
perl extract_border.pl native_qnm_mode_mod.f90 > border.inc
/bin/zsh regional-build.zsh
/bin/zsh run-locked.zsh "$PWD/counts.log" "$PWD/replay_counts"
/opt/homebrew/opt/ruby/bin/ruby read_capture.rb > native_summary.txt
```

The capture and replay used elevated telemetry access because the default sandbox denied `vm.swapusage` and `kern.clockrate`. The build produced the executable, although the sandboxed time utility returned 1 on its clock sysctl. Both measured processes exited 0. The capture command uses the existing warm-shoot driver with `SLy_HP 0.100 1.0 2.0 401`. The process used the suite PID lock and one Accelerate thread for the 401×16 m=0 survey. Lock release verified. The EOS input MD5 was `ca03260a9b88f700e2cef9a919b69256`, the donor `cfbffa2e986105adc9214259a5a683fc`. The post-shoot restart matched the archived run at `c8ee4319143cabb3887925813954373d`.

`SURVEY_SECONDS grid status trials counts       88.778   401    16     0    12     2    19     0`

The 19 printed mode node counts match the archived baseline. Maximum absolute differences per mode row are 1.4744e-13 in real frequency, 1.4439e-13 in imaginary frequency and 2.1357e-16 in TT width. Cause within the scratch build or arithmetic was not isolated. RSS peaks were 4,218,208,256 bytes for capture and 32,817,152 bytes for replay. Both runs recorded zero swap growth. Capture used 89.94 s wall and 89.66 s CPU. Count replay used 41.04 s wall and 40.86 s CPU.

| Call | (d,t,p,m) | Dense seconds | Shift LU and all-column solve incl. copies | zgeev incl. workspace query | Generalized fallback | Regional counts only |
|---|---|---:|---:|---:|---:|---:|
| Primary 1 | (1675,67,3,8) | 2.347074 | 0.352916 | 1.983557 | 0 | 7.827344 |
| Guard 1 | (1139,67,2,8) | 0.818941 | 0.120213 | 0.693892 | 0 | 3.863110 |
| Primary 2 | (2680,67,3,13) | 8.128445 | 1.137266 | 6.960345 | 0 | 18.611606 |
| Guard 2 | (2077,67,2,15) | 4.035939 | 0.562664 | 3.456496 | 0 | 10.619516 |
| Sum | | 15.330399 | 2.173059 | 13.094290 | 0 | 40.921576 |

`split.txt` is the first readout. The 2.173059 s shifted-solve ceiling excludes a 3 s saving by that replacement with the same full eigensolve. The full-spectrum support-chain replay was skipped per the accepted timing rule.

## Data and counts

`capture/spectrum-{1,2,3,4}.bin` contains full-precision Fortran stream records. Header contains context ID, t, m, weight count, confluent and exact-present flags, shift. Arrays are nodes, weights and values, then derivative count, derivatives and exact polynomial. The second header has d, native scale, pole and support thresholds, status and generalized-branch flag. Raw alpha/beta, native rejection codes, normalized roots, scaled denominator ratios, native survivor count and native survivor array follow. `capture/context-*.bin` contains t, window count, centre, half, window limits, Gram, band, ellipse radius, window half, locality, duplicate threshold and exact flags. These hooks are at native `src/qnm/qnm_mode_mod.f90:1045–1072,2316–2481`. Native rejection codes are 0 regular finite survivor, 1 tiny beta, 2 inverse infinity, 3 nonfinite mapped root, 4 scalar denominator, 5 support-limit survivor. All 7,571 raw eigenvalues had code 0, in LAPACK order. There were no shift retries or generalized fallbacks. `capture/run.log` holds the native ellipse accept/refuse decisions, the window membership of accepts, and pre-/post-polish outcomes from native `:1065–1071,1149–1185`. Mapping of an ELLIPSE row index to the raw spectrum is the index in the ordered code-0/5 subsequence. `native_summary.txt` includes dimensions, support and denominator diagnostics.

The replay extracts the exact border arithmetic in the native chain assembly at `:2393–2420` and uses its analytic support limits to calculate the phase of the cleared numerator determinant and scalar denominator. A LAPACK t×t LU provides each determinant phase. Doubling retains prior boundary nodes, requires agreement across two resolutions and maximum adjacent increments below pi/4 in both. All 32 ellipses resolved and counts matched the native raw and admitted counts. Maximum final phase increment was 0.380645 rad. Boundary samples per call were 32,768, 21,504, 69,632 and 36,864. The regional measured cost is boundary evaluation and small LU. These two kernels were not separately timed.

| Call | det W counts by ellipse | g counts by ellipse |
|---|---|---|
| 1 | 5,3,0,2,1,2,3,3 | 0,0,0,0,0,0,0,0 |
| 2 | 5,3,0,2,1,2,3,3 | 0,0,0,0,0,0,0,0 |
| 3 | 5,3,0,2,1,69,3,70 | 0,0,0,0,0,1,0,1 |
| 4 | 5,3,0,2,1,2,3,3 | 0,0,0,0,0,0,0,0 |

`counts.log` records call, window, det W count, g count, raw dense count, dense count after filtering, resolution status, boundary samples and the two maximum phase increments. Each set of eight native candidate counts sums to its union count. On call 3 the dense route admitted 153 seeds, including two clusters of 67. Native polish refused 134, kept 19, and had no duplicate drops. Other calls each admitted and polished 19. The count alone does not identify individual roots or adjudicate denominator coincidences.

The cost floor ends the replay before localization, root enclosures, per-root conditioned bounds, native ordering/decision equivalence, the synthetic close-pair, ellipse-tip and Gram/fallback controls, or offline polish. No structured final mode list was inferred. The only new scratch computational bodies are `evaluate_cleared`, `boundary_phase` and `winding`. Searches for prior implementations included `rg -n 'continued_fraction|winding|argument.*principle|det_phase|logdet|determinant|Ehrlich' src -g '*.f90' -g '*.cpp'` and `rg -n 'subroutine zgetrf|subroutine zgemm' src`. The nearest existing evaluator is `qnm_mode_mod.f90:2286` (`hermite_matrix_value` divides by the scalar denominator and therefore cannot evaluate the analytic cleared numerator at denominator zeros). The extracted `confluent_border` is the existing native assembly arithmetic, and phase uses the existing LAPACK interface. No production functions or files were added.
