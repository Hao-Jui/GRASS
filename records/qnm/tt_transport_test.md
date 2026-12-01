# m = 0 TT transport from the certification factor

2026-11-30 · GRASS `f2d8750` · one owner shoot. Order 2 reproduced fresh TT
to `1e-10` on **30/42** roots. The proposed guard admitted eight widths outside
that bar.

MPA1_SR, $M_b=2$, $\chi=0.5$, equilibrium 401 × 41, 16 QNM rays, Loewner
`(12,2)`, 300–15000 Hz. The starting model skipped its surveys. The target
returned 42 axisymmetric roots and zero incomplete windows. The panel checksum
matched before and after. `eos` pointed to the main tree.

The suite-lock launcher ran `cmake -S . -B build -DCMAKE_BUILD_TYPE=Release`
and `cmake --build build --target grass -j 2`. The shoot ran under
`/usr/bin/time -l` with `OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1`
and `MallocLargeCache` unset. It exited 0 in 425.89 s (421.32 s user, 2.12 s
system), peaked at 3.863 GiB RSS, and left swapouts at 498201.

`certify` (`src/qnm/qnm_mode_mod.f90:1241–1266`) captured the accepted vector
and factor frequency before the next evaluation. The accepted vector and
returned root matched the TT inputs bitwise for 42/42. A directly certified
root used $\lambda_c=i\,\mathtt{certificate\%omega}$ and
$\lambda_r=i\operatorname{Re}\omega$. For Taylor acceptances the returned
frequency supplied the bitwise liveness check.

The scratch callback `capture_tt_transport` used the existing derivative RHS
and projection paths (`displacement_qnm_mod.f90:1163–1291` at base),
`subtract_metric_derivative`, and `solve_block_system`. Three directional
backsolves used zero new LUs. `displacement_tt_from_response` and
`displacement_tt_power` extract the slope and endpoint quadrature from
`displacement_tt_width` (base lines 1741–1751). The caller search is in `reuse.log`.

Live at acceptance **39/42**. Three returned Taylor roots (29, 31, 42) had a
live LU at the evaluated anchor and no exact match at the accepted frequency.
The 49 acceptance events also included three discarded Taylor acceptances and
four discarded cache acceptances whose factors had been overwritten.

The same-run fresh repeat matched the backing width bits for 42/42. The 42
printed Hz widths matched those backing values at `ES18.9` precision. Each
timed production readout used one fresh LU. The transported and fresh widths
agreed in sign on all 39 available comparisons.

| Transport order | ≤1e-10 | ≤5.5e-9 | ≤1e-8 | ≤1e-6 | Median relative error | Max relative error |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 1 | 22 | 25 | 28 | 3.08e-9 | 1.22e-4 |
| 1 | 28 | 38 | 38 | 39 | 2.02e-11 | 4.63e-7 |
| 2 | 30 | 38 | 38 | 39 | 2.02e-11 | 2.92e-8 |

The table counts the 39 live comparisons against the `7b5b9e3` unit bar
(`1e-10`), the landing's `5.5e-9` rounding mark, and the looser bars. The
opposite-sign shift increased the order-2 error by a median **416×**, by
at least 10× on 35/39 and at least 100× on 26/39. Median successive endpoint TT
term norm ratios were `2.65e-8` and `3.91e-9`. The median and max
$|\Delta\lambda|$ over all 42 roots were `7.20e-9` and `7.18e-4`.

Real-axis row replay compared the row-scaled residual norms divided by the
same RHS norm. Median fresh / order-2 residuals were `6.48e-13` / `6.53e-13`,
with maxima `3.75e-11` / `2.77e-11`. The paired residual ratio had median
1.008 and maximum 6.08. Order 2 uses $S'x+\Delta\lambda S''x$ for the slope,
as does order 1. It adds the quadratic response term to the endpoint amplitude.

The `1e-10` guard compares the last TT amplitude and slope terms with their
transported totals. It fell back on 16/42 (3 missing LUs and 13 above the
guard). Of 26 guard passes, 18 met the width bar. Root 7 passed with relative
last terms `2.66e-18` and `2.95e-12` but missed the width bar at `1.12e-9`.

Median backsolve walls by order were 30.49, 30.05 and 30.31 ms (90.91 ms
median for the three together). Including RHS formation, projection, width
and guard gave 0.411 s median against 1.082 s fresh on the same live roots.
The guard predicts 26 LUs and 14.06 s saved (`31.998 − 17.935` s over all
attempts), but its eight false passes invalidate that projection at `1e-10`.

Evidence directory
`/private/tmp/claude-501/-Users-horay-ptmp-GRASS/a68909b8-7087-4509-85a8-ff66bbbc2839/scratchpad/tttransport/`.
`tt-per-root.tsv` has the signed widths, errors, term ratios, factor frequencies,
timings and residuals. `tt_transport.patch`, `run_locked.sh`, `shoot.log`,
`shoot.time`, `summary.log` and `printed-tt.log` reproduce the evidence.
