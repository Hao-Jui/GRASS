# Taylor-2 QNM certification and trial truncation

_2026-11-22 · Detached base `621f12c` · 401 × 8, MDIV 41, one thread for the surveys_

Part A reached the registered G2 stop on SLy_SRq. The Taylor rule is held for every caller.
Part B uses the archived certification path.

## Taylor candidate and callers

`certify` tests the three-term pencil from a checked evaluation when the full step is within
`1e-6 |omega_1|` and `1e-3` of the nearest node pole. The existing model-slope acceptance test precedes
one Newton correction using the Taylor pencil slope. A refused Taylor step returns to the true evaluation.
The checked cache keeps the anchor frequency, status, minimum admission margin and condition estimate.
The return guards require a true metric factorization **within `1e-6 |omega|` of every returned physical root**
with that evaluation's diagnostics. Floor certificates follow the existing stencil and at-floor rule.
Candidate locations below refer to `scratch/candidate-ab.patch` applied to `621f12c`.
See `src/qnm/qnm_mode_mod.f90:1173–1301`, with the cache at `:734–841` in that candidate.

| Production entry point | Certification derivatives and incremental cost | Pole distance |
| --- | --- | --- |
| IL band and signed background, `potential_qnm_mod.f90:148,214` | Training supplies both jets. Else the existing `certify_split` supplies S′ and S″ adds one set of 16 RHS solves at (8,1) on the same LU. | Nearest active quadrature pole via the existing split callback, reflected into native coordinates as needed (`:508–550`). |
| m = 0 displacement survey, `displacement_qnm_mod.f90:161` | Both jets are already supplied while Hermite collects training (`qnm_mode_mod.f90:776,1389–1396`). Ordinary certification and fallback without the jets keep their true calls. | No node poles. The split callback returns an unrestricted distance (`displacement_qnm_mod.f90:1395–1434`). |
| IL sampled seed, `potential_qnm_mod.f90:2173` | The seed callback supplies S′ only. The retained-factor `final_evaluation` is outside the change. | No Taylor probe. |
| Displacement sampled seed, `displacement_qnm_mod.f90:1213` | Plain pencil callback supplies neither derivative. | No Taylor probe. |

The table covers the internal seeded, window, Hermite and rational calls at `qnm_mode_mod.f90:618,1165,1416,1808`.
For displacement, the Cowling term `D0 + lambda² G` is exactly quadratic. The full projected metric term
contains outgoing-phase source and projection factors and the inverse of the quadratic metric operator
(`displacement_qnm_mod.f90:538–569,603–629,782,807–822,846–865`). `quadratic_exact` applies to the
exact Cowling part of the Hermite split. The `1e-6 |omega|` step limit alone controls the Taylor remainder
for displacement. The independent pencil error under that limit remains unmeasured after the stop.

## G1, G2 and G6

G1 reproduced N1 sphere `9 + 18 = 27` and MPA1 axis 0.88 `17 + 10 = 27` (+2), `9 + 16 = 25` (−2).
The four IL comparisons retained count, pole/equator node classes and status 0 with zero incomplete windows.
G2 used `|ΔRe ω|/|ω_base| ≤ 1e-12` and `|ΔIm ω| ≤ 1e-13` (`1e-12` above 10).
All Re gaps passed. SLy_SRq had two Im failures. N1 and both MPA1 signs passed both bars.
[Root comparisons](il_taylor_cert_evidence/candidate-comparison.log)

| IL survey | Roots | Samples + true certification LUs, base → candidate | Taylor acceptances / retained | Extra same-LU solve sets | Loaded survey wall, base → candidate (s) |
| --- | ---: | --- | ---: | ---: | ---: |
| N1 sphere +2 | 11 | 9+18 → 9+11 (27 → 20) | 14 / 7 | 0 | 48.840591 → 36.855994 |
| MPA1 axis 0.88 +2 | 10 | 17+10 → 17+10 (27 → 27) | 0 / 0 | 0 | 50.773975 → 51.774424 |
| MPA1 axis 0.88 −2 | 8 | 9+16 → 9+9 (25 → 18) | 12 / 7 | 0 | 43.166005 → 28.558881 |
| SLy_SRq sphere +2 | 7 | 9+14 → 9+7 (23 → 16) | 13 / 7 | 0 | 51.129766 → 30.520976 |

Repeated Hermite passes can accept from the same cached anchor. Floor calls and LUs were zero.
All retained roots had a checked one-LU anchor. The largest relative distance was `4.914e-7` (SLy_SRq).
The one send-back was MPA1 −2 at native `−1.964232066 + 0.005401562 i`.
Its relative step `2.50054e-6` failed the frequency limit before the pole query.
The subsequent anchor passed both limits. The remaining probes passed their Taylor tests.
MPA1 +2 saved zero factorizations and its measured wall rose by 1.00 s. No tuning was performed.

| N1 weak damping | Base Im ω | Candidate Im ω | Absolute gap |
| --- | ---: | ---: | ---: |
| l = 4 f | 8.853010935400823e-8 | 8.853010941417371e-8 | 6.017e-17 |
| l = 4 p1 | 3.591841183344240e-7 | 3.591841177006668e-7 | 6.338e-16 |

## G3 and G4

G3 was halted before the wrong-variant run. The MPA1 relative-limit send-back above belongs to G2.
The archived N1 axis 0.80 displacement survey returned 32 roots, status 5 (`NEUTRAL_BRANCH_LOST`),
two incomplete windows and 93 LUs in 170.129728 s. The candidate displacement survey had started when
the SLy_SRq result was read. It was terminated before outputting roots, costs or the three pencil gaps.
The candidate uses the collected displacement jets as they stand, with zero extra derivative solve sets by inspection.
The displacement comparison and G6 candidate cost remain open. [Base displacement](il_taylor_cert_evidence/base-disp.log)

## Trial truncation

For the selected (8,1) set, the principal columns `1:7,10:16` are shared with (6,1) preparation.
The checked cache retains S′ already computed for the true certification correction. It transports
the sub-pencil linearly over that correction and uses the cached derivative. One Newton step
`-mu / mu_omega` with the same projected eigensolver gives the shift without a metric factorization.
The properties block prints `df` and `dIm` in Hz (`ES18.9`) or `unavailable`. This estimate is output only.
See `potential_qnm_mod.f90:39,419`, `qnm_mode_mod.f90:687,789–794,1978–2013`, `miscellaneous_mod.f90:274–290`.

## G5. Independent trial sets

The Batch 1 survey driver ran N1 with (8,1) and forced (6,1) separately. Both returned 11 roots with
the same classes and status 0. The (8,1) root lines matched the archived base byte for byte.
Each survey used 27 metric LUs. Loaded walls were 49.047128 s and 46.082091 s, respectively.
The shipped (8,1) path added zero derivative solve sets, with loaded wall `48.840591 → 49.047128 s`.
The comparison uses the displayed `ES18.9` Hz values converted to code units, with a bar of
`max(1e-3 |Δω_direct|, 1e-12)`. Ten of 11 passed, also under separate component bars.
[Independent surveys and shifts](il_taylor_cert_evidence/truncation-comparison.log)

| Re ω (8,1) | df estimate (Hz) | dIm estimate (Hz) | df direct (Hz) | dIm direct (Hz) | Gap/bar |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1.66152619 | −3.559471010e-4 | 5.095779801e-6 | −3.55947125e-4 | 5.09578008e-6 | 6.882e-5 |
| 2.48604936 | −4.430917785e-6 | 1.594228765e-10 | −4.43091444e-6 | 1.62863893e-10 | 0.001084 |
| 3.57328215 | −3.041012071e-3 | 1.573547697e-5 | −3.04101099e-3 | 1.57354626e-5 | 0.000356 |
| 4.85738127 | −1.401109618e-4 | 1.221334101e-9 | −1.40110958e-4 | 1.22173727e-9 | 3.019e-5 |
| 5.37958511 | −5.132914174e-3 | −9.494588417e-5 | −5.13291206e-3 | −9.49458061e-5 | 0.000412 |
| 6.78894289 | 1.286120307e-3 | −1.160167838e-8 | 1.28612039e-3 | −1.16025033e-8 | 6.369e-5 |
| 7.12852892 | 0.2816265662 | −6.330454639e-4 | 0.281631365 | −6.33062324e-4 | 0.01704 |
| 8.58381940 | 0.1498650128 | −1.135810936e-6 | 0.149866029 | −1.13582838e-6 | 0.006784 |
| 8.83926957 | 4.908292813 | −1.662364187e-3 | 4.90950959 | −1.66287260e-3 | 0.24784 |
| 10.3186189 | 3.092825729 | −3.122286884e-5 | 3.09320710 | −3.12293861e-5 | 0.12329 |
| 10.5268077 | 50.76337278 | −2.717836613e-3 | 50.8875261 | −2.72551929e-3 | 2.43976 |

## G7. Reach tests

`ctest -j 1` passed the same 22 entries as mixed-skip G6, including all three non-radial block rows,
in 425.64 s. The archived sentinel set passed 3/3 in 64.84 s including `create_output_dirs`.
Both sentinels matched byte for byte. The initial extraction left the CPU-time suffix on `ROTATING_START`
(`tests/neutral/test_m0_rotating.f90:98–99`). Reapplying the historical suffix rule resolved the time-only
difference (`1.17 → 1.23 s`) on the saved output. The Taylor CI case stayed with the held candidate.
[Final CTest](il_taylor_cert_evidence/final-ctest.log), [base CTest](il_taylor_cert_evidence/base-ctest.log),
[sentinels](il_taylor_cert_evidence/sentinels.log). The largest properties pin fraction was 0.730 of the bar.
[Block margins](il_taylor_cert_evidence/block-pin-margins.log), [other properties](il_taylor_cert_evidence/other-property-pin-margins.log)

## Pins and rulings

| Comparison | Base value | Candidate value | Gap / bar | Proposed ruling |
| --- | ---: | ---: | ---: | --- |
| SLy_SRq (1,1), Re ω = 5.094968, Im ω | 1.899841815321734e-5 | 1.899841796096935e-5 | 1.92248e-13 / 1e-13 | Keep the existing true certificate. |
| SLy_SRq (2,2), Re ω = 7.801005, Im ω | 9.017559285802179e-6 | 9.017558448193777e-6 | 8.37608e-13 / 1e-13 | Keep the existing true certificate. |
| N1 (5,5) truncation, shift in Hz | 50.8875261 − 0.00272551929 i (direct) | 50.76337278 − 0.002717836613 i | 9.54866e-5 / 3.91377e-5 (code units) | Retain the one-step output and record the G5 miss. |

Those anchors passed both step limits at relative distances `4.3874e-7` and `1.6522e-8`.
The second miss occurred at the smaller step. The anchor guarantee alone does not enforce the Im bar.
Keep the common true-certification path for N1, both MPA1 signs, SLy_SRq and displacement.

The only re-pinned files are `tests/reference/test_nonradial_block.ref` and
`tests/reference/test_nonradial_block_rotating.ref`, lines 4–14 and 17–27 in each.
Both append the shift columns to the existing fields. `tests/qnm/check_nonradial_block.sh` checks the columns
with the original frequency and damping tolerances. `test_nonradial_block_off.ref` pins the switched-off
line. The new CI comparison in `tests/qnm/test_potential_qnm.f90:351–365` round-trips the Hz format and
checks the shift against a direct (6,1) root. The output fixture exercises the actual properties writer.

## Reuse and resources

Functions added in the candidate and in the landed change — none. Search used
`rg -n -i 'clenshaw|horner|pencil_dlambda|pole_distance|gram\(cols,cols\)|nested_columns|value_domega' src tests/qnm -g '*.f90'`.
The closest existing bodies were `polynomial_matrix_value`, `smallest_qnm_eigenvalue`, the IL split callback's
`pole_distance`, and `prepare_potential_survey_trial`'s principal-column branch (`qnm_mode_mod.f90:2069,243` and
`potential_qnm_mod.f90:527–537,412–430`). The source study is
`il_math_study.md` §2.3 and `il_math_study_2.md` §2.7 (use 2).

`git archive 621f12c` supplied `scratch/base_src`. Each tree used `cp tests/CI/para_panel.f90 src/para_panel.f90`,
`cmake -B build -DCMAKE_BUILD_TYPE=Release` and `cmake --build build -j 2 --target …`.
The suite lock protected every build and run, with one solver thread and a 10 GiB RSS watchdog.
The loaded host's base IL peak was 859,389,952 B, and its completed displacement peak was 2,177,122,304 B.
Logs cover the highest memory jobs and the terminated candidate displacement run.
[Commands and resource measurements](il_taylor_cert_evidence/resources.log)
