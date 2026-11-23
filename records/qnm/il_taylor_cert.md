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

## Follow-up. Reference, source remainder and interrupted gates

SLy_SRq used the archived `621f12c` Release evaluator. The Newton loop follows `il_math_study_evidence/il_study.f90:150–159`
with the seven recorded certification anchors as starts. It continued to the first non-decreasing exact-slope step,
with the study's small-step exit omitted so stagnation is visible. All seven stopped in 3–8 evaluations.
Re gaps use `|ω_ref|` and Im gaps are absolute. The last two steps are `|mu/mu_omega|/|ω|`.

| Re ω_ref | Base Re gap | Base Im gap | Candidate Re gap | Candidate Im gap | Penultimate → last step |
| ---: | ---: | ---: | ---: | ---: | --- |
| 1.842366878 | 3.98e-15 | 4.70e-15 | 1.53e-14 | 5.63e-16 | 7.90e-15 → 1.51e-14 |
| 2.876446569 | 1.54e-15 | 2.27e-15 | 1.54e-16 | 2.69e-15 | 1.54e-15 → 4.66e-15 |
| 5.094968059 | 3.42e-14 | 3.37e-13 | 3.42e-14 | 1.45e-13 | 3.87e-14 → 4.11e-14 |
| 7.157139789 | 3.72e-16 | 3.09e-15 | 1.99e-15 | 2.48e-15 | 4.42e-16 → 1.23e-15 |
| 7.801004989 | 1.06e-14 | 6.56e-13 | 2.49e-14 | 1.82e-13 | 1.59e-14 → 3.97e-14 |
| 9.986107621 | 7.12e-16 | 2.24e-14 | 3.38e-15 | 1.39e-14 | 1.56e-15 → 2.62e-15 |
| 10.325653691 | 7.23e-15 | 6.99e-14 | 3.44e-16 | 3.37e-14 | 3.97e-15 → 1.26e-14 |

The maximum candidate/base error ratio is **1.18 in Im**, meeting the registered cause 2 discriminator for damping.
Re and complex-relative maxima are 5.33 and 3.53, between 2 and 10. Both builds exceed `1e-13` Im error on
the two failed G2 rows, with the candidate closer at both. The comparison also covers the archived references
for all 11 N1 roots and six MPA1 roots (three per sign) from the study. [Raw steps](il_taylor_cert_evidence/recheck-sly.log) ·
[Root comparisons](il_taylor_cert_evidence/recheck-reference-comparison.log)

At the returned candidate points, relative max-norm is `max |T−S_true| / max |S_true|` over entries.
Distances to the nearest active pole are evaluated at the recorded anchor by the IL split callback.

| Re ω | Absolute offset | Relative offset | Pole distance | T2 gap | T1 gap |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 5.094968059 | 2.235e-6 | 4.387e-7 | 5.094966 | 1.247e-14 | 2.004e-13 |
| 7.157139789 | 3.517e-6 | 4.914e-7 | 7.157142 | 1.354e-14 | 2.646e-13 |
| 7.801004989 | 1.289e-7 | 1.652e-8 | 7.801005 | 3.540e-14 | 3.534e-14 |

**G3 passed by refusal.** The scratch T1 control injected one near-limit anchor at the MPA1 −2 hull root.
Its tested step was `9.906e-7 |ω|` and `7.855e-5` of pole distance, inside both limits. The T1 acceptance
test sent it back to a true evaluation. The eventual Im gap was `8.24e-15`. [Control](il_taylor_cert_evidence/recheck-g3.log)

**G4 missed.** All 32 roots paired with the same classes, status 5 and the same two incomplete windows.
At Re ω = 9.630859, class (4,6), the relative gap `1.1070e-10` exceeded the estimate sum `9.9603e-11` (1.111×). The Im gap was `2.7114e-10`.
That root retained a true certificate. Three passes used 0.951, 0.982 and 0.99988 of their bars. Survey LUs fell `93 → 81`, wall `170.13 → 135.00 s`, before six pencil-probe LUs.
At Re ω = 2.357737, 6.506072 and 5.225751 the three largest absolute Taylor offsets were `1.936e-7`, `1.274e-7`, `1.053e-7`.
Their relative offsets were `8.213e-8`, `1.957e-8`, `2.015e-8`, with relative Frobenius pencil gaps `3.617e-14`, `1.585e-13`, `8.242e-13`.
[G4 comparisons and flags](il_taylor_cert_evidence/recheck-g4.log) · [Commands and resources](il_taylor_cert_evidence/recheck-resources.log)
Proposed ruling is to keep Part A held on the reference damping and displacement gaps. [Candidate patch, 69,293 B](il_taylor_cert_evidence/candidate-ab.patch)

## Displacement Müller reference check

N1 axis 0.80, (5,2) trial set. The four rows have the largest G4 gap/estimate-sum ratios.
The Batch 1 G2 method uses `muller_qnm_root` (`src/qnm/qnm_mode_mod.f90:339–394`) on true projected eigenvalues
from `evaluate_survey_trial`. Real seeds were centred on each rounded frequency. Steps are relative to |ω|.
Root, status, flag and LU lines match the archives byte for byte. True-call counts include later
recertification and exclude cache hits and reference solves. Base certificates were all true.

| Re ω_ref | Complex relative base → cand. | Absolute Im base → cand. | Cert. estimate base → cand. | Cand. cert. | True calls base → cand. | Last two relative steps |
| ---: | --- | --- | --- | --- | --- | --- |
| 9.630858784 | 9.424e-11 → 4.669e-11 | 1.571e-10 → 4.283e-10 | 6.138e-11 → 3.822e-11 | True | 3 → 3 | 2.762e-15 → 2.260e-15 |
| 7.877566748 | 3.230e-12 → 3.159e-12 | 1.470e-11 → 2.026e-11 | 4.472e-12 → 5.446e-14 | T2 | 2 → 1 | 5.376e-23 → 5.376e-23 |
| 6.506071579 | 9.872e-12 → 1.349e-11 | 5.167e-11 → 5.721e-11 | 4.175e-12 → 3.474e-13 | T2 | 2 → 1 | 1.492e-15 → 1.275e-15 |
| 3.645721528 | 2.412e-14 → 2.768e-14 | 6.217e-14 → 4.062e-14 | 4.388e-14 → 1.122e-15 | T2 | 2 → 1 | 3.717e-21 → 0 |

The 7.877567 reference is the last evaluated point. Three identical eigenvalues caused a degenerate Müller
step (status 6) after continuation past the initial 30-iteration cap. The 3.645722 iterate rounded to itself.
Candidate/base distance ratios in complex norm are 0.495, 0.978, 1.366 and 1.148. The registered 2× rule
supports base scatter for the G4 overrun. The Im ratio at 9.630859 is 2.73, between the registered thresholds.
There, the final eigenvalue residual divided by the seed secant slope and |ω| is 7.81e-11. The final steps show
stagnation and leave reference accuracy at the G4 scale uncertain. Keep the original G4 miss recorded.
[Commands, full reference steps and call traces](il_taylor_cert_evidence/displacement-reference.log)

## Landing candidate on 51cf2be

Part A is `e51c1a6` on `51cf2be`, with the Taylor acceptance and pole-limit return in `tests/qnm/test_qnm_sampled_roots.f90:84–100`.
An `rg -w` search found the existing bodies in `qnm_mode_mod.f90` (`certify:1173`, `polynomial_matrix_value:2197`, `smallest_qnm_eigenvalue:267`). New procedures: zero.
The one-node sweep and saved properties pins match base byte for byte. All 68 returned roots have a status-0, one-LU anchor within `1e-6 |ω|`, carrying its margin and condition estimate.
The (8,1) IL pencil has 18 RHS columns. This corrects the earlier caller table (`trial_functions_mod.f90:50`, `potential_qnm_mod.f90:1837–1842`).

The IL comparison uses relative Re and absolute Im errors, with a bar of `max(3 × base error, 2e-13)` per component.
Ratios require both errors to reach the floor. The sweep drift check compares exact-slope Newton steps at each archived point with a `1e-13` absolute threshold.
Retained/recomputed/new references were N1 9/2/0, MPA1 +2 2/1/7, MPA1 −2 3/0/5 and SLy_SRq 2/5/0. [Exact roots, steps and comparisons](il_taylor_cert_evidence/landing-references.log)

| Survey | Roots | Max Re/Im ratio | Max Re/Im bar fraction | LU base → candidate | Loaded wall s | Added solve sets |
| --- | ---: | --- | --- | --- | --- | ---: |
| IL N1 sphere | 11 | — / — | 0.098 / 0.048 | 27 → 20 | 43.230 → 31.256 | 0 |
| IL MPA1 axis 0.88, +2 | 10 | — / — | 0.153 / 0.258 | 27 → 27 | 45.174 → 45.622 | 0 |
| IL MPA1 axis 0.88, −2 | 8 | — / — | 0.221 / 0.716 | 25 → 25 | 39.490 → 30.424 | 0 |
| IL SLy_SRq sphere | 7 | — / — | 0.196 / 4.965 | 23 → 16 | 40.564 → 26.022 | 0 |
| Displacement N1 axis 0.80 | 32 | see below | see below | 71 → 49 | 129.631 → 115.708 | 0 |

SLy_SRq misses in Im at Re ω `7.801005` and `10.325654`. Base → candidate errors and bar were
`1.691e-13 → 6.161e-13` (bar `5.074e-13`) and `3.983e-14 → 9.930e-13` (bar `2.000e-13`).
The last two absolute Im Newton steps were `5.340e-13 → 3.539e-13` and `4.619e-13 → 5.391e-13`. Hold for the owner's ruling on both rows.

Counts and classes matched throughout. IL had status 0 and zero incomplete windows. The MPA1 −2 frequency limit and T2 acceptance test each sent the pole-hull root back.
Five floor LUs offset five saved certification LUs on −2. The +2 wall rose by 0.45 s. Survey walls include setup and floor work and exclude the independent reflection and pencil probes.
Displacement had status 5 and one incomplete window in both builds, [0.3, 1.70456699245785637]. The true-certified root at Re ω ≈ 9.630859 used 66.8% of its bar.
The T2 root at Re ω ≈ 0.627820 exceeded the direct bar (`1.53943e-12 / 1.24054e-12`). Its Müller check passed with base → candidate
Re errors `1.338e-12 → 9.903e-15` and Im errors `2.964e-13 → 7.852e-13` (2.649×). The last two relative steps were
`3.060e-13 → 5.833e-13`. [Root traces, flags and costs](il_taylor_cert_evidence/landing-surveys.log)

| T2 probe | Absolute offsets, descending | Relative T2−true pencil gaps |
| --- | --- | --- |
| IL MPA1 (max entry) | 6.930e-8, 6.691e-8, 1.680e-8 | 2.065e-15, 1.577e-14, 3.230e-14 |
| IL SLy_SRq (max entry) | 3.517e-6, 2.235e-6, 1.731e-7 | 2.141e-14, 4.903e-14, 1.648e-15 |
| Displacement (Frobenius) | 2.201e-6, 1.935e-7, 1.260e-7 | 8.444e-13, 1.514e-14, 1.047e-12 |

The largest observed displacement pencil remainder was `1.047e-12` at Re ω ≈ 6.506072. The earlier `8.764e-11` S″ sensitivity point was true-certified in this survey.
Direct displacement marginal passes (gap / bar) at Re ω `5.225751`, `6.506072`, `7.877567` were
`1.86572e-11 / 1.93398e-11`, `8.56202e-12 / 9.16044e-12`, `2.57655e-12 / 2.61944e-12`. Keep these passes.

Serial CTest passed 23/23 in 415.85 s and the base sentinel reach passed 3/3 in 69.26 s. Both byte checks matched.
The largest numerical properties-pin fraction was 0.730 (rotating non-radial block), with no failing or marginal properties pins. [CTest and hashes](il_taylor_cert_evidence/landing-ctest.log) · [Pin measurements](il_taylor_cert_evidence/landing-pins.log)
Peak RSS was 1.622 GiB. Builds and runs held the suite lock, with one thread per run and the 401×8, MDIV 41 surveys on the loaded host. [Commands and resources](il_taylor_cert_evidence/landing-resources.log)
