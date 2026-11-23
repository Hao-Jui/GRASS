# N1 displacement survey window flags

N1 axis 0.80, 401 × 8, MDIV 41, trial (5, 2). Base `2dba2f3`, final `0944e2f`.
Both traced runs reproduce their original G3 equilibrium, root rows, classes, LU counts, status and window endpoints byte for byte.
The earlier six-frequency probe measured a largest global projected-pencil gap of `1.56e-13` and largest row-relative gap of `2.48e-12`. [Probe and original survey](il_mixed_skip.md#displacement-mixed-coefficient-check)

Window 3, `[3.10913398491571247, 4.51370097737356879]`, becomes incomplete when the primary model recovers an already-certified root on the last pass.
The deciding polish comparison is `abs(polished - seed) <= locality * window_half` at `qnm_mode_mod.f90:1082`.
At pass 4 for the root near `4.03546844 + 1.5808e-5 i`, base moves `2.93031041102572538e-3` and refuses, final moves `4.45518564088456933e-4` and accepts, at a limit of `7.02283496228928226e-4`.
The old and new proposal counts compare equal at 1 versus 1 on base and unequal at 1 versus 2 on final (1262–1263). The surviving common proposal matches well inside the radius on both.
On pass 4 of 4 (1316), the count change triggers the final-only `flag_unsettled_at_cap` (1317). [Pass and flag trace](qnm_window_flag_evidence/windows.log)

## Candidates specified before the runs

An H2 guard match crossing `0.02*h`, a full-order estimate crossing `1e-10` or a step crossing `0.001*h`, and a primary proposal set still changing at pass 4, possibly from model polish locality.

## Conditions in `src/qnm/qnm_mode_mod.f90`

| Source | Comparison and consequence |
| --- | --- |
| 1227–1245, 1422–1433, 1460, 2376–2391 | Primary confluent AAA training rejects a relative residual above `1e-5` as `NEUTRAL_BRANCH_LOST`. Retry once with 17 instead of 9 Lobatto nodes. AAA stops at residual `<=1e-13` or `min(n-1,16)` support points and takes the lowest residual. Nonzero callback, fit or spectral status also aborts Hermite. |
| 985–989, 2273–2292 | Candidate must be finite and inside at least one Bernstein ellipse (`rho=1.1`, sum of distances `<= h*(rho+1/rho)`). The confluent spectrum removes near-zero inverse roots (`<=128*epsilon`) and scalar-denominator zeros at the same tolerance times the kernel norm, except within normalized distance `<1e-12` of a support point. |
| 367–391, 457, 1074–1101 | Muller's polish uses 20 updates, accepts zero eigenvalue, relative step `<=1e-13`, or two non-improvements with step `<1e-9`. A callback failure, exhaustion (`NEUTRAL_BRANCH_LOST`) or polish displacement `>0.001*h` drops the proposal. Polished proposals within `1e-8*abs(omega)` are deduplicated. Those drops affect the candidate sets used below. |
| 1254–1271, 1347–1358 | Keep deferred proposals lacking a one-to-one match. A window is changed if successive proposal counts differ or greedy one-to-one matching fails at `0.001*h`. A guard mismatch keeps training active when testing otherwise settled quadratic fits. |
| 1281–1300 | First pass certifies only the candidate closest to each window centre. Later checks reuse the nearest unused certified root within `0.001*h`. Any certification refusal sets that window unresolved for the pass and defers the proposal. |
| 1134–1180, 557, 1994–2027 | Certification rejects failed or invalid samples, failed model evaluation, equal model values on the `±1e-6*half` slope stencil, failed vector recovery or a step `>0.001*h` from the start. It accepts a zero eigenvalue or relative step `<=1e-10`. Three calls per attempt. If exhausted, retry once at `max(1e-10, 4*measured_floor)` using the radius-2, `1e-9*omega` stencil. Nonfinite or unmeasurable floor refuses. An accepted nonzero eigenvalue above `1e-10` is recorded at floor. Two non-improvements can stop standalone certification with stagnation enabled. Survey disables that rule at line 557. |
| 1304–1336, 1347–1358 | Each unmatched guard root sets its window unresolved. Greedy, one-to-one matching uses distance `<=0.02*h` to proposals on pass 1 and certified roots thereafter. At most two added samples per unresolved window, with cache proximity `1e-12*abs(half)`. At pass 4 OR in every still-changed window. Exit earlier on pass 2 or 3 if every window is settled and resolved. |
| 1188, 1114, 1970 | Certificate and survey-output dedup both use `1e-8*abs(omega)`. Dropping a certificate can leave a guard unpaired or make a segment's certified count differ from its candidate count. Output dedup alone sets no flag. |
| 1529–1535, 1626–1697, 1864–1885 | On Hermite status failure, retry without the split callback. Rational fallback flags held-out or half-fit disagreement above `1e-5`, half/all-fit root set mismatches at `0.02*h`, failed fits or all-fit sample residuals above `1e-9` (half-fit target `1e-7`). Equal counts and reciprocal nearest matches are required (1199–1209). At level 2, flagged windows fall back to segments. Fit pass cap is 17. Without an accepted fit or all windows in fallback, status is `NEUTRAL_BRANCH_LOST` (1677). Any full-order refusal rolls that window back and falls back to segments. |
| 616–651, 1114, 1944–1952 | A segment must have successful status and converge, including equal candidate and certified counts. Degree 6 can converge with a relative tail `<=1e-4`. Otherwise require a degree-12/6 candidate match at `0.02*h` and held-out error `<=0.02`. Failed segment bisects only at depth `<1` and an interior midpoint. Otherwise its leaf is incomplete. |
| 1881–1896, 1929 | Copy the reported incomplete windows into the result. Any incomplete window sets survey status `NEUTRAL_BRANCH_LOST=5`. |

`h` is the half-width of the relevant window. For the measured band, `h=0.7022834962289282`.
The standalone Newton or seeded-search `NEUTRAL_BRANCH_LOST` returns (449, 581) do not serve the band.

## Two windows, four passes each

| Window | Base | Final |
| --- | --- | --- |
| 3, primary proposal counts after deferral merge | 2, 2, 1, 1 | 2, 2, 1, 2 |
| 3, pass-3 polish displacement for the 4.03547 root | `9.198213258244702e-3`, refused | `1.031148457205913e-2`, refused |
| 3, pass-4 primary seed for the 4.03547 root | `4.032755864910967 + 1.124245195139349e-3 i` | `4.035788529112651 + 3.256983803283446e-4 i` |
| 3, pass-4 largest guard match distance (limit `1.404566992457856e-2`) | `6.228813159248154e-9` | `6.776255940916115e-9` |
| 1, `[0.3, 1.70456699245785637]`, pass 4 | 5 certification locality refusals, stable count 18 → 18 | 4 certification locality refusals, changed count 17 → 6 |
| 1, pass-4 refused step distances (limit `7.022834962289282e-4`) | `0.0549968–0.0550083` | `0.0548230–0.0548344` |

Both builds produced two primary proposals in window 3 on pass 1. The closest-to-centre proposal was certified then. The 4.03547 root obtained its true-pencil certificate on pass 2 in both builds, in two calls, with estimates `1.04282e-12` and `5.06923e-13`.
On pass 4 its final proposal reused the certified frequency within `6.64443e-10` (1289), passed the `1e-10` estimate test on its cached true sample, and was deduplicated against the same root (1188).
All 32 guard comparisons matched on every pass in each build. The extra flag reflects a changing model proposal set while the guard and certified root sets agree.
The two explicit refit sample frequencies agree across builds. The final H3 fits use different cached training inputs and select different supports, including the last support near `0.668` on base and `8.068` on final (1464). Their pass-4 seeds for the recovered root differ by `3.136e-3`. The trace locates the amplified difference at model enumeration and polish, with no attribution to a particular fitted coefficient or QZ operation.
Window 1's rejected full-order moves originate near `1.3794 - 0.0113 i` on base and `1.3793 - 0.0111 i` on final. Each fails on its first call at 1166, with relative step estimates near `0.04` at 1154. Refusal sets the flag at 1299 on both builds. The final build also sets 1317 there.
The other six windows finish with neither flag. Hermite returns status 0 on both, so the rational retry, segment bisection and imaginary rays were not entered. The public result is status 5 on both. [Window traces](qnm_window_flag_evidence/windows.log)

## Margins over the survey

Count every recorded positive scalar threshold evaluation with `0.5 <= tested/bar <= 2` over the active real band.
Repeated evaluations count individually. Integer budgets and the first-pass minimum-distance choice are included and labelled. Exact equality, finite-value and callback-status checks have no factor-two margin.
There are **8,150 base and 7,883 final other comparisons**. The evidence also retains the deciding final polish comparison, for 7,884 final rows.

| Predicate (source line) | Base | Final, excluding the trigger |
| --- | ---: | ---: |
| Bernstein ellipse (987) | 4,413 | 4,358 |
| Muller relative step (382) | 1,032 | 1,147 |
| Muller floor history / scale / rises (457, 382) | 1,467 / 116 / 451 | 1,554 / 104 / 507 |
| Hermite support evaluation (2108) | 526 | 79 |
| AAA best residual / support budget (2381, 2391) | 22 / 64 | 24 / 64 |
| Certification estimate / floor / step application (1154, 1155, 1160) | 15 / 13 / 13 | 11 / 9 / 9 |
| First-pass seed rank (1282) | 10 | 10 |
| Polish locality (1082) | 4 | 3 |
| Hermite pass / window sample budget (1316, 1323) | 3 / 1 | 3 / 1 |

Zero near comparisons for guard or pass-set match radius, certification locality or any dedup radius.
The closest estimate tests lie `9.22%` and `8.65%` above tolerance. The closest Muller step tests lie `3.45e-5` and `1.59e-5` above their bar as fractional margins, and neither is the pass-4 locality comparison. Muller exhausted its 20 updates 29 and 30 times, respectively. The factor-two counts count comparisons, including model iterations and branch-independent ellipse admissions. They do not imply additional near-flips of final window flags.
The list includes the candidate, tested value, bar and signed fractional margin. Window 0 denotes band-wide operations. Extract with `zstd -dc`. [All listed margins](qnm_window_flag_evidence/near-decisions.log.zst) · [Counts and closest rows](qnm_window_flag_evidence/margins.log)

## Proposed gate for proposals 3 and 8

Require a bijection of the 32 certified complex roots with both node counts unchanged. Keep the existing certification tolerance and floor policy and compare each `|delta omega|/|omega_base|` to `estimate_base + estimate_new`. Report absolute Im gaps. These builds peak at `1.09802e-10` complex-relative and `5.16973e-10` absolute Im. The worst gap divided by the estimate sum is `0.80926`, near Re ω = 0.62782.
Keep production completeness flags. Treat changed endpoints as search diagnostics for these rounding-level comparisons. A new unmatched or uncertified distinct candidate merits review. Root agreement measures agreement of the reported set and classes.
The `0.001*h` locality is deliberate protection against moves to a different root, and four passes bound refitting. The flag flip comes from when the recovered proposal happened to return at that cap. [Locality design](qnm_rational_design.md#q3-root-extraction)

## Runs and scope

One survey per build with the original Release archives and a scratch recompile of the common survey module. The trace was checked against the original G3 outputs. One thread and the GRASS lock for every job, with `/usr/bin/time -l` and a 10 GiB watchdog.
Loaded survey walls were 162.724 and 176.280 s. Whole commands took 163.23 and 176.73 s with 2,155,380,736 and 2,146,271,232 B peak RSS and zero process swaps. Each used 93 survey LUs and zero floor LUs.
No production or test edits and no production functions added. Search `rg -n -i 'subroutine (hermite_band|polish|certify|match_hermite_roots)|function roots_match|call .*mark_incomplete' src/qnm/qnm_mode_mod.f90`. The scratch trace calls the existing survey, polish, match and certificate bodies (1211, 1068, 1340, 1119).
[Commands and resources](qnm_window_flag_evidence/resources.log) · [Base candidate trace](qnm_window_flag_evidence/base-trace.log.zst) · [Final candidate trace](qnm_window_flag_evidence/final-trace.log.zst)
