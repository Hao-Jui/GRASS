# Rational-surrogate search stage for the m=0 band survey: implementation

_2026-11-20. Worktree `GRASS.wt/qnm_speed3`, base `2759707`. Design: [qnm_rational_design.md](qnm_rational_design.md)
(Q1–Q7 specification, Q9 bars). Comparison data: [qnm_survey_speed3.md](qnm_survey_speed3.md)._

## What landed

All in `src/qnm/qnm_mode_mod.f90` unless noted.

- Settings `:35–37`: `rational_search = .true.`, `rational_max_level = 2`, `rational_tolerances = [1e-7, 1e-9]`,
  `rational_held_out = 1e-5`; validated in `survey_qnm_band` (finite, positive, level 0..2, `mod(degrees(1),6) = 0`
  when on).
- Result `:58–62`: `rational_samples`, `rational_passes`, `rational_degree` (final support size), `rational_gap`
  (final residual off the support), `rational_levels(:)`, `fallback_windows(:)`. Report: `rational`, `support`,
  `weights`, `passes`, `levels`, `fallback`; `model(:,:,1:m)` holds the support pencils.
- `sampled_qnm_roots` rule 4 (`band=`, survey required) `:439–447` calls the internal driver `rational_band`
  `:889–1072`. Nodes: the `segment_samples` expression on each survey window's degree-6 Lobatto nodes (`:924–931`),
  merged within `cache_ulps`; levels 0/1/2 = 3/5/7 nodes per window, start at level 1.
- Per pass: interleaved halves of the frequency-sorted samples, `aaa_fit` at `rational_tolerances(1)`, held-out error
  per window (closed window interval), disagreement at the window's unsampled next-level nodes (`:976–990`; level 2
  uses the odd `degrees(2)` nodes). The disagreement evaluates the two surrogates only: the only true sample in
  `rational_band` is `take_sample` at `:931`, in the sampling loop. Polished roots per window must match
  (`roots_match`). Without a flag, the final fit on all samples at `rational_tolerances(2)` (cap N−2) flags windows
  holding a sample off its tolerance or roots unmatched by either half. Flagged: level + 1, or fallback at the
  maximum level. The pass loop is bounded by `windows*(max_level−start+1)+1` (`:920`); reaching the bound without
  acceptance refuses the call (`:1051`), so the survey falls back on every window.
- Roots: `model_roots(4)` `:677–694` (`barycentric_spectrum`, shift 0.11+0.23i then −0.27−0.19i, union of the
  windows' Bernstein ellipses), `polish_all`, then `certify` per window. One rejected candidate drops that window's
  rational roots and marks it for fallback.
- `rational_mu` `:728–737`: the smallest eigenvalue of the rational model; `polish` and `certify` dispatch on
  `info%rational`. Locality uses the window half-width for rule 4 and `abs(info%half)` for rules 1–3.
- `survey_qnm_band` `:1159–1185`: rule 4 once on the band; per window ascending either `survey_window` (fallback, or
  every window when rule 4 is refused) or the window's rational roots sorted by Re ω through `append_roots`
  (`:1244`, moved from `survey_window`). Rays unchanged.
- Module procedures: `barycentric_matrix_value` `:1357` (pure), `barycentric_spectrum` `:1380` (public, for the
  test), `aaa_fit` `:1430`, `window_index` `:1509` (elemental). `src/tool/lapack_interfaces_mod.f90:121,130`:
  `zgesvd`, `zgeev`.
- `tests/qnm/test_qnm_band_survey.f90`: the window-rule probes set `rational_search = .false.`; three new checks.

## Deviations from the design text

Rulings at acceptance (dispatcher, 2026-11-20): (1) loop to the stop rule with the termination bound above instead
of "at most 3 passes"; (2) level-2 disagreement at `degrees(2)` nodes, as the replay; (3) the probes use one window;
(4) `roots_match` moved out of rule 2 (`:425` now calls it); (5) `window_index` at module level, uniform window
half-width, fallback windows keep their samples in later fits; (6) old walls from the speed3 logs.

Not in the design:
- `aaa_fit` is a private module procedure, not internal: it uses no host state.
- `rational_mu` (new internal routine). The first build put the barycentric branch inside `model_mu`. The
  window-rule path then differed from `2759707` at rounding level: sphere 2e15 with `rational_search = .false.`,
  roots 1–3 moved by up to 2.6e-14 relative and estimates of roots 1–3, 5 by up to 6e-2 relative (roots certified
  after a Newton step; the model derivative is a central difference). A `2759707` build in
  the same session reproduced the speed3 log byte for byte, and the same tree with the `model_mu` branch removed
  reproduced `2759707` byte for byte, so the cause is `model_mu` (`:715`): with both models in one body, `-O3`
  vectorised the inlined Clenshaw recurrence differently (disassembly: scalar FMA sequence in place of `fadd.2d`).
  Putting the polynomial branch first did not restore it; a separate `rational_mu` did.
- Extra diagnostics in the result and report: passes (asked at acceptance), levels per window, final support size and
  residual (the design's Q10 checks).

## Unit probes (step 1)

2×2 probe diag((ω−z_k)/(ω−p)), z = 1.2−1e-4i, 1.7−1e-5i, p = 1.5+0.2i, one window on [1, 2]:

| Case | Samples | Passes | Fallback | Max root gap |
|---|---:|---:|---|---:|
| Defaults | 7 | 2 | none | 1.5e-17 |
| `rational_max_level = 0` | 3 | 1 | window 1 | 2.8e-13 (window rule) |

Level 1 (5 nodes) cannot cross-validate a half of 2 nodes, so the window rises to level 2. With the fallback route
removed (a temporary build that skipped `survey_window` for fallback windows, not committed), case 2 returned 0 roots
and failed, and so did the 1e-30 forced-tolerance check, whose window also falls back. The barycentric spectrum of
the probe's exact three-node form equals the in-ellipse zeros of the (m+1)·n arrowhead ZGGEV pencil to 5.8e-16.

CI band (201×6, [0.3, 5]): 33 samples, 1 pass, support 14, no fallback, survey calls 53 → 39, zero floor calls;
complex gaps to the pinned forced-dev roots 4.4e-14, 7.9e-11, 1.4e-12 (bar 1e-9); shooting gaps unchanged.

## A2 identity (step 2)

Sphere e_c = 2e15, 401×8: `rational_max_level = 0` took 17 samples in 1 pass and sent all 8 windows to fallback.
Root, estimate, tolerance, node, ledger and call lines are byte-identical to `rational_search = .false.` and to the
`2759707` build (SHA-256 `79c181ab…`, 9 lines); survey calls 67 + 9 in both; wall 77.1 s against 78.8 s.

## A1 parity (step 3)

401×8, N1 K100 unless named, band [0.3, 11.6], 8 windows, defaults. Reference: the speed3 logs of the same tree
without the stage (`census-a`, `census-b`, `new-d-sphere`, `new-e`); no dev rerun except the sphere, whose
`rational_search = .false.` lines are byte-identical to `census-a` and to the `2759707` build. Matching one-to-one
within 1e-3·h (`compare.rb`); gap = |Δω|/|ω_ref| over the larger of the two certification tolerances.

| Model | Samples / passes / support | Fallback | Calls sample/cert/floor, ref → new | Survey calls | Wall s, ref → new | Found/missed/extra | Max gap/tol |
|---|---|---|---|---|---|---|---:|
| Sphere 2e15 | 33 / 1 / 26 | none | 67/9/0 → 33/11/0 | 76 → 44 | 80.5 (78.8 same session) → 49.9 | 6/0/0 | 0.33 |
| Axis 0.80 | 49 / 2 / 30 | none | 93/56/0 → 49/58/0 | 149 → 107 | 216.3 → 151.8 | 32/0/0 | 0.79 |
| Unstable, rays | 33 / 1 / 26 | none | 101/23/5 → 47/13/0 | 124 → 60 | 130.2 → 63.0 | 7/0/0 | 0.85 |
| SLy_SRq | 43 / 3 / 32 | window 8 | 69/15/10 → 43/11/0 | 84 → 54 | 96.0 → 57.9 | 4/0/2 | 0.69 |

Final levels: sphere and unstable all 1, axis all 2, SLy_SRq 2,2,2,1,1,1,2,2. Final residuals off the support
2.3e-10, 9.4e-10, 2.3e-10, 5.2e-10 (τ_f = 1e-9). Pole and equator counts equal for every matched root; no
incomplete window outside the reference's. Reference walls come from the speed3 session; this session ran at load
average 3.6–4.4 on 14 cores, one thread, peak RSS 1.91–1.96 GB, swap-outs unchanged. The non-sampling CPU of the
stage (AAA, spectra, polish) is in the `other` phase: 0.04, 1.58, 0.04, 0.08 s.

- **Unstable sphere.** Both ray F roots are byte-identical to the reference. The reference's incomplete leaf
  [5.24375, 5.95] is cleared (status 0 instead of 5): window 4 passed at level 1 with held-out error 9.69e-6, a
  marginal pass 3% under η = 1e-5, disagreement 2.89e-6, one root in each half and in the final fit, matched. Its
  root 5.6917322875−1.690e-5i has a true-derivative Newton step of 4.3e-14 (below).
- **SLy_SRq, two extra roots** in window 3: 3.43802776192+0.05476745989i and 3.61521491959−0.05687855130i,
  nodes 0/0, certification estimates 8.0e-13 and 6.1e-13. A disposable check (closure value at ω and ω(1 ± 1e-7),
  true central-difference derivative) gives Newton steps 8.0e-13 and 6.1e-13 with |μ'| = 2.58 and 2.47, so both are
  simple zeros of the true smallest eigenvalue. The window rule saw candidates there and dropped them: speed3 records
  stencils at 3.615214915722−0.056878546923i and 3.438027743724+0.054767459465i (relative distances 1.6e-9 and 5.3e-9
  from these roots) that kept the tolerance at 1e-10 before both candidates were discarded. Window 8 fell back
  because the level-2 halves found 3 and 1 roots there; the window rule returned the reference root byte-identical.
- **Bar outcome.** Gaps, node counts, incomplete windows, fewer survey calls and samples ≤ 49 hold on all four
  models; found/missed/false is all/0/0 on three. On SLy_SRq no reference root is missing, but the two certified
  extras fail "false = 0" as written. Under the pre-registered branch (one model class failing, every reference root
  recovered) the default stays `rational_search = .true.`. Proposed ruling: count certified extras the window rule
  dropped as found roots, not false ones.
- Instrumentation for the per-window numbers and the Newton check was a temporary build (not committed); its root
  lines equal the production runs'.

## A3 wrong variant (step 4)

Axis 0.80 with `rational_tolerances(2) = 1e-4`: the final fit stops at support 11 with residual 5.5e-5; both passes
as the default (levels all 2), so the final fit was accepted and window 1 (13 reference roots) fell back when
certification rejected one of its candidates. Found/missed/false 32/0/0, max gap/tol 0.81; calls 49/84/10 (two
local floor stencils, floors 9.1e-12 and 1.1e-14), survey calls 133 against 149, wall 200.8 s. The bar holds:
`fallback_windows` is non-empty and every reference root is returned.

## CTest (step 5)

`ctest -R 'qnm|quasiradial'`, Release, once under the suite lock: 10 rows and 2 fixtures passed in 341.4 s, peak
RSS 1.43 GB. Printed lines against the speed3 run of the same rows: `test_qnm_pointwise`, `test_qnm_tensor_grid`,
`test_qnm_block_sweep`, `test_qnm_sampled_roots` (33 lines) and `test_potential_qnm_rotating` identical;
`test_potential_qnm`, `test_displacement_qnm`, `test_m0_rotating_qnm` identical apart from their CPU-time lines.
`test_quasiradial_block` (now through the stage, 201×8 to 15 kHz): status 0, 8 roots, 0 incomplete windows, every
printed Re f identical, Im f moved by at most 5.1e-7 Hz (relative to |ω| at most 5.3e-11, inside the 1e-10
certification tolerance); its three 2e-3 shooting pins pass. `test_qnm_band_survey`: the pins are unchanged and the
zero-floor assertion holds with the stage, so it needed no adjustment; the forced-tolerance line is identical.

## Decision

A1 fails as written only on SLy_SRq, and only through two extra certified roots; A2, A3 and step 5 pass. Per the
pre-registered branch the default stays `rational_search = .true.`.

## Reuse search and added routines

Searches: the design's three (`rg -n -i 'aaa|barycentr|loewner|froissart|rational' src tests -g '*.f90'`;
`rg -n 'zgesvd|zgeev|zheev|dgesvd\(' src tests`; `rg -n 'function .*matrix_value|subroutine .*pencil\(|subroutine
model_(roots|mu)|subroutine (polish|certify|keep|take_sample)\(' src tests`) and `rg -n -i 'subroutine .*sort|function
.*sort' src` (only `donutization_mod.f90:263`, a real sort without indices; an inline `minloc` selection follows
`displacement_qnm_mod.f90:150–157`). No AAA, barycentric rational or complex SVD/eigen binding existed.

| Added | Nearest body | Why it cannot serve |
|---|---|---|
| `aaa_fit` | `segment_model`, `circle_model` | Polynomial coefficients; no rational denominator |
| `barycentric_matrix_value` | `polynomial_matrix_value:1313` | Clenshaw/Horner, no shared denominator |
| `barycentric_spectrum` | `polynomial_pencil` + ZGGEV | Linearisation cannot carry 1/(t−t_j); ZGGEV 5.3× slower (design E3) |
| `rational_band`, `window_index` | rule 2 window loop | No disjoint cross-validation; reuses `take_sample`, `polish_all`, `certify`, `keep` |
| `rational_mu` | `model_mu:715` | Same call on the other model; kept apart for the measured codegen identity above |
| `append_roots`, `roots_match` | moved from `survey_window`, rule 2 | Not new |
| `zgesvd`, `zgeev` interfaces | `dgesvd`, `zggev` | Real-only, or QZ |

## Reproduction

Harness (disposable): `$scratchpad/rational_impl/` with `locked.zsh` (suite lock, `/usr/bin/time -l`), `run.zsh`,
`inputs/` (the speed3 driver with `rational_search`, `rational_max_level`, `rational_final_tolerance` and prints of
the new result fields), `compare.rb` (A1 matching within 1e-3·h, gap over the larger certification tolerance) and
`logs/`. Build: `cmake -S . -B build -DCMAKE_BUILD_TYPE=Release`, `-j 2`; one thread per run.
