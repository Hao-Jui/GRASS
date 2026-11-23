# QNM solvers: independent architectural review — part 3

[Part 1](qnm_architecture_review.md): base, labels, map. [Part 2](qnm_architecture_review_2.md): weaknesses,
what to keep, target. Base `776296d`. Labels as in part 1.

## 5. Ranked refactoring plan

Note on byte identity for every step. There is no LTO (`CMakeLists.txt:6`, `-O3 -march=native`). A move or
deletion can still change bits where it changes inlining, because gfortran's default FMA contraction depends on
context. The code records three such cases: `qnm_mode_mod.f90:1032-1033`, `qnm_tensor_grid_mod.f90:232,316`, and
`records/perturbation_layout_2.md`, where a recurrence made public moved bits and turned the Cowling root into a
NaN. "Byte-identical expected" below is therefore a prediction, and the gate is what decides it.

### Essential

| Step | What changes (`file:line`) | Lines | Functions added / removed | Behaviour expected | Regression exposure | Order |
|---|---|---|---|---|---|---|
| E1 survey layer made physics-free (W5) | move `helicity_field_jets`, `metric_jets_from_units`, `classify_qnm_root` (`qnm_mode_mod.f90:2581-2718`) to the end of `qnm_tensor_grid_mod`, adding `field_jets` to its `perturbation_grid_mod` import; delete `qnm_mode_mod.f90:11-14` and the three names from :17-18; re-point the use lines `potential_qnm_mod.f90:15-19`, `displacement_qnm_mod.f90:22-26`, `tests/qnm/test_qnm_tensor_grid.f90:13` | 138 moved, 6 deleted | none / none | byte-identical expected: the production call (`potential_qnm_mod.f90:1799-1841`) is cross-module before and after; the new same-module pairs are `classify` -> `qnm_node_block` (classify runs in tests only) and integer index arithmetic | IL form route; `test_qnm_tensor_grid` | now; independent of both lanes |
| E2 dead floor-slot path removed (W6) | `measure_survey_floor` (`qnm_mode_mod.f90:2017-2065`) loses `admitted` and its per-trial loop (keep `trial_slot=0`: it marks a floor call, `test_qnm_band_survey.f90:507`, `potential_qnm_mod.f90:487`); delete `displacement_qnm_stencil` (:70-75), the field :96, the `stencil` dummy and pointer (:655, :669, :680-681, :752-753, :827), the slot > 0 branch (:1367-1381) and its resets (:1291, :1304); IL :475-477 reduces to the selected trial | about 45 deleted | none / none (one type) | byte-identical expected: dead branches only | displacement and IL surveys | after the Taylor-2 ruling (the candidate edits the interface :91-101 and the cache), in one lane with E4 |
| E3 one admission rule on the form route (W3) | `potential_qnm_mod.f90:919-951`: every form-route evaluation takes s, margin and slope from the stored `[u^t, kappa^2]`, as the Cowling form branch does (:922-924, :936-939; add `grid_slope`); `prepare_potential_point` stays only on the pointwise route | about 10 deleted, 3 changed | none / none | byte-identical expected: same formula and same stored u^t (set at the setup probe, :1517, :1529, :1603). Two differences, at an exact pole only: the refusal (NEUTRAL_BAD_INPUT) moves from `potential_closure_mod.f90:137-139` to the form stage (:1743, :1860), and `minimum_margin` may include that call | IL rows only | now; outside both lanes' regions (the guards lane edits :1366-1679; the Taylor patch edits :36-560) |
| E4 one Taylor-jet field per cache entry (W4) | `qnm_survey_sample` (`qnm_mode_mod.f90:133-139`): `jet(:,:,0:2)` with a filled-order count replaces `pencil`, `derivatives`, `certification_derivative`; writers :782-795; readers :1388-1396, :1997-2010 and the Taylor rule of the candidate | about 30 touched, 8 deleted | none / none | byte-identical expected: storage only | IL and displacement surveys | after the Taylor-2 ruling, with E2 |
| E5 the Schur stages named (W1, W2) | a header of at most six lines each in `evaluate_potential_form` (:1683) and `evaluate_displacement_qnm` (:653), using the same symbols (N, B/chi, A = J N, U, U', U'', S = D + chi C U), and a route table in `evaluate_potential_qnm` (:840-846) and `evaluate_displacement_qnm` (:643-652): production routes, reference routes, wrong variants | about 20 comment lines | none | identical object code | none | now |

Why the result is objectively simpler. After E1 the survey layer imports no physics module. E2 and E4 shrink the
survey-closure interface to what any caller uses. E3 leaves the form route with one admission rule and no recomputed
point. E5 makes the shared Schur structure, and the places where the two closures genuinely differ, readable from
the headers.

### Optional (cleanup; owner ruling where marked)

| Step | What changes | Lines | Behaviour | Exposure | Notes |
|---|---|---|---|---|---|
| O1 shared Euler rows to src/perturbation (W7) | `src/neutral/axisymmetric/axisymmetric_fluid_rows_mod.f90` -> `src/perturbation/`; `CMakeLists.txt:48`, `Makefile:88`; module name unchanged, so no use line changes | path only | byte-identical (same unit; precedent 14/14 rows, `perturbation_layout_2.md`) | build; one neutral and one m = 0 sentinel | Codex, mechanical |
| O2 displacement module ordered by role (W7) | sections: refusal and grid, setup, closure points (:337-480), affine forms (:482-641), Lorenz evaluator (:653-1185), survey adapter (:1269-1448), seeded driver; header: "the m = 0 fluid closure here is also the Dirac route's" | reorder only | byte-identical expected | displacement, Dirac | no module split: the per-lambda production calls to :538-641 would cross a module boundary inside the survey whose window flags flip under rounding changes |
| O3 test-only rules deleted (W2; owner) | `sampled_qnm_roots` rule 1 (:571-601) and rule 3 (:663-684, :892-956), the `sampled=` option of both seeded drivers (`potential_qnm_mod.f90:2118,2162-2174`; `displacement_qnm_mod.f90:1188-1217`), their cases in `test_qnm_sampled_roots.f90` (:63, :67, :103, :107, :136, :148, :152) | about 170 deleted; removes `circle_samples`, `circle_model` | production bytes expected unchanged | sampled-roots row, both surveys | residues of `qnm_algorithm_research.md` B1 (seed model) and of the disk rule; no production reach |
| O4 one bit-moving consolidation wave (W8; owner re-pin) | retire the three wrappers (`qnm_tensor_grid_mod.f90:232-237`, :252-260, :299-319); call `potential_weak_terms` from `project_pointwise` (:1171); move `tensor_value` to `qnm_metric_rows_mod` and call it from the two loops (assignment only: byte-identical, may go with E1); one fluid predicate in `perturbation_grid_mod` for the three loops (W8a; owner rules on IL's extra `e+p, cs2` test); per-field angular matrices cached in `qnm_grid` (W8f) | about 40 deleted | not bitwise (wrappers, predicate, cache) | all QNM rows; neutral rows for the predicate | adds one function (the predicate; nearest bodies are the three loops, which stop being separate copies) |
| O5 one result type (W10) | move `nonradial_mode_branch` (`potential_qnm_mod.f90:102-107`) next to `qnm_survey_result` in `qnm_mode_mod`; the m = 0 entries return it (+ grid, status); `miscellaneous_mod.f90:12-16` globals -> one variable | about 40 touched | printed output byte-identical expected | core output rows | low priority |
| O6 trial-column layout owned once (W8e) | one function in `trial_functions_mod` returns the columns of a sub-set (j', k'); `nested_columns` (:39) and `dominant_trial_degree` (:298-300) call it | about 15 | byte-identical | IL rows | only if Op2 is funded; nearest body: the loop order of `make_trial_functions` |
| O7 run-defining constants (W9; owner) | classify n_mu = 8, the 0.3 and 15 kHz edges, the rays and the trial ladders as design constants or panel entries; either way one definition of n_mu | — | — | — | not designed here |

Not recommended:
- One body for both Schur evaluators. It would need either an assembled A'(lambda) for IL (one more assembly per
  lambda) or node-level A' for displacement (losing the assembled quadratic form). Neither is bitwise, and both
  touch the rounding-sensitive m = 0 survey. Reopen when jets of order K > 2 are funded (Op3), and then unify only
  the closure-independent algebra: the chi Leibniz rule and the U_k recurrence over closure-supplied A^(j) U
  products.
- New modules for the IL or displacement layers, a separate LU module, a split of `sampled_qnm_roots`, or moving
  the reference routes to tests. The reference routes need the setups' private state. None of these removes
  complexity, and each changes inlining in hot code.

Lanes. One lane on the present base for E1, E3, E5 and O1 (one build, four commits; Codex sol high, terra xhigh
for O1). E2 and E4 go into one lane after the Taylor-2 ruling, ideally in its landing turn. O3, O4, O5 and O7 wait
for the owner. Everything except E3's two exact-pole statements is mechanical.

## 6. Optimization opportunities the structure exposes

Items the records mark refuted or rejected are not re-proposed: exterior elimination and DtN
(`qnm_algorithm_research.md` D), skipping exterior substitutions, block sparsity inside the LU, cross-|m| and
cross-background reuse, higher precision (`il_math_study_2.md` section 3), a black-box fit or pole deflation, and
dropping roots.

| # | Claim | Status | Cheapest observation |
|---|---|---|---|
| Op1 | The form route needs no closure point per node for admission: s, margin and ds/dlambda follow from the stored `[u^t, kappa^2]` (W3) | [C] identity; [P] about 1 % of an evaluation, about 0.5 s of a 27-LU N1 survey | the E3 gate itself: survey bytes and wall on N1 |
| Op2 | The principal-subpencil identity holds for any trial sub-set, not only (6,1) in (8,1): S(:,jj) and G are built column by column from trial jj alone (`potential_qnm_mod.f90:1799-1803`, :1921-1928; families independent of (j_max, k_max), [R] gap 0 in `il_math_study_2.md` 2.7). So an angular (k) truncation shift is available at no LU, as the radial one is today (`qnm_mode_mod.f90:1997-2010`). At Omega = 0 the k families decouple, so it informs only rotating roots | [C] identity; [H] useful for the unconverged overtone damping (HANDOFF 2026-11-22) | scratch: cols = 1:9 of the cached certification jets on the MPA1 axis 0.88 survey, against a direct (8,0) root for one mode |
| Op3 | Order 2 is structural in both closures (W1) and in the confluent fit (`aaa_fit` multiplicity <= 3, `qnm_mode_mod.f90:2383`; Loewner rows to order 3, :2509-2519). Jets of order K would allow one factorisation per root (`qnm_algorithm_research.md` B2, [P], unfunded) | [H] | that record's falsifier F4 (moment recurrence to order 4 at a predictor 1e-3 off the root, against the sampled model, bar 1e-10); after E4 the cache already holds a variable-order jet |
| Op4 | The coefficient-form setup rebuilds the lambda-free geometry and frame for each of the four vacuum samples and the np + 3 source samples (W8g) | [C] repetition; [H] small share of the 2.4 s vacuum term ([R] `il_math_study.md` 1.1), since 60 delta-Ricci calls per node and sample dominate | one split timer of `qnm_node_block` (frame and geometry vs rows) on one setup; hand to the setup-guard lane, whose region it is |
| Op5 | 30 nt angular-matrix builds per IL evaluation (540 at nt = 18) for 10 distinct power pairs (W8f) | [C]; [P] under 1 % ([R] U-jet row 0.03-0.04 s per call includes `field_jets`) | none needed; it rides with O4 |
| Op6 | Reopening the assembly deferral: 0.17 s of about 1.34 s is 13 %, below the 15 % bar | [P] not met | re-read after Taylor-2 lands |
| Op7 | Sharing the IL vacuum form across trial sets, as displacement shares its operator, saves nothing: in production one IL setup serves a survey (first admissible set; nested (6,1) reuses it; both signs share it, :381-451) | [C] checked, no gain | — |

How the structure makes the next study more productive. After E1 the survey layer can be exercised on synthetic
pencils with no physics. After E4 any consumer sees one jet per sample, so Taylor-2, truncation and Hermite read the
same data. After E3 and E5 the per-lambda cost of the production route is the list of stages in one header. Each
item above is then a single-site change.

## 7. Validation and migration

Gates follow the house rules: arithmetic reach, each row run once, old binaries from `developer/refbin.zsh path
776296d <binary>` (never a rebuild of the base), outputs compared byte for byte with timing lines masked, and the
full suite only at the merge wave. A byte difference in a step predicted identical is a stop for attribution (an
object diff of the touched unit, as in `perturbation_layout_2.md`), not a re-pin.

| Step | Rows inside the reach | Sentinel outside | Byte identity | Bars if not bitwise (precedent) |
|---|---|---|---|---|
| E1 | `test_potential_qnm`, `_survey`, `_rotating`, `test_nonradial_block`, `test_qnm_tensor_grid` | `test_quasiradial_block_rotating` | achievable | IL roots 1e-11 relative, pencil 5e-13 (`il_block_lu_impl.md`) |
| E3 | `test_potential_qnm*`, `test_nonradial_block{,_rotating}`, `test_qnm_sampled_roots` | `test_dirac_qnm` | achievable | as E1 |
| E2 + E4 | IL survey rows, `test_qnm_band_survey`, `test_displacement_survey_loewner`, `test_quasiradial_block_rotating`, `test_m0_rotating_qnm` | `test_dirac_qnm` | achievable | displacement: same 32 roots and classes, gaps within the sum of the two certification estimates; window flags reported, not barred (`qnm_window_flag_diagnosis.md`) |
| E5 | build only | — | object text identical | — |
| O1, O2 | `test_dirac_qnm`, displacement rows | `test_m0_rotating` (neutral) | achievable | — |
| O3 | edited `test_qnm_sampled_roots`; IL and displacement survey rows bytewise | — | achievable | — |
| O4 | every QNM row; `physical_f_mode_*`, `test_static_tide`, `test_m0_rotating` for the predicate | — | no | per-row bars above; Dirac eigenvalue moves reported (1.75e-9 precedent) |

## 8. What was not read or verified

- Not read: test bodies beyond the cited lines; the neutral modules beyond the cited lines; the bodies of
  `axisymmetric_fluid_rows_mod`, `surface_density_moments` and `surface_power_moments` (`perturbation_grid_mod.f90:142-510`),
  `surface_fitted_quadrature`, `trial_functions_mod` after :60, `f_mode_continuation_mod`, `prepare_stationary_point`,
  `stationary_response`; the Makefile beyond the build list; the Wolfram scripts. `il_batch1.md`, `il_hermite_refine.md`,
  `il_mixed_skip.md`, `il_block_lu_impl.md` and `qnm_window_flag_diagnosis.md` were read only through their HANDOFF
  entries, `il_taylor_cert.md` only to line 80, and the candidate patch only in its `qnm_mode_mod` hunks.
- Not verified, since nothing was built or run: every "byte-identical expected", the W3 saving (taken from a
  combined row of a record), and the cost of Op4 and Op5. Also unconfirmed: whether n_mu = 8 and the band edges are
  design constants, and whether the IL fluid set's extra `e+p, cs2` test is intended.
- Search coverage: `rg` over src and tests found no positive `trial_slot`, no `admitted=`, and no production caller
  of the seeded drivers, `classify_qnm_root`, rule 1 or rule 3. Code outside src and tests (developer scripts,
  scratch drivers in records) was not searched.
