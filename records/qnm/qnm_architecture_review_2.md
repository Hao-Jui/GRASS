# QNM solvers: independent architectural review — part 2

[Part 1](qnm_architecture_review.md): base, labels, answer, map. [Part 3](qnm_architecture_review_3.md): plan.
Base `776296d`. Labels as in part 1.

## 2. Weaknesses, ranked

G = genuine mathematical difference between formulations; A = accident of history.

| # | Weakness | Code evidence [C] | Concrete cost | G / A |
|---|---|---|---|---|
| W1 | The Schur-complement pencil S = D + C chi A^-1 chi^-1 B and its lambda-jets are coded twice and named nowhere | IL `evaluate_potential_form` `potential_qnm_mod.f90:1683-2115` (+ admission :914-951); displacement `evaluate_displacement_qnm` `displacement_qnm_mod.f90:653-961` (+ :482-641). Hand-coded twice: derivative recurrence (IL :1804-1842 with `subtract_metric_derivative` :1935; displacement :805-826 with `subtract_block_product`); chi Leibniz rule for sources (IL :1766-1772; displacement :561-566), projection (IL :1912-1919; displacement :620-631) and IL surface rows (:2022-2035, :2089-2114); derivative order fixed at 2 in both | Every pencil-level change is made twice: Hermite jets, and Taylor-2, which edits both callbacks (`il_taylor_cert.md`, caller table). Jets of order K > 2 (moments, higher Hermite multiplicity) would need a third and a fourth copy | G: IL node blocks have poles in lambda, so A' is applied in jet space; displacement A is exactly quadratic, so A1, A2 are assembled and B, C are affine. A: the Leibniz algebra, the storage of the forms (`rhs_terms`/`weak_terms` vs `rhs0`/`rhs1`/`c0`/`c1`), the argument conventions |
| W2 | Production, reference and test routes are fused in the evaluators and in the sampled-root driver | part 1, table 1.3; `evaluate_potential_qnm` has 21 dummies and three route flags (:899-911), production uses two of six paths; `evaluate_displacement_qnm` has 29 dummies; `sampled_qnm_roots` is 1218 lines with 23 contained procedures sharing host variables (`certify` sets `vector` :1163, `keep` reads it :1201) | The per-lambda production cost cannot be read from code (W3 sat there). The data flow of certification is implicit | G: the oracles of exact identities (pointwise vs form, band vs block LU) are worth keeping. A: the seed and radius rules and the dead floor slot (W6) are not oracles |
| W3 | The form route recomputes the full potential point at every fluid node in every evaluation, only to read s, margin and u^t | `potential_qnm_mod.f90:926-931`, :941-946 call `prepare_potential_point` (geometry :60, 4^4 vorticity loop :85-98, Q inverse :125-134 of `potential_closure_mod.f90`); only `point%s`, `point%margin`, `u(1)` are used. The stored `[u^t, kappa^2]` (:1529, :1603) give the same values, and the Cowling form branch already uses them (:922-924, :936-939) | [R] `il_math_study.md` 1.1: this row with node blocks and surface rows is 0.02 s per call, 1.1-1.4 %. [P] about 0.5 s of a 27-LU N1 survey | A |
| W4 | The Taylor jet of S at a cached frequency is stored in three fields with different validity rules | `qnm_mode_mod.f90:133-139`: `derivatives` written only while training (:787-790); `certification_derivative` (S') only with the truncation estimate (:791-794); `exact_step` (:785-786). Consumers: :1388, :1999-2002, :1144. The Taylor-2 candidate writes S', S'' into `derivatives` for certification too (`candidate-ab.patch:441-450`) and keeps `certification_derivative` | S' at a certification point can be stored twice. Each consumer has to know which producer filled which field. The order is fixed at 2 | A |
| W5 | The survey and root layer hosts the tensor-field diagnostics | `qnm_mode_mod.f90:2581-2718`; the imports :11-14 serve nothing else | The layer is not physics-free. It cannot be read, or tested, as root finding on a matrix function S(omega) with constant G | A |
| W6 | Dead floor-slot protocol | `measure_survey_floor` `admitted` is never passed (its only call is :1178, with `floor(1)`); the survey never asks for a positive slot; the displacement stencil-LU cache and its branch (`displacement_qnm_mod.f90:70-75`, :96, :669, :680-681, :752-753, :827, :1367-1381) serve only that slot. The presence of `trial_slot` (value 0) still marks a floor call (`test_qnm_band_survey.f90:507`, `potential_qnm_mod.f90:487`) | About 40 lines, plus a cache whose purpose (several trial sets at one omega on one LU) has no caller | A |
| W7 | The m = 0 fluid closure shared by the two gauges is owned by the Lorenz module, and its Euler rows sit in src/neutral | `dirac_qnm_mod.f90:18-20` imports 11 closure symbols from `displacement_qnm_mod`; `prepare_displacement_qnm` also builds the Lorenz operator form (:291-317); `axisymmetric_fluid_rows_mod` (src/neutral) is used by displacement :19-20 and Dirac :12. Precedent: trials, metric and continuation moved to src/perturbation (`records/perturbation_layout_2.md`) | Dirac depends on the module of the other gauge; the directory calls a shared closure "neutral" | A (order of development) |
| W8 | Small duplicated or repeated operations | (a) fluid-node predicate open-coded three times: `stationary_f_mode_mod.f90:126-129`, `potential_qnm_mod.f90:655-658`, `displacement_qnm_mod.f90:232-234` (comment "as solve_stationary_f_mode"); IL adds `e+p > 0, cs2 > 0` (:662) and displacement does not, so there are two definitions of the fluid set. (b) symmetric value tensor from the ten packed components: two loops (`potential_closure_mod.f90:169-171`, `displacement_qnm_mod.f90:373-376`) and one function (`dirac_qnm_mod.f90:682-691`); `qnm_metric_rows_mod.f90:44-53` also completes the derivatives, which is a different operation. (c) weak-form term duplicated to keep rounding: `potential_qnm_mod.f90:1171` and :1353 (comment :1341-1342). (d) wrappers kept for code generation: `qnm_tensor_grid_mod.f90:232-237`, :252-260, :299-319. (e) trial column layout recoded: `potential_qnm_mod.f90:39`, :298-300 (owner `trial_functions_mod.f90:13-14`). (f) lambda- and trial-independent angular matrices rebuilt ten times per `helicity_field_jets` call (`qnm_mode_mod.f90:2598-2599`), 3 nt calls per evaluation (:1799-1841). (g) lambda-free geometry and frame rebuilt for each of the four vacuum samples (`potential_qnm_mod.f90:1452-1454`, `qnm_tensor_grid_mod.f90:207-209`) | Small each. (c) and (d) exist only to keep bits | A (in a, the IL extra test may be intended: not ruled) |
| W9 | Run-defining constants live in code | n_mu = 8 twice (`potential_qnm_mod.f90:185`, `displacement_qnm_mod.f90:130`); band edges 0.3 (:40, :141) and 15 kHz (`analysis_mod.f90:363,367`, `miscellaneous_mod.f90:129`); rays (:162); trial ladders in three places (`qnm_mode_mod.f90:28-29`, `potential_qnm_mod.f90:37-38`, `dirac_qnm_mod.f90:29`) | The two angular resolutions can diverge silently. This conflicts with "every run-defining choice lives in the parameter file" unless the owner rules them design constants | owner to classify |
| W10 | Two output conventions | IL type `nonradial_mode_branch` (`potential_qnm_mod.f90:102-107`); m = 0 routes return eight loose arguments kept as globals (`miscellaneous_mod.f90:12-16`; `displacement_qnm_mod.f90:133-134`; `dirac_qnm_mod.f90:52-53`) | Printing code duplicated per family | A, cosmetic |

No finding shows the present code computing something wrong. One design point for the Taylor-2 lane is not a
present-code error: the pole distance its rule uses (`potential_qnm_mod.f90:527-541`) scans quadrature-node poles
with a nonzero V residue only. Grid-node poles (in A and B) and surface product points are not scanned. In
production that distance feeds only a diagnostic counter (`qnm_mode_mod.f90:1491-1493`). [H] With the 1e-3
fraction the omission is immaterial, since all node sets sample the same pole continuum. Unchecked.

## 3. What to keep as it is

| Keep | Why |
|---|---|
| `potential_closure_mod` | Pointwise closure, exact partial-fraction form of Q and admission in 248 lines. The pole form is what makes the IL coefficient form exact |
| `stationary_metric_mod`, `qnm_metric_rows_mod` | One body each for geometry, delta Ricci, stress and reduced rows, used by all three routes (and the neutral solver) |
| `qnm_tensor_grid_mod` as the single discretisation owner | One assembler for every caller with explicit seams (`matter_block`, `node_blocks_given`, `radial_block`, `projected_row`, `mixed_nodes`) |
| One block LU for every caller (`perturbation_grid_mod.f90:722-978`) | One-node layout landed for all callers; `sample_factor` reuses one factorisation for the S' and S'' solves. The real band LU stays as the neutral solver and as the reference in tests |
| The survey layer as one generic set of bodies over closure callbacks | Hermite-Loewner, AAA, window rule, certification and floor exist once for IL and displacement. A structural split of `sampled_qnm_roots` now would touch the code whose window flags flip under rounding-level changes (`qnm_window_flag_diagnosis.md`) and would gain nothing measurable |
| The two lambda-form strategies | Genuine (W1). The standing deferral of "precomputed sparse assembled terms" (`il_math_study_2.md` section 3: reopen when assembly exceeds 15 % of an evaluation after the mixed skip) stays closed: [P] 0.17 s of about 1.34 s, about 13 %, after the one-node LU ([R] study 1.1 and HANDOFF 2026-11-22) |
| Reference evaluators (IL pointwise, displacement non-affine, scalar band path) | Oracles of exact identities, gated at 1e-12. Precedent: the two closure-inverse bodies are kept on purpose with an equivalence bar |
| The +-m map and the Omega = 0 copy in the IL callbacks | A closure-level identity, implemented where the closure lives (`potential_qnm_mod.f90:207-212`, :479, :492-495) |
| The Dirac real pencil and its direct eigen-solve | Genuinely lambda-free elliptic responses (no radiation): every root from one solve, no survey |
| Three families, the separation from the neutral solver, global state in `para_mod`, Fortran 2003 | Owner rulings |

## 4. Target structure (minimal)

| Mathematical boundary | Owner after the plan | Kind of change | Step |
|---|---|---|---|
| GR pointwise formulation | `stationary_metric_mod`, `qnm_metric_rows_mod` (+ the tensor-value helper of W8b) | none / procedure | O4 |
| Closures | `potential_closure_mod`; `axisymmetric_fluid_rows_mod` moved to src/perturbation; Dirac rows stay in `dirac_qnm_mod` | directory move, no rename | O1 |
| Background and trial spaces | `perturbation_grid_mod`, `trial_functions_mod`, the closure setups | procedure (fluid predicate, trial-column layout) | O4, O6 |
| Lambda-structure of A, B, C, D | the closure modules (`prepare_potential_form`; Lorenz form and affine projection in `displacement_qnm_mod`); chi in `qnm_tensor_grid_mod` | naming: the same stage names in both | E5 |
| Discretisation, assembly, boundaries, field diagnostics | `qnm_tensor_grid_mod` (receives `helicity_field_jets`, `metric_jets_from_units`, `classify_qnm_root`) | module boundary | E1 |
| Linear algebra | `perturbation_grid_mod` (LU), `smallest_qnm_eigenvalue`, `real_generalized_eigenpairs` | none | — |
| Schur pencil and its jets | `evaluate_potential_form`; affine route of `evaluate_displacement_qnm` | procedure: one admission rule for the form route; route table in each header | E3, E5 |
| Survey, roots, certification | `qnm_mode_mod`, physics-free; one jet field per cache entry | module boundary + data layout | E1, E2, E4 |
| m = 0 fluid closure shared by the two gauges | `displacement_qnm_mod`: sections in the order closure, Lorenz evaluator, survey adapter, driver | ordering and naming only | O2 |
| Identification and output | closure node counts, `survey_result_modes`, the three `*_background_*` entries | optional: one result type | O5 |

The resulting dependency direction: tools <- perturbation (geometry, closures, trials, LU) <- qnm_tensor_grid <-
closures' evaluators -> qnm_mode (survey, which uses no physics module). The m = 0 fluid closure becomes a named
section that both gauges call.
