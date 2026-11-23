# QNM solvers: independent architectural review — 2026-11-22

Part 1 of 3 (map). [Part 2](qnm_architecture_review_2.md): weaknesses, what to keep, target structure.
[Part 3](qnm_architecture_review_3.md): plan, optimization opportunities, validation, what was not read.

Brief `~/.celephais/briefs/brief_qnm_arch_review_opus_20261122.md`. Reviewer: Opus, research and design only.
Base: detached `776296d` (dev). Dev may have moved since then because of the Taylor-2 and setup-guard lanes; this
record describes `776296d` only. No source, test, panel or CMake file was edited, nothing was built and nothing ran.
Labels: [C] read from code at the base, with `file:line`; [R] a number taken from a record (that record is cited,
not re-measured); [P] arithmetic on [R] numbers; [H] hypothesis. Paths are relative to the repository root.
In-flight work (Taylor-2 certification, `records/qnm/il_taylor_cert_evidence/candidate-ab.patch`; removal of
setup guards from `prepare_potential_form`) is reviewed as planned work. Line numbers in those regions are cited
only as they are at the base.

## Answer

The shared layers already follow the mathematics, and each shared operation has exactly one body: point geometry
and linearised Ricci, the reduced Lorenz rows, the helicity frame and node block, the jet-map assembly, the block
LU, and the survey, model and certification algorithms. The organisation stops following the mathematics inside
the two closure modules. There history has fused setup, the lambda-structure of the operators, two complete
evaluators (production and reference), survey state, test drivers and output. As a result the Schur-complement
pencil S(lambda) = D + C X A^-1 X^-1 B, which IL and m = 0 share, is not named anywhere and is coded twice.
Part of the duplication is genuinely mathematical (IL matter is rational in lambda, the displacement operator is
exactly quadratic); part is accidental (the Leibniz algebra of the phase, the cache layout, admission). The plan
is therefore small: three essential steps now (E1, E3, E5) and two after the Taylor-2 ruling (E2, E4), all
predicted byte-identical, plus optional cleanups. No rewrite is needed and no new module is proposed.

## 1. Current map

### 1.1 Modules, layers and responsibilities [C]

| Module (lines) | Mathematical layer | Responsibilities (major procedures) |
|---|---|---|
| `perturbation/stationary_metric_mod` (546) | GR pointwise formulation | `stationary_point` type, `prepare_point_geometry` :130, `circular_velocity` :118, `trace_reversed_stress` :459, `linearized_ricci` :480; neutral SF response `stationary_response` :208 |
| `qnm/qnm_metric_rows_mod` (150) | GR pointwise formulation | reduced rows dR - grad(a C_b) `evaluate_qnm_metric_rows` :21; `pure_gauge_metric` :90 (test only) |
| `qnm/potential/potential_closure_mod` (248) | IL92 closure | point + rest-space inverse Q, exact pole form `prepare_potential_point` :35; closure `evaluate_potential_closure` :148; admission `rigid_admission` :207 |
| `neutral/axisymmetric/axisymmetric_fluid_rows_mod` (288) | m = 0 Euler closure | fluid rows, local maps, potential-variation metric; used by displacement, Dirac and the neutral m = 0 solver |
| `perturbation/perturbation_grid_mod` (1018) | background, quadrature, linear algebra | grid `prepare_stationary_grid` :523, angular and radial matrices :621, :592, `field_jets` :982; quadrature :56, surface moments :142, `uniform_background_enthalpy` :126; real band LU `solve_band_system` :660 (neutral, tests); complex block LU `solve_block_system` :722, `factor_block_banded` :866, `apply_block_inverse` :908, `subtract_block_product` :846 |
| `perturbation/trial_functions_mod` (241) | trial spaces | Jacobi trials for m >= 2 and m = 0 `make_trial_functions` :22 (columns k outer, j inner :13-14) |
| `perturbation/f_mode_continuation_mod` (221) | linear algebra (real) | `real_generalized_eigenpairs` :148 (displacement Cowling fallback, Dirac); neutral overlap helpers |
| `qnm/qnm_tensor_grid_mod` (680) | discretisation, assembly, boundaries | `qnm_grid` :24, helicity powers, frame and components :52-133, outgoing phase chi :137-172, `qnm_node_block` :179, unknown layout and partition :233-281, `assemble_qnm_field_band` :323 (centre rows :447, outer sixth difference :459, jet map :472, mixed mask :474), `quadratic_block_terms` :590 (exact lambda^2 form + held-out guard), `quadratic_block_value` :645 |
| `qnm/qnm_mode_mod` (2719) | survey, roots, certification (+ tensor diagnostics) | `smallest_qnm_eigenvalue` :243 (QZ); Muller :339, Newton :397; `sampled_qnm_roots` :489-1706 (rules seed, window, radius, band; Hermite :1218, rational AAA :1511; `certify` :1126; cache `sample_survey_pencil` :696); `select_qnm_trial_set` :1733; `survey_qnm_band` :1763; floor :2017; model algebra :2069-2570; tensor diagnostics `helicity_field_jets` :2584, `metric_jets_from_units` :2616, `classify_qnm_root` :2633 |
| `qnm/qnm_survey_route_mod` (17) | configuration | translates the panel's `surrogate` into the Loewner/rational choice :9 |
| `qnm/potential/potential_qnm_mod` (2255) | IL closure: setup, lambda-forms, evaluation, survey adapter, output | properties entry `survey_nonradial_background` :227; two-sign survey :162; callbacks :381-614; setup `prepare_potential_qnm` :620, surface points :730, one-sided stencils :812; coefficient form `prepare_potential_form` :1366; evaluators `evaluate_potential_qnm` :847 (pointwise reference route :974-1025, :1032-1183) and `evaluate_potential_form` :1683; seeded driver `solve_potential_qnm` :2120 (test only) |
| `qnm/quasiradial/displacement_qnm_mod` (1450) | m = 0 fluid closure (shared with Dirac) + Lorenz evaluator + survey adapter | refusal and grid :112-131; properties entry :133; setup and Lorenz operator form `prepare_displacement_qnm` :183; closure points :337-480; affine lambda-forms `prepare_displacement_projection` :482, phase :538, projection :571-641; evaluator `evaluate_displacement_qnm` :653; `displacement_point` :1125; seeded driver :1191 (test only); callbacks :1269-1448 |
| `qnm/quasiradial/dirac_qnm_mod` (693) | Dirac-gauge m = 0 formulation and real eigen-solve | properties entry `dirac_background_modes` :52; `solve_dirac_qnm` :127; profiles (one lambda-free block solve) :249; pencil :412; rows :498; metric jets :589; trace :643 |
| `core/analysis_mod`, `core/miscellaneous_mod` | workflow and output | route choice Omega = 0 -> Dirac, else Lorenz (`analysis_mod.f90:362-370`); IL call `miscellaneous_mod.f90:129`; result globals :12-17; printing :149-162, :232-290 |

### 1.2 `use` graph (production modules; `precision_mod`, `neutral_result_mod`, `lapack_interfaces_mod`, `toolkit_mod` omitted) [C]

| Module | Uses |
|---|---|
| `qnm_metric_rows_mod` | `stationary_metric_mod` |
| `qnm_tensor_grid_mod` | `stationary_metric_mod`, `perturbation_grid_mod`, `qnm_metric_rows_mod` |
| `qnm_mode_mod` | `cheb_mod`, `spectral_hub_mod`; and, only for the tensor diagnostics :2581-2718, `stationary_metric_mod`, `perturbation_grid_mod`, `qnm_metric_rows_mod`, `qnm_tensor_grid_mod` (`qnm_mode_mod.f90:11-14`; no other line uses them) |
| `potential_closure_mod` | `stationary_metric_mod`, `qnm_metric_rows_mod` (pair constants) |
| `potential_qnm_mod` | `stationary_metric_mod`, `perturbation_grid_mod`, `trial_functions_mod`, `qnm_metric_rows_mod`, `qnm_tensor_grid_mod`, `qnm_mode_mod`, `qnm_survey_route_mod`, `potential_closure_mod`; procedure-local `para_mod`, `eos_mod`, `ad_mod` |
| `displacement_qnm_mod` | same shared set plus `f_mode_continuation_mod` and `axisymmetric_fluid_rows_mod` (src/neutral) |
| `dirac_qnm_mod` | `stationary_metric_mod`, `perturbation_grid_mod`, `f_mode_continuation_mod`, `axisymmetric_fluid_rows_mod`, `qnm_metric_rows_mod`, `qnm_tensor_grid_mod`, `qnm_mode_mod` (trial selection only), `displacement_qnm_mod` (11 closure symbols, `dirac_qnm_mod.f90:18-20`) |
| `analysis_mod` / `miscellaneous_mod` | `displacement_qnm_mod`, `dirac_qnm_mod` / `potential_qnm_mod` |

The graph has no cycle. Nothing in src/neutral uses src/qnm; the neutral solver shares only src/perturbation and its
own `axisymmetric_fluid_rows_mod`, and it keeps its own real band LU and its own assembly
(`stationary_f_mode_mod.f90:756`). This agrees with the owner's ruling on the three families.

### 1.3 Production reach versus test-only code inside production modules [C]

Production calls go from `miscellaneous_mod.f90:129` and `analysis_mod.f90:363,367` only. The table lists what
those calls never reach, verified by `rg` over src and tests.

| Item | Location | Reached by |
|---|---|---|
| IL pointwise evaluator (per-lambda closure assembly, `surface_rows`, `project_pointwise`, Lagrangian ratio) | `potential_qnm_mod.f90:974-1025`, :1032-1095, :1098-1183, :1201-1218 | tests (`coefficient_form=.false.`, `pointwise=.true.`, `incoming_phase`, Cowling with eigen-solve); the oracle of the form identity |
| displacement non-affine route (matter block per lambda, phased grid source, interpolation projection) | `displacement_qnm_mod.f90:756-759`, :764, :828-839, :867-893 | tests ("affine and pointwise survey pencils agree", `test_qnm_band_survey.f90:470`) |
| seeded root drivers, `newton_qnm_root`, `classify_qnm_root`, residual/Euler/baryon diagnostics | `potential_qnm_mod.f90:2120-2253`, `displacement_qnm_mod.f90:1191-1267`, `qnm_mode_mod.f90:397-452`, :2633-2718, `displacement_qnm_mod.f90:944-956`, :981-1115 | tests and record references (for example the exact-slope Newton reference roots of `il_batch1.md`) |
| `sampled_qnm_roots` rule 1 (seed) and rule 3 (radius) | `qnm_mode_mod.f90:571-601`, :663-684, :892-956 | `test_qnm_sampled_roots.f90:63-67,148,152` and the `sampled=` option of the seeded drivers |
| real 2N band output of the assembler | `qnm_tensor_grid_mod.f90:427-428`, :529-536, :556-560 | tests (`test_qnm_tensor_grid`, `test_qnm_block_sweep`: scalar band reference for the block LU) |
| floor evaluation on a non-selected trial set; displacement stencil-LU cache | `qnm_mode_mod.f90:2021,2034,2043` (`admitted`, never passed; only call :1178); `displacement_qnm_mod.f90:70-75`, :96, :669, :680-681, :752-753, :827, :1367-1381 | nothing: dead |
| wrong variants threaded through production signatures | `incoming_phase` (46 occurrences in src), `fixed_rotation`, `adiabatic_index`, `reversed_lapse` | tests |
| reflection check, `survey_potential_band`, `pure_gauge_metric` | `potential_qnm_mod.f90:133-158`, :342-379; `qnm_metric_rows_mod.f90:90` | tests |

Production identification is the node count only: classification (Lorenz and TT ratios), reduced residual, band
residual and Lagrangian ratio run only in the seeded drivers. The survey never calls them.

### 1.4 Traced flows, background to printed output [C]

Notation: lambda = i omega; u = h/chi on ten helicity fields; A(lambda) metric operator = jet map J of node blocks
N(lambda); B sources, C projection, D Cowling part, G Gram; S(lambda) = D + C chi A^-1 chi^-1 B (nt x nt).

**IL potential route (m = +-2, any Omega)**

| Stage | `file:line` | Mathematical operation |
|---|---|---|
| entry, refusals | `miscellaneous_mod.f90:129` -> `potential_qnm_mod.f90:227-256` | workflow |
| two signs; Omega = 0 copy | `potential_qnm_mod.f90:192-222`, :207-212 | identity S_-m = S_m at Omega = 0 |
| lower edge (rotating) | :321-340 | pole hull and clearance from the admission poles |
| trial set selection | `qnm_mode_mod.f90:1733-1754`, :1839-1849; `potential_qnm_mod.f90:381-451` (nested (6,1) :412-430) | Gram conditioning test; principal-submatrix identity |
| background on grid | `qnm_tensor_grid_mod.f90:34-48` -> `perturbation_grid_mod.f90:523-589` | regrid of the equilibrium, derivative matrices |
| fluid state, trials, quadrature | `potential_qnm_mod.f90:651-716`, :730-838 | EOS on nodes, trial jets at three node sets, surface-fitted quadrature, product points, Gram |
| lambda-structure | :1366-1679 (`quadratic_block_terms` on vacuum node blocks :1385; pole form at fluid nodes :1510-1566; weak maps at quadrature nodes :1594-1636; guard :1425) | N = N0 + l N1 + l^2 N2 + sum_k res_k/(s-p_k); B, C, D polynomial plus poles |
| samples | `qnm_mode_mod.f90:1218-1251` (9, refined to 17), cache :696-810 -> `potential_qnm_mod.f90:502-574` | Chebyshev-Lobatto sampling of S, S', S'' |
| admission | `potential_qnm_mod.f90:914-951` | s^2 outside [0, kappa^2] at every fluid node |
| node blocks and sources | :1722-1779, surface rows :1977-2087 | N(lambda), B(lambda)/chi, corrected surface moments |
| assembly | `qnm_tensor_grid_mod.f90:323-562` | A = J N: jet map, centre and outer rows, mixed mask |
| factorisation and solves | `perturbation_grid_mod.f90:722-843`, :866-978 | one-node block LU, rcond (`dlacn2`), U = A^-1 chi^-1 B |
| derivative chain | `potential_qnm_mod.f90:1804-1842`, :1935-1972 | U' = A^-1(B' - A'U), U'' = A^-1(B'' - 2A'U' - A''U), A' applied in jet space |
| projection | :1798-1803, :1856-1930 | S = D + chi C U and two lambda-derivatives (Leibniz with chi) |
| model, proposals | `qnm_mode_mod.f90:1369-1498`, :2340-2533, :2164-2330 | confluent AAA (Hermite-Loewner), barycentric spectrum, Muller polish on the model |
| certification | :1126-1189 | true LU with rcond; step mu/mu' <= 1e-10; corrected root; local floor retry :2017 |
| fallback | :1947-1968 -> :602-653 | Chebyshev window model, degree 6 -> 12 |
| identification | `potential_qnm_mod.f90:576-614`, :289-304; `qnm_mode_mod.f90:1994-2011`, :1709 | sign changes of V on pole and equator rays; dominant l; (6,1) sub-pencil shift; ordering |
| output | `miscellaneous_mod.f90:264-290` | "Non-radial modes" |

**m = 0 displacement route (Lorenz gauge, Omega > 0)**

| Stage | `file:line` | Mathematical operation |
|---|---|---|
| entry | `analysis_mod.f90:366-369` -> `displacement_qnm_mod.f90:133-175` | band [0.3, 15 kHz], rays [0.02, 0.6] i |
| setup | :183-290 (local maps :228-244 via `axisymmetric_fluid_rows_mod`; trials :246, :261; kinetic Gram :271-281) | fluid closure on grid and quadrature nodes |
| lambda-structure | :295-317 (`quadratic_block_terms` on the assembled operator :302, shared across trial sets), :482-536 | A = A0 + l A1 + l^2 A2 assembled; B = (b0 + l b1)/chi; C = chi (c0 + l c1); D = D0 + l^2 G |
| per omega | :761-762, :782-798, :805-826, :845-866 | A(l) by Horner, LU, U, U', U'' (assembled A' and A''), S by `zgemm` |
| Cowling exact part | :744, :845 | D0 + l^2 G, exactly quadratic (Hermite `quadratic_exact`, `qnm_mode_mod.f90:1409-1418`) |
| survey, certification | `qnm_mode_mod.f90:1763-2014` with `correct_model_step` | shared; rays on the imaginary axis for growing roots :1912-1924 |
| identification, output | `displacement_qnm_mod.f90:1430-1448`, :168-174; `miscellaneous_mod.f90:149-162`, :232-256 | sign changes of xi^r; growing root first |

**m = 0 Dirac route (maximal slicing and Dirac gauge, Omega = 0 in production)**

| Stage | `file:line` | Mathematical operation |
|---|---|---|
| entry, trial selection | `analysis_mod.f90:362-365` -> `dirac_qnm_mod.f90:52-101` | shared trial selection; setup = `prepare_displacement_qnm` without the Lorenz form :115 |
| elliptic responses | :249-408 (spherical: 3 fields, one ray; `assemble_qnm_metric_band` radial path :383; one block solve :387) | lambda-free linear solve for lapse, conformal factor and shift per trial |
| real pencil | :412-494 | K = D0 + responses, M = G + M_beta, projected with the displacement weak form |
| eigen-solve | :155-192 (`real_generalized_eigenpairs`) | every root at once: omega^2 real, omega = -i sqrt(-omega^2) when growing |
| output | same quasi-radial block | |

Production uses the meridional five-field path (:290-381) only for Omega != 0. The analysis dispatch never makes
that call (`analysis_mod.f90:362`), so it is reached only by tests (stage I) and its stage II is paused.
