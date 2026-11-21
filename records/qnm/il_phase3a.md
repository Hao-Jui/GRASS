# IL potential QNM band survey

_2026-11-21 · GRASS Release, GCC, Accelerate · detached base `9183322`_

## Implementation

Both IL bands use the landed rational survey, its window fallback, and the
relative Newton-step tolerance of `1e-10` with floors measured on demand.
A failed leaf retains its certified roots and records its endpoints. Any
incomplete leaf sets the branch status to `NEUTRAL_BRANCH_LOST`.
See `src/qnm/qnm_mode_mod.f90:940–1000,1292–1409`.

- D1. `survey_potential_band` accepts explicit bands and trial settings.
  The callbacks at `src/qnm/potential/potential_qnm_mod.f90:262–367` use
  `evaluate_potential_qnm` with the coefficient form. Certification asks
  for rcond. Samples and floor calls omit it. The closure forwards refusals
  and each LU count. The work report counts actual samples, certification
  calls and admission refusals, including calls in failed windows.
- D2. Spherical preferences `(8,1), (6,1)`; rotating preferences
  `(8,1), (6,1), (8,2)`. The shared selector picks the first finite Gram
  condition at or below `1e15` (`qnm_mode_mod.f90:1276–1302`). The
  landed Jacobi basis gave 12.3 and 38.4 for `(8,1)` and `(8,2)` at
  201×6 (`records/perturbation_layout_2.md:139–145`). The cost table
  identifies the sets actually prepared at 401×8.
- D3. The form stores the pole hull and clearance edges from every fluid
  grid and quadrature node. For each node the clearance edge uses the larger
  of the pole radius and κ + 0.02, converts by `node_lambda` and rounds
  outwards by eight spacings. `potential_frequency_hull` returns both
  bounds. The optional resolver supplies the side-specific lower edge after
  trial selection and uses 0.3 if that edge is nonpositive. On the admitted
  real axis the closure reports a margin of 1/|s|, a separate measurement.
  See `potential_qnm_mod.f90:186–220,934–958,966–970,1024–1028` and
  `potential_closure_mod.f90:205–229`.
- D4. The reflected callback sends −conjg(ω) to the shared signed
  setup and returns −conjg(S) and −conjg(μ). The real Gram and trial basis
  are common. The eigenvector in the returned pencil is the conjugated
  potential vector up to phase, with the same phase-aligned ray counts.
  The optional signed check compares the full pencil at a real point and
  an off-axis point before the reflected survey and supplies its independent
  setup for the G3 reconvergence. See `potential_qnm_mod.f90:129–184,222–260,308–367`.
- D5. The former harness operation reconstructs V on fluid nodes, aligns
  its phase at peak |V| and counts sign changes above the shared `1e-12`
  cutoff. Survey rows are pole then equator. An empty ray or zero profile
  yields −1. See `potential_qnm_mod.f90:370–395`, `qnm_mode_mod.f90:149–160`.
- D6. `survey_potential_background` returns the two positive-frequency
  lists in input-m, opposite-m order, with the bands, estimates, node counts,
  incomplete leaves, work and LU counts. It retains the candidate cache
  between sides. The entry uses positive frequencies in each signed list.
  It follows the potential solver's even sector for |m| = 2–5 on uniform
  backgrounds (`potential_qnm_mod.f90:151,290–293,397–423`).
  The optional lower-edge callback is the shared interface addition
  (`qnm_mode_mod.f90:99–105,1219–1251,1301–1310`).

## G1 · 201×6 sphere

`test_potential_qnm_survey` (`tests/CMakeLists.txt:127`) passed 10 checks.
`[1.2,5.2]` returned exactly
four roots, with no fallback or incomplete windows. Reference gaps use
the complex relative norm and the production pins in
[`qnm_algorithm_research.md` §3.3](qnm_algorithm_research.md#33-wide-band-roots-against-production-muller-m).
Three invalid bands (zero lower bound, equal bounds, NaN) returned empty
before a setup.

| Re ω | Im ω | Pole/equator nodes | Step estimate | Reference gap |
|---:|---:|:---:|---:|---:|
| 1.661712900308141 | 8.222057289751e-4 | 0/0 | 2.77409e-15 | 2.48612e-14 |
| 2.486314208725822 | 1.010625564502e-7 | 0/0 | 1.66348e-15 | 3.83629e-10 |
| 3.573783054087636 | 1.982827298551e-4 | 1/1 | 1.00375e-11 | 1.34421e-11 |
| 4.857828084908155 | 2.281383122400e-8 | 1/1 | 1.00047e-15 | 6.68917e-9 |

## G2 · 401×8 sphere

Both bands returned 11 roots. The maximum bidirectional match gap across
`[0.31,11.4]` was `9.210e-11` relative against `1e-8`. The lane-3 f-mode
was returned on both bands, about `2.84e-12` relative from its rounded pin.
The library default solver reconverged each survey root. The tables give
its status, whether it fell back to Muller, the relative frequency gap,
and the final pointwise diagnostics. P/E gives the pole/equator node counts.

### `[0.3,11.5]`

| Re ω | Im ω | P/E | Estimate | Relative gap | Status/Muller fallback | Reduced | Lorenz | TT | Margin |
|---:|---:|:---:|---:|---:|:---:|---:|---:|---:|---:|
| 1.661502057104 | 8.2010807700e-04 | 0/0 | 2.736e-14 | 2.733e-14 | 0/F | 1.333e-16 | 6.244e-04 | 7.323e-01 | 3.075e-01 |
| 2.486026767999 | 9.1923843691e-08 | 0/0 | 3.978e-15 | 3.933e-15 | 0/F | 1.526e-16 | 5.836e-04 | 5.781e-01 | 2.055e-01 |
| 3.573278896819 | 2.1508770170e-04 | 1/1 | 9.064e-15 | 9.086e-15 | 0/F | 1.601e-16 | 6.290e-04 | 7.898e-01 | 1.430e-01 |
| 4.857373590943 | 2.9952695406e-07 | 1/1 | 6.217e-16 | 5.873e-16 | 0/F | 1.578e-16 | 1.424e-03 | 5.640e-01 | 1.052e-01 |
| 5.379514283643 | 3.8039797841e-06 | 2/2 | 2.233e-15 | 2.261e-15 | 0/F | 7.717e-17 | 1.400e-03 | 1.575e-01 | 9.496e-02 |
| 6.788878969690 | 2.9294937463e-07 | 2/2 | 9.602e-16 | 9.324e-16 | 0/F | 1.174e-16 | 3.046e-03 | 4.958e-01 | 7.525e-02 |
| 7.128496201340 | -6.7805739801e-06 | 3/3 | 7.598e-16 | 7.627e-16 | 0/F | 7.812e-17 | 3.759e-03 | 7.271e-02 | 7.166e-02 |
| 8.583759670022 | 7.8238822371e-07 | 3/3 | 1.627e-16 | 2.184e-16 | 0/F | 1.810e-16 | 6.618e-03 | 3.316e-01 | 5.951e-02 |
| 8.839196900538 | 2.8349436974e-05 | 4/4 | 1.783e-15 | 1.819e-15 | 0/F | 1.633e-16 | 8.278e-03 | 1.234e-01 | 5.779e-02 |
| 10.318548250767 | -5.5931505614e-06 | 4/4 | 1.250e-16 | 1.735e-16 | 0/F | 2.111e-16 | 1.512e-02 | 3.041e-01 | 4.951e-02 |
| 10.526690748397 | -9.2972862381e-06 | 5/5 | 9.210e-11 | 9.210e-11 | 0/F | 1.223e-16 | 2.208e-02 | 1.769e-01 | 4.853e-02 |

### `[0.31,11.4]`

| Re ω | Im ω | P/E | Estimate | Relative gap | Status/Muller fallback | Reduced | Lorenz | TT | Margin |
|---:|---:|:---:|---:|---:|:---:|---:|---:|---:|---:|
| 1.661502057104 | 8.2010807700e-04 | 0/0 | 2.746e-14 | 2.740e-14 | 0/F | 9.338e-17 | 6.244e-04 | 7.323e-01 | 3.075e-01 |
| 2.486026767999 | 9.1923846863e-08 | 0/0 | 4.709e-15 | 4.723e-15 | 0/F | 1.555e-16 | 5.836e-04 | 5.781e-01 | 2.055e-01 |
| 3.573278896819 | 2.1508770169e-04 | 1/1 | 1.701e-14 | 1.704e-14 | 0/F | 1.738e-16 | 6.290e-04 | 7.898e-01 | 1.430e-01 |
| 4.857373590943 | 2.9952695369e-07 | 1/1 | 1.473e-15 | 1.438e-15 | 0/F | 1.030e-16 | 1.424e-03 | 5.640e-01 | 1.052e-01 |
| 5.379514283643 | 3.8039797915e-06 | 2/2 | 2.513e-15 | 2.525e-15 | 0/F | 8.457e-17 | 1.400e-03 | 1.575e-01 | 9.496e-02 |
| 6.788878969690 | 2.9294937516e-07 | 2/2 | 3.475e-16 | 3.928e-16 | 0/F | 1.011e-16 | 3.046e-03 | 4.958e-01 | 7.525e-02 |
| 7.128496201340 | -6.7805739846e-06 | 3/3 | 1.364e-15 | 1.383e-15 | 0/F | 1.533e-16 | 3.759e-03 | 7.271e-02 | 7.166e-02 |
| 8.583759670022 | 7.8238822296e-07 | 3/3 | 2.497e-17 | 8.886e-18 | 0/F | 1.474e-16 | 6.618e-03 | 3.316e-01 | 5.951e-02 |
| 8.839196900538 | 2.8349436976e-05 | 4/4 | 8.402e-16 | 8.626e-16 | 0/F | 7.591e-17 | 8.278e-03 | 1.234e-01 | 5.779e-02 |
| 10.318548251178 | -5.5933664223e-06 | 4/4 | 4.497e-11 | 4.497e-11 | 0/F | 2.233e-16 | 1.512e-02 | 3.041e-01 | 4.951e-02 |
| 10.526690748565 | -9.2982411021e-06 | 5/5 | 3.485e-16 | 3.753e-16 | 0/F | 1.517e-16 | 2.208e-02 | 1.769e-01 | 4.853e-02 |

All 22 checks returned status 0 without Muller. The maximum relative gaps
were `9.210e-11` and `4.497e-11`, against `1e-9`. The `10.526691` root
on the first band marginally passed the `1e-10` survey step threshold.

## G3 · 401×8, axis 0.88

`Omega_e = 0.584591771`. For `m=+2`, the pole hull was
`[-2.148548385125, -0.189818698534]` and the clearance edges were
`[-2.163643496147, -0.174723587513]`. The direct band used `0.3` and the
reflected band `2.163643496147` as lower edges. Upper edges were `11.5`.
The harness refused real corotation with status 6 and zero LU.
The full signed pencil gap was `2.420e-15` against `1e-12`, with zero Gram
gap, over one real and one complex probe.

The retrograde root matched `fullgr_qnm_lane5.md:123` to `4.25e-11`
relative. The prograde root was `1.079e-4` relative from the 201×8 pin
in `il_algorithm_research_2.md:64–66`, within the `1e-3` target.
Both branches fell back in window 1, `[0.3,1.7]` and
`[2.163643496147,3.330688059129]`. Each completed with zero admission
refusals and zero incomplete windows. Minimum coded margins were
`0.0393202` and `0.0482203`, respectively.

### Direct `m=+2`

| Re ω | Im ω | P/E | Estimate | Relative gap | Status/Muller fallback | Reduced | Lorenz | TT | Margin |
|---:|---:|:---:|---:|---:|:---:|---:|---:|---:|---:|
| 0.694027507469 | 8.7397388143e-06 | 0/0 | 1.408e-13 | 1.408e-13 | 0/F | 6.437e-17 | 9.721e-04 | 7.353e-01 | 2.674e-01 |
| 1.382020795686 | 3.7944506346e-07 | 0/1 | 1.679e-13 | 1.679e-13 | 0/F | 1.079e-16 | 1.424e-02 | 8.837e-01 | 1.953e-01 |
| 2.219809088671 | 3.1069394217e-05 | 1/1 | 9.495e-15 | 9.414e-15 | 0/F | 1.282e-16 | 9.957e-04 | 9.957e-01 | 1.470e-01 |
| 3.236652196024 | 2.0162745359e-07 | 0/2 | 2.136e-15 | 2.199e-15 | 0/F | 8.544e-17 | 1.083e-01 | 5.719e-01 | 1.131e-01 |
| 3.812326965231 | -2.6464289086e-06 | 2/2 | 1.829e-11 | 1.829e-11 | 0/F | 1.455e-16 | 1.630e-02 | 1.950e-01 | 1.000e-01 |
| 4.584442504154 | 2.6164028488e-07 | 1/3 | 8.932e-15 | 8.886e-15 | 0/F | 1.520e-16 | 1.246e-01 | 6.234e-01 | 8.658e-02 |
| 5.301087308915 | 1.3081330906e-05 | 2/3 | 2.432e-11 | 2.432e-11 | 0/F | 1.732e-16 | 1.932e-02 | 1.227e-01 | 7.699e-02 |
| 5.900067037307 | 1.1860479141e-06 | 3/3 | 5.531e-14 | 5.532e-14 | 0/F | 2.142e-16 | 7.284e-02 | 1.573e-01 | 7.047e-02 |
| 6.752636393964 | -3.2985491302e-06 | 2/4 | 3.903e-15 | 3.912e-15 | 0/F | 2.435e-16 | 1.562e-02 | 5.720e-02 | 6.288e-02 |
| 7.218279177468 | 5.0695953652e-07 | 3/4 | 4.691e-11 | 4.691e-11 | 0/F | 4.532e-16 | 7.539e-02 | 4.256e-01 | 5.939e-02 |
| 8.209045633468 | 1.0428391084e-05 | 3/5 | 3.466e-15 | 3.450e-15 | 0/F | 1.634e-16 | 2.656e-02 | 1.917e-01 | 5.312e-02 |
| 8.580045760442 | 1.1045654082e-06 | 4/5 | 1.748e-14 | 1.752e-14 | 0/F | 4.183e-16 | 6.585e-02 | 5.256e-01 | 5.110e-02 |
| 9.651420066192 | -5.9398071729e-06 | 3/6 | 4.711e-15 | 4.685e-15 | 0/F | 3.555e-16 | 2.910e-02 | 2.967e-01 | 4.604e-02 |
| 10.105666659957 | 1.2222840989e-05 | 5/6 | 9.836e-11 | 9.836e-11 | 0/F | 7.016e-16 | 8.350e-02 | 3.723e-01 | 4.418e-02 |
| 11.176473487031 | -2.9561939171e-05 | 5/7 | 2.735e-11 | 2.735e-11 | 0/F | 4.587e-16 | 8.477e-02 | 2.602e-01 | 4.035e-02 |

### Reflected `m=−2`

| Re ω | Im ω | P/E | Estimate | Relative gap | Status/Muller fallback | Reduced | Lorenz | TT | Margin |
|---:|---:|:---:|---:|---:|:---:|---:|---:|---:|---:|
| 2.288737304997 | 6.0567973589e-03 | 0/0 | 1.467e-14 | 4.252e-14 | 0/F | 1.269e-16 | 1.374e-03 | 7.402e-01 | 4.450e-01 |
| 3.378367471272 | 3.8279361580e-05 | 0/1 | 2.081e-15 | 4.471e-15 | 0/F | 1.596e-16 | 1.209e-02 | 4.678e-01 | 2.255e-01 |
| 4.257043073138 | 9.1271631471e-04 | 1/1 | 5.232e-15 | 3.784e-15 | 0/F | 1.140e-16 | 8.820e-04 | 6.497e-01 | 1.613e-01 |
| 5.397395134754 | 1.0939151126e-05 | 1/2 | 3.603e-16 | 1.676e-15 | 0/F | 1.499e-16 | 8.213e-02 | 3.838e-01 | 1.178e-01 |
| 5.932309091044 | 5.2936945718e-05 | 2/2 | 3.660e-15 | 1.801e-15 | 0/F | 1.666e-16 | 1.283e-02 | 3.905e-01 | 1.046e-01 |
| 6.777781982600 | 2.0544914469e-06 | 1/3 | 9.028e-11 | 9.028e-11 | 0/F | 2.729e-16 | 1.051e-01 | 6.639e-01 | 8.882e-02 |
| 7.450684679136 | -8.2668181725e-06 | 2/3 | 4.914e-11 | 4.914e-11 | 0/F | 1.034e-16 | 1.635e-02 | 1.010e-01 | 7.931e-02 |
| 8.091579921232 | 8.7950433563e-09 | 3/3 | 3.550e-15 | 8.812e-16 | 0/F | 2.377e-16 | 6.131e-02 | 4.205e-01 | 7.196e-02 |
| 8.913950314771 | 2.2339352907e-06 | 2/4 | 5.649e-15 | 4.323e-15 | 0/F | 2.202e-16 | 1.275e-02 | 6.684e-02 | 6.432e-02 |
| 9.410757983630 | 2.4442161578e-06 | 3/4 | 5.202e-12 | 5.205e-12 | 0/F | 2.834e-16 | 6.617e-02 | 1.729e-01 | 6.044e-02 |
| 10.375952431971 | -2.8181476447e-06 | 3/5 | 2.457e-11 | 2.458e-11 | 0/F | 6.957e-16 | 2.348e-02 | 9.020e-02 | 5.411e-02 |
| 10.760019919593 | 4.4320819864e-06 | 4/5 | 3.498e-15 | 1.428e-14 | 0/F | 4.477e-16 | 5.996e-02 | 1.126e-01 | 5.194e-02 |

All 27 checks returned status 0 without Muller. Maximum relative gaps were
`9.836e-11` and `9.028e-11`. The `10.105667` direct root and `6.777782`
reflected root marginally passed the `1e-10` survey step threshold.

## G4 · Work and cost

Calls from the survey exclude independent checks and final pointwise
reconvergence. Floor evaluations are counted separately. Times are
loaded-host seconds and branch wall includes any trial setup in that row.
The selected set was `(8,1)` throughout.

| Survey | Setups (wall s) | Gram cond. | Sample / certify / floor calls | Survey / floor LU | Fallback windows | Branch wall (s) |
|---|---:|---:|---:|---:|:---|---:|
| G1 | 1 (1.340) | 12.3334 | 33 / 7 / 0 | 40 / 0 | 0 | 11.389 |
| G2 `[0.3,11.5]` | 1 (3.616) | 12.3332 | 33 / 21 / 0 | 54 / 0 | 0 | 60.304 |
| G2 `[0.31,11.4]` | 1 (3.621) | 12.3332 | 33 / 21 / 0 | 54 / 0 | 0 | 60.626 |
| G3 direct | 1 (4.428) | 1112.04 | 43 / 24 / 0 | 67 / 0 | 1 | 75.832 |
| G3 reflected | 0 (reused) | 1112.04 | 41 / 20 / 0 | 61 / 0 | 1 | 64.417 |

| Process | Wall (s) | CPU (s) | Peak RSS (bytes) | Reconvergence calls (form / pointwise LU) |
|---|---:|---:|---:|---:|
| G1 CTest | 11.75 | 11.56 | 231800832 | 0 (0 / 0) |
| G2 `[0.3,11.5]` | 117.13 | 117.11 | 988545024 | 22 (11 / 11) |
| G2 `[0.31,11.4]` | 118.45 | 118.41 | 988364800 | 22 (11 / 11) |
| G3, both signs | 289.55 | 289.47 | 1218150400 | 54 (27 / 27) |
| G5, other ten CTest rows | 190.73 | 189.96 | 1428209664 | |

The independent G3 sign check added one setup (4.395 s), four evaluations
and four LU. The explicit corotation refusal added one call and zero LU.
The 401×8 survey walls less setup averaged 1.05–1.07 s per survey call.

## G5 · QNM tests and m=0 output

All 11 QNM CTest rows passed, including G1. Compared sentinel stdout
against `git archive 9183322` using the same commands. Every `diff -u`
was empty after `sed '/^DQNM_COST cpu s /d'` removed two CPU-time lines.

| Sentinel | Identical bytes |
|---|---:|
| `test_qnm_sampled_roots` | 3179 |
| `test_qnm_band_survey` | 2472 |
| `test_displacement_qnm` | 6113 |

## Reuse and call sites

`rg -n -i 'node.?count|sign.?chang|dgesvd|trial_slot|gram_condition|grid_poles|quad_poles|skip_rcond|factorizations' src/qnm src/perturbation src/neutral src/tool`

| Added or moved routine | Closest body and reuse |
|---|---|
| `survey_potential_band`, `survey_potential_background` | `survey_displacement_background` (`displacement_qnm_mod.f90:122`) delegates to the landed survey. IL returns the generic results directly for both bands. |
| `prepare_potential_survey_trial`, `evaluate_potential_survey_trial`, `count_potential_survey_nodes` | Displacement callbacks at `displacement_qnm_mod.f90:1077,1156,1200`. IL installs and evaluates its potential form, directly or through the signed map. It shares floor-slot routing. |
| `potential_qnm_node_counts`, `report_nodes` | Moved `ray_node_count` from `9183322:tests/qnm/test_potential_qnm.f90:811–822`. Displacement retains profile normalization and shares `sign_changes`. |
| `potential_frequency_hull`, `resolve_potential_survey_lower` | `node_lambda` (`potential_qnm_mod.f90:956`) converts stored node poles. `rigid_admission` (`potential_closure_mod.f90:207`) owns the diagnostic margin. |
| `check_potential_pencil_reflection` | `route_check` (`test_potential_qnm.f90:177`) compares form and pointwise pencils. The signed check uses the same evaluator and Frobenius comparison on independent signed forms. |
| `survey_trial_request`, `qnm_gram_condition`, `sign_changes` | Extracted from `9183322:displacement_qnm_mod.f90:1100–1105,1179–1180`, `:282–289` and `:1231–1242`, respectively. |
| `survey_report`, `report_survey_branch` | Uses the harness equilibrium setup (`test_potential_qnm.f90:608`) and library default via `root_at` (`:270`). |

- `sign_changes` callers are `displacement_qnm_mod.f90:823,1215` and `potential_qnm_mod.f90:392`. The IL harness reaches the latter via `test_potential_qnm.f90:126,906,929`.
- `qnm_gram_condition` callers are `displacement_qnm_mod.f90:283` and `potential_qnm_mod.f90:295`. Calls to `prepare_displacement_qnm` are at `displacement_qnm_mod.f90:1134`, `test_displacement_qnm.f90:132,272,273,317,322,327,331`, `test_m0_rotating_qnm.f90:132,206,211,217,221,226`, `test_qnm_band_survey.f90:149,322` and `test_qnm_sampled_roots.f90:74`.
- `survey_trial_request` callers are `displacement_qnm_mod.f90:1095,1170` and `potential_qnm_mod.f90:275,325`.
- `survey_qnm_band` callers are `potential_qnm_mod.f90:117,174`, `displacement_qnm_mod.f90:148` and `test_qnm_band_survey.f90:77,104,109,115,132,172,181,191,204,221,231,240,253`.
- `node_poles` callers are `potential_qnm_mod.f90:968,1026`. The hull query is used at `potential_qnm_mod.f90:212` and `test_potential_qnm.f90:353`.

Deferred scope includes projection-model work, imaginary-ray IL searches and a `solution_properties` print hook. Numerical coverage is the N=1 K=100 background at |m| = 2.

## Reproduction

Release commands were `cmake -B build -DCMAKE_BUILD_TYPE=Release` and `cmake --build build -j 2`. Runs used `/usr/bin/time -l`, `OMP_NUM_THREADS=1`, `VECLIB_MAXIMUM_THREADS=1`, `MallocLargeCache=0` and `/tmp/GRASS-suite.lock.d`, one job at a time. RSS cutoff was 10 GiB. Swap counters held at 32,672 in and 136,736 out.

The copied EOS and output directories satisfied the skipped CTest fixtures.

```sh
ctest --test-dir build -V -R '^test_potential_qnm_survey$' -FS '^(NeutralEOS|OutputDirs)$'
ctest --test-dir build -V -R '^test_(qnm_(pointwise|tensor_grid|block_sweep|sampled_roots|band_survey)|potential_qnm(_rotating)?|displacement_qnm|m0_rotating_qnm|quasiradial_block)$' -FS '^(NeutralEOS|OutputDirs)$'
```

For G2/G3 run `build/tests/test_potential_qnm <namelist> survey` with `SDIV=401, MDIV=21, n_mu=8, m_mode=2, equation_of_state='neutral_N1_K100', neutral_equilibrium_tol=1e-12, background_energy=2.0e15, survey_reconverge=.true.` and the bands and trial preferences above. Set `survey_axis=0.88` for G3.
