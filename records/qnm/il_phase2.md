# IL potential QNM solver, phase 2

Base `5115c27`. Release, N=1 and K=100, central energy density \(2.0\times10^{15}\) g cm⁻³, and `nt=18`.
Numerical gates use 401 × 8 except the two CI roots and the existing QNM rows. Walls are loaded-host
observations with one BLAS thread, measured inside the solver for root rows and with `/usr/bin/time -l`
for whole processes. The archived base and the lane used separate Release builds and the same EOS
table (MD5 `672a8a1fbbd060f0ac746c7d63fa1c2d`). Builds and runs held the shared suite lock.

## Implementation

- `src/qnm/potential/potential_qnm_mod.f90:165,223–245,768–936` returns optional `dS/dlambda` and
  `dmu/domega` on the outgoing coefficient-form route. The admission calls supply `ds/dlambda = -i u^t`.
  The differentiated vacuum block is `A1 + 2 lambda A2` at each node. Pole slopes augment it
  there and differentiate the RHS. The phase contributes `+phase B/chi` to the RHS and
  `-phase C Y` to the projection. Apply `A' U` directly to the six metric jets, including the
  centre phase row. The outer row is constant. The second RHS batch uses the same scales and block
  factors, with condition and residual estimates skipped. No second operator is assembled.
- `src/qnm/qnm_mode_mod.f90:143–195` selects `zggev('V','V')` for the optional left output and
  checks for tied smallest modulus on that route. The derivative is `i y^H S' x/(y^H G x)`
  at `src/qnm/potential/potential_qnm_mod.f90:354–377`. The ordinary eigensolver keeps `('N','V')`.
- `src/qnm/qnm_mode_mod.f90:282–350` takes one slope evaluation per Newton step and returns the
  updated iterate at the stopping tolerance or the existing stagnation floor. The potential driver
  `src/qnm/potential/potential_qnm_mod.f90:940–1061` starts at `start(1)`, records Newton's
  status and trace on fallback, and certifies the result with the pointwise call. Evaluations count
  attempted calls, including certification. The LU counts come from `solve_block_system`.
- `tests/qnm/test_potential_qnm.f90:264–334,769–805,827–953` exposes `root_driver`,
  `separate_m_setup` and `matched_admission`. With one setup, a physical negative-m predictor
  maps to `-conjg(omega)` in the positive-m setup. The return map also negates and
  conjugates \(\mu\), conjugates coefficients and swaps conjugated helicities in the metric.
  Admission margin, residuals, Lorenz and TT ratios, trial-magnitude ratios and node counts are invariant.
  The conjugate harness reuses an already certified result when the reflected seed maps back to it.
  R3 remains a reported extrapolation.
- The symbolic check `wolfram/verify_il_qnm_derivative.wls` returned six true identities under the
  Wolfram RSS watchdog. The independent derivation audit checked `src/qnm/potential/potential_closure_mod.f90`,
  the centre and outer rows, the weighted projection and the chain rule from \(\lambda\) to \(\omega\).

## Reuse and call sites

The search was `rg -ni 'newton|mu\*2.*half|step >= prev|smallest.*eigenvalue|quadratic_block_value|original\(b\)%diagonal|outgoing_phase' src/qnm src/perturbation src/neutral src/tool`.
`newton_qnm_root` is the new driver. The step in `qnm_mode_mod.f90:900` needs a sampled model; the new
one needs a callback supplying the exact derivative. `update_step_history` is extracted from the
existing Müller body and called by Müller, Newton and sample certification (`:268,326,902`).
`outgoing_phase_argument` is extracted from `outgoing_factor`. `quadratic_block_value` (`qnm_tensor_grid_mod.f90:542`)
evaluates the ordinary Horner form; the linear derivative consumes its already prepared coefficients
at a node. The residual product at `src/perturbation/perturbation_grid_mod.f90:413–420` acts on
assembled block rows. The derivative uses node jets and the existing `solve_block_system` inverse
instead. No second implementation of the factorization, inverse, phase or eigensolver was introduced.
`final_evaluation` lifts the existing pointwise path for both drivers. `tally_search` and
`report_work` count calls and report work from all paths. `mu_with_slope` adapts the evaluator
to the new callback. `reflect_result` (`test_potential_qnm.f90:307`) reuses `helicity_powers`
and `qnm_unknown_index` for the conjugated metric permutation. `report_matched_admission`
(`:794`) calls the same frequency evaluator as the real-projection report (`:779`).

| Body | Call sites in production and tests |
| --- | --- |
| `smallest_qnm_eigenvalue` | `qnm_mode_mod.f90:804,817,905`, `potential_qnm_mod.f90:360,371`, `displacement_qnm_mod.f90:744`, `test_qnm_sampled_roots.f90:147` |
| `muller_qnm_root` | `qnm_mode_mod.f90:829,832`, `potential_qnm_mod.f90:986`, `displacement_qnm_mod.f90:1037` |
| `newton_qnm_root` | `potential_qnm_mod.f90:968` |
| `outgoing_phase` | `qnm_tensor_grid_mod.f90:207,341`, `potential_qnm_mod.f90:856` |
| `outgoing_factor` | `potential_qnm_mod.f90:274,317,817,920`, `qnm_mode_mod.f90:1673`, `displacement_qnm_mod.f90:407,523,545,800,868` |
| `outgoing_phase_argument` | `qnm_tensor_grid_mod.f90:163`, `potential_qnm_mod.f90:826,923` |
| `evaluate_potential_form` | `potential_qnm_mod.f90:250,253` |
| `evaluate_potential_qnm` | `potential_qnm_mod.f90:997,1034,1044,1058`, `test_qnm_sampled_roots.f90:174`, `test_potential_qnm.f90:179,180,191–193,213,255,356,366,368,373,379,384,441,779,804,979,982` |
| `solve_potential_qnm` | `test_potential_qnm.f90:224,278,280,370`, `test_qnm_sampled_roots.f90:78,80,113` |
| `solve_block_system` (reused) | `potential_qnm_mod.f90:290,836,839,880`, `displacement_qnm_mod.f90:685`, `test_qnm_block_sweep.f90:60`, `test_qnm_band_survey.f90:379` |
| `quadratic_block_value` (reused) | `qnm_tensor_grid_mod.f90:522`, `potential_qnm_mod.f90:797`, `displacement_qnm_mod.f90:671`, `test_qnm_block_sweep.f90:96` |

The archived benchmark calls these bodies in `records/qnm/il_algorithm_evidence/il_bench_mod.f90:118,138,160,190,256,296,298,301,304,309,1003,1015,1059,1071,1129,1231,1294,1390,1400,1465,1490` and `il_bench.f90:92`.
## G0 baseline comparison

The 12 pointwise points use the phase-0 models and frequencies. The stream holds four frequency
and eigenvalue headers and 1,296 complex matrix entries per model, all in hexadecimal words.
The base and lane agree byte for byte in each `cmp scratch/base.<model>.hex scratch/final.<model>.hex`.
The SHA-256 values were as follows.

| Model | SHA-256 |
| --- | --- |
| Nonrotating m = +2 | `663ceb3c3f657ab1b48a5b6d57b753a56440390d7164b5ab7bae59ba9e3b7e13` |
| Axis 0.84, m = +2 | `3c8a2c1f619eb0f27e59998dbe283b6bafa116eebbcc88a9cb299d859d80c76e` |
| Axis 0.88, m = −2 | `5ae0fb725a6de68fd7c8e3161a991b8228b49e9552c12b1f446c89987be016ad` |

Both explicit Müller roots miss the printed-digit bar. Status was zero for all four solves.

| Harness | Base Re, Im | Phase 2 Re, Im | Iterations |
| --- | --- | --- | ---: |
| `ci` | 1.6617129003081E+00, 8.2220572897500E-04 | 1.6617129003081E+00, 8.2220572897371E-04 | 4 |
| `rotating_ci` | 1.4167773413677E+00, 3.4579449108791E-04 | 1.4167773413676E+00, 3.4579449109107E-04 | 5 |

Candidate causes were the phase expression and rounding in the ordinary weak-map reconstruction.
Restoring the original phase expression in a diagnostic build reproduced the lane's nonrotating
imaginary root digits. In a matched 201 × 6 axis-0.99 probe, setup terms and Gram, vacuum and
assembled blocks, RHS and scales, solutions and first-order jets agreed in binary. The first
difference was in the weak maps at `potential_qnm_mod.f90:898–901` (base `:784–786`), despite equal
terms, poles and multipliers. Maps differed at 664 of 1,206 nodes. The compiler generated different
vectorized code for this sum. The isolation builds did not recover both printed roots.
Keep the printed-digit bar and hold integration. The proposed next investigation is to reproduce
the base weak-map rounding in its ordinary form route, then rerun the two explicit Müller rows.

## G1 derivative at 401 × 8

| Model | Point | Gap at 1e-4 | Gap at 1e-5 | Ratio | Eigenvalue gaps at 1e-4, 1e-5 | Form, derivative, extra (s) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| nonrot | 1 | 9.84840E-09 | 1.37149E-10 | 71.81 | 5.04289E-09, 4.29096E-10 | 0.923, 1.072, 0.149 |
| nonrot | 2 | 9.84945E-09 | 1.62168E-10 | 60.74 | 4.95592E-09, 4.54707E-10 | 0.928, 1.075, 0.147 |
| nonrot | 3 | 9.86537E-09 | 1.60326E-10 | 61.53 | 4.91126E-09, 1.05019E-09 | 0.924, 1.075, 0.151 |
| nonrot | 4 | 9.83082E-09 | 1.34086E-10 | 73.32 | 4.70036E-09, 2.20896E-09 | 0.934, 1.094, 0.160 |
| plus084 | 1 | 1.41927E-09 | 3.69770E-10 | 3.84 | 1.64498E-09, 2.74289E-09 | 0.932, 1.084, 0.153 |
| plus084 | 2 | 1.44651E-09 | 3.02570E-10 | 4.78 | 1.43781E-09, 1.17155E-09 | 0.928, 1.079, 0.151 |
| plus084 | 3 | 1.38107E-09 | 3.32851E-10 | 4.15 | 2.17429E-09, 4.18805E-10 | 0.923, 1.080, 0.157 |
| plus084 | 4 | 1.50367E-09 | 3.70529E-10 | 4.06 | 2.28402E-09, 2.60780E-09 | 0.927, 1.070, 0.143 |
| minus088 | 1 | 2.11834E-07 | 2.13093E-09 | 99.41 | 6.84287E-09, 3.14477E-09 | 0.927, 1.086, 0.159 |
| minus088 | 2 | 1.86251E-07 | 1.88045E-09 | 99.05 | 7.01361E-09, 1.32587E-09 | 0.938, 1.100, 0.162 |
| minus088 | 3 | 3.57762E-07 | 3.61355E-09 | 99.01 | 7.80061E-09, 5.94585E-09 | 0.942, 1.091, 0.149 |
| minus088 | 4 | 1.25523E-07 | 1.27035E-09 | 98.81 | 6.34145E-09, 9.49164E-10 | 0.925, 1.072, 0.147 |

## G2 seeded roots at 401 × 8

| Model | Predictor offset | Relative root gap | Form LU | Pointwise LU | Evaluations | Solver wall (s) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| nonrot | 1.00000E-04 | 8.87687E-15 | 5 → 3 | 1 → 1 | 6 → 4 | 8.75 → 7.33 |
| nonrot | 1.00000E-03 | 4.26352E-14 | 5 → 3 | 1 → 1 | 6 → 4 | 8.73 → 7.33 |
| nonrot | 1.00000E-02 | 7.08485E-15 | 6 → 4 | 1 → 1 | 7 → 5 | 9.65 → 8.45 |
| nonrot | 3.00000E-02 | 3.44811E-14 | 7 → 4 | 1 → 1 | 8 → 5 | 10.58 → 8.40 |
| plus084 | 1.00000E-04 | 3.31480E-14 | 5 → 3 | 1 → 1 | 6 → 4 | 8.79 → 7.37 |
| plus084 | 1.00000E-03 | 3.74870E-14 | 5 → 3 | 1 → 1 | 6 → 4 | 8.80 → 7.39 |
| plus084 | 1.00000E-02 | 5.74695E-14 | 6 → 4 | 1 → 1 | 7 → 5 | 9.74 → 8.49 |
| plus084 | 3.00000E-02 | 6.90989E-15 | 7 → 4 | 1 → 1 | 8 → 5 | 10.65 → 8.38 |
| minus088 | 1.00000E-04 | 5.04539E-14 | 5 → 3 | 1 → 1 | 6 → 4 | 8.92 → 7.57 |
| minus088 | 1.00000E-03 | 9.23412E-15 | 5 → 3 | 1 → 1 | 6 → 4 | 8.95 → 7.54 |
| minus088 | 1.00000E-02 | 7.64035E-14 | 6 → 4 | 1 → 1 | 7 → 5 | 9.86 → 8.64 |
| minus088 | 3.00000E-02 | 1.14556E-14 | 7 → 4 | 1 → 1 | 8 → 5 | 10.82 → 8.56 |


The central frequencies were 1.6615 + 8.2e-4 i, 0.5158 + 1e-6 i and 2.289 + 6.06e-3 i,
in model order. The four multipliers were 1, 1.01 + 0.002 i, 0.97 and 1.05 − 0.01 i.
The pencil gaps at 1e-5 and the eigenvalue slope gaps meet the 1e-7 and 1e-6 bars at all 12 points.
The axis-0.84 ratios 3.84–4.78 miss 50–200. The two candidates were a missing derivative term and subtraction
roundoff in the ordinary pencil differences. The discriminating run at h = 1e-3, 3e-4, 1e-4,
1e-5, 1e-6 returned h² scaling down to 1e-4 (1e-3/1e-4 gap ratios 99.2–100.0)
and the gap grew to 2.74–4.54e-9 at 1e-6. That small-h rise attributes the miss to the finite
difference. The other eight ratios pass. One LU per ordinary or derivative evaluation.
Largest derivative premium 0.162 s, below 0.35 s. The existing CI-size check gave pencil
gaps 1.36e-10 and 1.24e-10 and eigenvalue gaps 3.33e-10 and 1.92e-9.

All 12 seeded pairs meet the 1e-10 relative root bar and the factorization bar, with zero fallback.
The largest root gap is 7.64e-14. Every solver wall includes one final pointwise evaluation.

## G3 continuation

Both 401 × 8 `rotating` runs used separate signed setups so the corresponding G4 arm could be reused.
The R1 offset from the pinned nonrotating reference is 2.83e-12. R3 is report-only (gap 1.276e-4).
The R5 exponents were 1.9685 and 1.0017 for both drivers.
The four `single` steps start from a cold spherical background and take the recorded predictor at
each requested axis ratio. Sources are `records/qnm/fullgr_qnm_lane5_evidence/g1.log:33` and
`continuation.log:436,711,777`. Differences in this table are scaled by the opening nonrotating
frequency. The evaluation count is the sum of form and pointwise counts on these steps.

| Axis, m | Root gap / opening modulus | Form LU | Solver wall (s) |
| --- | ---: | ---: | ---: |
| 1.000, +2 | 6.01e-14 | 5 → 2 | 8.6963 → 6.2856 |
| 0.998, +2 | 6.03e-14 | 7 → 4 | 10.6760 → 8.4961 |
| 0.998, −2 | 6.01e-14 | 7 → 4 | 10.7236 → 8.4684 |
| 0.995, +2 | 2.05e-16 | 6 → 3 | 9.6837 → 7.3553 |
| 0.995, −2 | 6.03e-14 | 6 → 3 | 9.8819 → 7.6167 |
| 0.990, +2 | 3.55e-16 | 5 → 3 | 8.6912 → 7.2333 |
| 0.990, −2 | 6.07e-14 | 5 → 3 | 8.9014 → 7.3923 |
| 0.980, +2 | 4.51e-16 | 5 → 3 | 8.7648 → 7.3854 |
| 0.980, −2 | 1.81e-16 | 5 → 3 | 8.7362 → 7.4171 |
| 0.960, +2 | 2.53e-16 | 6 → 3 | 9.7182 → 7.5210 |
| 0.960, −2 | 6.02e-16 | 5 → 3 | 8.8383 → 7.2336 |

One pointwise LU per root. Whole rotating wall 165.43 → 144.60 s, CPU 165.42 → 144.58 s.

| Rapid axis, m = +2 | Predictor (Re, Im) | Newton Re ω | Gap / opening modulus | Form LU | Solver wall (s) | Process wall (s) |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 0.96 | 1.1433556259, 1.1175878e-4 | 1.1433556259178 | 6.01e-14 | 5 → 1 | 8.8696 → 5.1364 | 14.45 → 10.72 |
| 0.84 | 0.5183716758940555, 8.373719509772274e-6 | 0.51583563164485 | 2.10e-16 | 6 → 3 | 9.6886 → 7.3624 | 15.25 → 12.94 |
| 0.72 | 0.07484714181293935, 5.437443405418820e-7 | 0.068867741392853 | 4.22e-15 | 7 → 4 | 10.5611 → 8.3985 | 16.08 → 13.92 |
| 0.68 | −0.04649443021474543, 1.131693178958644e-7 | −0.055687935528248 | 3.01e-15 | 7 → 4 | 10.6320 → 8.4434 | 16.12 → 13.95 |

The absolute gaps at 0.72 and 0.68 were 7.01e-15 and 5.00e-15. One pointwise LU per rapid root.
Sum of process walls 61.90 → 51.53 s, CPU 61.87 → 51.50 s.
All 15 G3 roots meet the 1e-9 bar without fallback. The default is Newton for an outgoing
coefficient-form search (`potential_qnm_mod.f90:961–969`), with Müller for pointwise searches
and as fallback. The sampled harness requests Müller explicitly for its reference at
`tests/qnm/test_qnm_sampled_roots.f90:78`.

## G4 shared signed setup

Used the same binary and the explicit Müller driver for both arms. Each matched-frequency pair
used the opening nonrotating seed and the local comoving zero on the negative branch. All five inward
band probes returned status 6 and an unset margin on both routes. The five admitted margins matched in
all 64 bits. At independently converged roots both printed margins and the admission decision match.

| Axis | Relative gap of m = −2 root | Root and real-projection margin on both routes | Form LU separate → shared | Solver wall separate → shared (s) |
| --- | ---: | ---: | ---: | ---: |
| 0.998 | 1.14e-15 | 0.3170 | 7 → 7 | 10.72 → 10.58 |
| 0.995 | 0 at printed precision | 0.3236 | 6 → 6 | 9.88 → 9.81 |
| 0.990 | 3.41e-15 | 0.3316 | 5 → 5 | 8.90 → 8.74 |
| 0.980 | 5.09e-14 | 0.3442 | 5 → 5 | 8.74 → 8.66 |
| 0.960 | 2.37e-15 | 0.3655 | 5 → 5 | 8.84 → 8.66 |

Both routes use one pointwise LU per root. Eleven setups become six, including the opening model.
Wall 165.43 → 142.51 s, CPU 165.42 → 142.49 s, including the matched probes and equilibria.

## G5 tests

`ctest --test-dir build -V -R '^(test_qnm_.*|test_potential_qnm(_rotating)?|test_displacement_qnm|test_m0_rotating_qnm|test_quasiradial_block|test_static_tide(_low_compactness)?)$'`.
Fourteen rows passed (ten QNM, two static tide, two fixtures). The 204 sentinel output lines
from displacement, band survey and both static-tide cases are byte-identical to the base when
only `DQNM_COST` and `STATIC_CPU_SECONDS` are removed. The suite took 196.50 s process wall,
195.60 s CPU and peaked at 1,428,078,592 bytes RSS, the largest measured job.
The standalone Newton checks exercised return of the updated iterate without a second callback,
refusal of zero and non-finite slopes, iteration limit, stagnation, a refused callback and zero tolerance.
The incoming-phase and Cowling requests with explicit Newton each reported status 1 and returned
successful pointwise Müller roots.

The full suite and explicit-driver gates ran before changing the default selection. After selecting
Newton, both default-root rows and the sampled comparison, with both fixtures, passed in 70.74 s.
The CI Newton roots were `1.6617129003081E+00 8.2220572897410E-04` and
`1.4167773413677E+00 3.4579449108822E-04`, with form LU counts 4 and 5 and one final
pointwise factorization each. `nm -an` and `otool -t -rv` comparisons of the potential object across
the default change showed 87,428 identical instruction bytes and 1,214 identical text relocations
before the solve entry, including both evaluators. The numeric constant sections matched.

## Reproduction and scope

The base was produced by `git archive 5115c27 | tar -x -C scratch/base_src`. Each tree used
`cmake -B build -DCMAKE_BUILD_TYPE=Release` and `cmake --build build -j 2` through the lock wrapper.
`bash scratch/run_models.sh base phase2_dump scratch/base_src` and the corresponding `final` command
generated the pointwise comparisons. `bash scratch/run_models.sh final phase2_gates .` ran G1–G2.
The explicit CI comparisons used `test_potential_qnm <namelist> ci` and `rotating_ci` with
`root_driver='muller'`. The ordinary form discriminators are under `scratch/`, with logs in
`scratch/logs/`. `bash scratch/run_sequences.sh rotating muller-separate newton-separate muller-shared`
and `bash scratch/run_sequences.sh single muller newton` ran the sets in G3–G4. These namelists
were copies of the rotating or rapid inputs, with driver and signed-setup choices as described above.

This phase did not add a derivative for the pointwise route or extend reflected continuation
into the library. The four commits remain on the detached worktree while the G0 bar is open.
