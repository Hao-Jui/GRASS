# QNM mixed-derivative assembly

2026-11-22. Base `2dba2f3b8f94430bc88c0d0525924021c6974dcc`. G1 passed with
the specified 10.5 exception. The owner authorized G3–G6 after the G2 miss. G3 displacement needs a ruling.

## Call sites and mask contract

Call search on this tree used `rg -n 'call .*assemble_qnm_(field|metric)_band' src tests records`.
Archived patch and instrument templates are documentation.

| Caller | Call site | Mask |
|---|---|---|
| IL pointwise | `src/qnm/potential/potential_qnm_mod.f90:1005–1007` | Surface support |
| IL coefficient form | `src/qnm/potential/potential_qnm_mod.f90:1776–1778` | Surface support |
| Displacement coefficient blocks | `src/qnm/quasiradial/displacement_qnm_mod.f90:331–332` | All false |
| Displacement pointwise | `src/qnm/quasiradial/displacement_qnm_mod.f90:791–793` | All false |
| Meridional Dirac | `src/qnm/quasiradial/dirac_qnm_mod.f90:379–381` | Absent |
| Radial Dirac, via metric wrapper | `src/qnm/quasiradial/dirac_qnm_mod.f90:383–384` | Absent, radial blocks |
| Metric wrapper to field assembler | `src/qnm/qnm_tensor_grid_mod.f90:322–323` | Absent |
| Tensor grid tests via metric wrapper | `tests/qnm/test_qnm_tensor_grid.f90:149,175,177,198,221,249` | Absent |
| Tensor grid test, direct | `tests/qnm/test_qnm_tensor_grid.f90:572,574,583,590` | Absent, support, all false, wrong shape |
| Block sweep tests via metric wrapper | `tests/qnm/test_qnm_block_sweep.f90:42,44,91,97,145,148` | Absent |
| Archived IL bench via metric wrapper | `records/qnm/il_algorithm_evidence/il_bench_mod.f90:133,289,318,919` | Absent |

- The reduced W2 principal part has mixed coefficient proportional to `g^(rθ)=0` for all ten rows.
  See `src/perturbation/stationary_metric_mod.f90:162,189–191,514–534`,
  `src/qnm/qnm_metric_rows_mod.f90:54–72` and the 38 existing checks in [the identity record](il_mixed_identity.md#symbolic-check-and-dispatcher-result).
- IL pointwise stress depends on the metric value and first jets. A pure jet 5 supplies neither in
  `qnm_tensor_grid_mod.f90:149–157,702–707` and `potential_qnm_mod.f90:1305–1334`.
  Coefficient-form bulk matter writes jets 1–3 in `potential_qnm_mod.f90:1740–1744`.
  Both surface writers set the mask on the same loop bounds as their jet 5 writes
  (`potential_qnm_mod.f90:1035–1038,1079–1086,1988–1991,2063–2072`).
  Their sole bounds source is `src/perturbation/perturbation_grid_mod.f90:228–236`,
  max(2, b−7) through min(n_s−1, c+6) per ray, copied at `potential_qnm_mod.f90:747–748`.
- Displacement matter writes jet 1 only. Surface density moments feed the RHS (`displacement_qnm_mod.f90:364–381,399–442`).
- Meridional Dirac retains the mixed shift in interior radial momentum
  (`dirac_qnm_mod.f90:297–342,569–582,625–638`). Radial Dirac exits through the radial-block
  route before the tensor stencil (`qnm_tensor_grid_mod.f90:430–445`).
- The assembler drops the mixed product in both ordinary and projected rows with a false mask
  (`qnm_tensor_grid_mod.f90:475–520`). Absent masks use the six-term sum. Exact support and the coefficient identity define the mask.
- Functions added — none. The call search above found `assemble_qnm_field_band` at
  `qnm_tensor_grid_mod.f90:328` as the common existing stencil body. The CI check extends
  `check_angular` at `tests/qnm/test_qnm_tensor_grid.f90:503`.

## Gates

Pencils used 401 × 8, MDIV 41, m = 2 and Im ω = 1e-4 Re ω. Gaps use the entrywise max norm relative to base.
Full values and statuses are in [G1.log](il_mixed_skip_evidence/G1.log) and [G2.log](il_mixed_skip_evidence/G2.log).

| G1 model | Re ω | Coefficient gap | Pointwise gap |
|---|---:|---:|---:|
| N1 sphere | 1.2 | 3.9761e-17 | 7.9520e-17 |
| N1 sphere | 3.5 | 6.0400e-17 | 6.0394e-17 |
| N1 sphere | 10.5 | 6.1631e-15 | 4.7765e-15 |
| MPA1 axis 0.88 | 0.6 | 1.0346e-16 | 1.0346e-16 |
| MPA1 axis 0.88 | 3.5 | 1.0033e-15 | 5.1016e-16 |
| MPA1 axis 0.88 | 10.5 | 1.1034e-13 | 2.1648e-13 |
| MPA1 axis 0.88 | −2.0 | 1.5608e-16 | 7.8027e-17 |

G1 passed. Only the two MPA1 10.5 entries used the allowed 5e-13 bar.
G2 forced both IL support writers to leave the mask false in one scratch module. For
MPA1 the maxima were 5.6937e-11 coefficient and 5.6895e-11 pointwise, both at 10.5.
The owner's ruling was “registered bar > 1e-9 missed; wrong mask moves the pencil by 5.69e-11, 263 times the correct-mask gap”.
The bar was an estimate. The measured discrimination was sufficient to continue.
G2 used two launches of the same scratch variant, with each path and frequency measured once.

| G3 model and sign | Roots base → new | Class changes | Max relative Re | Max absolute Im | Max relative complex / bar |
|---|---:|---:|---:|---:|---:|
| N1 sphere m = 2 | 11 → 11 | 0 | 7.217e-14 | 4.122e-15 | 7.217e-14 / 1e-11 |
| MPA1 axis 0.88 m = 2 | 10 → 10 | 0 | 2.190e-14 | 1.263e-12 | 2.018e-13 / 1e-11 |
| MPA1 axis 0.88 m = −2 | 8 → 8 | 0 | 2.091e-14 | 3.162e-13 | 3.118e-14 / 1e-11 |
| N1 axis 0.80 displacement | 32 → 32 | 0 | 9.579e-11 | 5.170e-10 | 1.098e-10 / 1e-10 |

G3 used the m = 0 production upper bound 15 kHz (`src/core/analysis_mod.f90:367`).
Displacement returned status 5 on both builds. Incomplete windows went from 1 to 2.
The added window was [3.1091339849, 4.5137009774]. Root pairs and observed classes are in [G3.log](il_mixed_skip_evidence/G3.log).
G4's axis 0.80 meridional `DIRAC_F` row was byte-identical. [G4.log](il_mixed_skip_evidence/G4.log)

| G5 survey, loaded host | LU count base → new | Assembly s/LU base → new | Survey wall s base → new | Process CPU s base → new |
|---|---:|---:|---:|---:|
| N1 sphere | 27 → 27 | 0.33790 → 0.14467 | 55.68 → 49.14 | 55.75 → 49.27 |
| MPA1 axis 0.88, both signs | 52 → 52 | 0.31956 → 0.14916 | 99.63 → 99.70 | 100.91 → 99.59 |
| N1 axis 0.80 displacement | 93 → 93 | 0.05303 → 0.04345 | 170.39 → 160.96 | 169.93 → 160.96 |

The scratch timer wrapped Release object symbols and verified their text bytes after renaming.
Displacement assembled four times per survey, 1.233 → 1.010 s per call.
MPA1 wall is the sum of the signed branch walls. The measured survey omitted the optional independent reflection probe.
MPA1 survey wall changed by +0.07 s on this run. [G5.log](il_mixed_skip_evidence/G5.log)

G6 passed 22/22 entries (the 21 existing rows, including the output fixture, and the rebuilt tensor-grid test).
Base passed 3/3 sentinel entries. Both sentinels were byte-identical. [Final CTest](il_mixed_skip_evidence/G6-final.log), [base CTest](il_mixed_skip_evidence/G6-base.log), [sentinels](il_mixed_skip_evidence/G6-sentinels.log)
G6 CI relative band difference was 5.742001079572047e-4 with wrong mask and 2.084846055094296e-17 with support mask (1e-13 bar).

## Pins and ruling

| Row | Old | New | Bar | Proposed ruling |
|---|---:|---:|---:|---|
| G2 worst wrong-mask relative gap | Zero self-comparison | 5.6937e-11 | >1e-9 at one point | Registered bar missed. Owner authorized G3–G6. |
| G3 displacement class 4/6 near 9.63086 | 9.63085878378773 − 1.21759263837159e-5 i | 9.63085878471023 − 1.21764433563367e-5 i | 1e-10 relative | 1.098e-10 misses by 9.8%. Retain the bar and hold the displacement skip. |

Pin edits and tolerance edits — none. The checked CTest pin measurements had over 10% margin. [Pin measurements](il_mixed_skip_evidence/pin-margins.log)

## Resources and evidence

- Base source from `git archive 2dba2f3` into `scratch/base_src`. Each tree used
  `cp tests/CI/para_panel.f90 src/para_panel.f90`, `cmake -B build -DCMAKE_BUILD_TYPE=Release`
  and `cmake --build build -j 2 --target …`. Build walls on the loaded host were
  42.36 → 47.53 s, CPU 60.90 → 66.73 s, peak RSS 524,926,976 → 526,958,592 B.
- Builds and runs were serial under `/tmp/GRASS-suite.lock.d`, with
  `OMP_NUM_THREADS=1`, `VECLIB_MAXIMUM_THREADS=1`, and a 10 GiB tree watchdog.
  Pencil peak was 709,033,984 B. Survey peak was 2,193,899,520 B. Timed processes reported zero swaps.
  Base / final CTest wall was 64.59 / 411.59 s, CPU 64.13 / 409.35 s and peak RSS 114,933,760 / 1,041,186,816 B.
  Commands, estimates and `/usr/bin/time -l` output are in [resources.log](il_mixed_skip_evidence/resources.log).
- The scratch pencil probe adapted `il_math_study_evidence/il_study.f90:1–104,230–247` and its
  `n1_401_sphere_three.nml` and `mpa1_401_axis088_four.nml`. Study inputs and pencil scales
  are in [pencils.log](il_mixed_skip_evidence/pencils.log). Drivers and dumps are in untracked
  `scratch/driver` and `scratch/logs`. The wrong-mask object exists only there.
- Scope excludes the full suite, a quiet-host repeat and a fresh symbolic check.

## Displacement mixed-coefficient check

N1 axis 0.80, 401 × 8, MDIV 41, G3 equilibrium and trials (5, 2). The scratch interposer toggled the mask in one binary using the byte-checked Release assembler. The probe used the outgoing phase for both routes.
IL N1 sphere at 3.5 reproduced the G1 coefficient gap of 6.04e-17. Jet 5 peaked at 9.97e-8 node-relative on the 112 support nodes and 4.75e-17 off support.
The same-binary IL gap was 6.04012e-17. Its absent-mask result differed from the saved base by 1.51e-17 relative.
The table gives global / worst-row relative gaps for the unscaled complex band and projected pencil, with mask-absent denominators. Source gives global / maximum node-relative jet 5 of vacuum plus matter. The Gram was identical in both norms.
Only the first frequency has Im ω = −1.2176e-5. The rest use Im ω = 1e-4 Re ω.

| Re ω | Band, coefficient | Band, pointwise | Pencil, coefficient | Pencil, pointwise | Source jet 5 |
|---|---:|---:|---:|---:|---:|
| 9.63085878 | 2.25e-15 / 5.90e-15 | 1.22e-16 / 4.22e-16 | 1.56e-13 / 3.33e-13 | 9.03e-14 / 3.31e-13 | 8.80e-21 / 5.30e-17 |
| 3.2 | 2.48e-16 / 6.48e-16 | 1.22e-16 / 4.22e-16 | 3.01e-15 / 8.01e-14 | 2.93e-15 / 8.26e-14 | 8.80e-21 / 1.46e-16 |
| 3.8 | 3.46e-16 / 9.04e-16 | 1.22e-16 / 4.22e-16 | 2.09e-14 / 2.12e-12 | 2.45e-14 / 2.48e-12 | 8.80e-21 / 1.45e-16 |
| 4.4 | 4.92e-16 / 1.29e-15 | 1.22e-16 / 4.22e-16 | 6.44e-14 / 2.70e-13 | 1.47e-14 / 2.22e-13 | 8.80e-21 / 1.30e-16 |
| 0.39175 | 1.22e-16 / 4.22e-16 | 1.22e-16 / 4.22e-16 | 1.58e-15 / 2.41e-14 | 2.64e-16 / 8.88e-15 | 8.80e-21 / 2.19e-16 |
| 1.2 | 1.22e-16 / 4.22e-16 | 1.22e-16 / 4.22e-16 | 5.44e-16 / 8.60e-15 | 8.48e-16 / 2.22e-14 | 8.80e-21 / 1.75e-16 |

The pointwise bands and all four raw coefficient assemblies peak row-relative at (i,j,field) = (3,5,3), the axial diagonal row. The coefficient bands evaluated at the first four frequencies peak at (2,3,10), the minus spin-2 row, and the last two at (3,5,3).
The evidence gives six jet magnitudes at each worst row and at its most-changed column, in the order value, r, θ, rr, rθ, θθ. For evaluated coefficient bands these are the underlying node coefficients at that frequency.
The source absolute maximum was 5.0440e-13 in vacuum at (2,3), row 3, input field 1, on both routes and all samples. The matter jet was exactly zero. Raw coefficient-sampling bands peaked at 1.22e-16 global and 4.22e-16 row-relative.
The registered rule yields no interpretation. Source ratios were at rounding and bands were below 1e-13. Pencil row ratios exceeded 1e-13 at 9.63085878, 3.8 and 4.4, and the coefficient pencil also exceeded it globally at 9.63085878.

Both runs certified the moved root with at_floor = false. Estimates were 8.848462e-11 base and 6.137864e-11 final versus 1e-10. Per-root calls were not saved. The floor flag follows the estimate test in `src/qnm/qnm_mode_mod.f90:1151–1157`.
Final marked [3.1091339849, 4.5137009774] incomplete. Base left it complete. Both retained the two roots in that interval. Both survey reports had status 5 (NEUTRAL_BRANCH_LOST), which is set when any window is incomplete (`qnm_mode_mod.f90:1929`).
The historical output records the endpoints only. The per-window trigger cannot be recovered from the Boolean flag (`qnm_mode_mod.f90:1294–1317,1333,1894–1896`).
The displacement probe used 65.39 s wall and peaked at 2,862,186,496 B RSS. No survey was repeated. [Probe and G3 excerpts](il_mixed_skip_evidence/mixed-diagnosis.log), [commands and resources](il_mixed_skip_evidence/mixed-diagnosis-resources.log)
