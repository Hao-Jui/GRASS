# IL potential QNM solver: mathematical optimisation study — part 2

[Part 1](il_math_study.md): scope, cost map, ranking table, proposals 1-3. Labels and models as there.

## 2. Ranked proposals, continued

### 2.4 Proposal 4 — the mixed-derivative products are roundoff off the surface support

Observation [C]: the jet map adds, for every pair of another ray and another radius, the product
block(:,:,5) Dr(i,ii) Dt(j,jj) (`qnm_tensor_grid_mod.f90:486-491`). That is 42 of the 56 (radius, ray) pairs of a
node, 75 % of the `add_entry` calls. The only source of a mixed jet is the surface package
(`potential_qnm_mod.f90:2040`, first moment of the theta jet on support rows).

Measured [M], one assembly each (`fill_*.log`, `jet5_*.log`):

| | N1 sphere | MPA1 axis 0.88 |
|---|---:|---:|
| nodes whose mixed block exceeds 1e-14 of the node block | 73 of 3192, radial index >= 198 | 130 of 3192, radial index >= 179 |
| mixed block at the outermost node, relative | 1.6e-19 | 4.8e-19 |
| stored entries that are exactly nonzero | 9.09e6 of 23.2e6 (39 %) | 12.70e6 (55 %) |
| stored entries above 1e-13 of the block's diagonal maximum | 1.09e6 (4.7 %) | 3.05e6 (13.1 %) |
| largest row count of an upper block: exact / above 1e-13 | 177 / 27 | 240 / 156 |
| pencil with the products skipped at roundoff nodes vs full, relative | 5.0e-17, 1.0e-16, 1.0e-14 | 1.1e-16, 1.5e-15, 1.4e-13, 1.9e-16 |
| jet-map loop per assembly, s | 0.27-0.29 -> 0.10-0.15 | 0.26-0.31 -> 0.11 |
| assembly per LU, s | 0.34 -> 0.17-0.18 | 0.32-0.39 -> 0.17-0.18 |

Frequencies: 1.2, 3.5, 10.5 (sphere) and 0.6, 3.5, 10.5, -2.0 (MPA1), Im omega = 1e-4 omega. The 1e-14 and 1.4e-13
entries sit at omega = 10.5, where two true evaluations already differ at 1e-13 (section 2.3).

- Mechanism [H for the identity, M for its size]: the reduced rows have principal part proportional to
  g^{cd} d_c d_d and the background has g^{r theta} = 0, so the coefficient of d_r d_theta vanishes in vacuum and
  in the matter block (which carries jets 1-3 only, `potential_qnm_mod.f90:1711-1714`). No symbolic check was run;
  W2 of `il_surface_package_design.md` covers the d_r^2 coefficient only.
- Saving [M]: 0.16 s per LU, about 10 % of an evaluation: 4.3 of 55.2 s on the N1 survey (8 %), 16.6 of 158 s
  on MPA1 (10.5 %), 0.64 of 6.5 s on a seeded root (10 %).
- Side effect: the off-diagonal blocks become what the earlier record assumed (`il_algorithm_research.md:118`,
  "cross stencil"): at most 30 entries per row away from the surface support. That statement is false for the
  stored blocks today and false on rotating surface rows in any case (156 entries per row).
- Correctness condition: skip only where the mixed block is identically zero by construction (all nodes outside
  `surface_first:surface_last`), not by a threshold as in this test.
- Im(omega): no effect above rounding (pencil gap at the reproducibility level).
- Existing body: `assemble_qnm_field_band` (`qnm_tensor_grid_mod.f90:327`), shared with the m = 0 displacement
  closure and the Dirac route. A caller-supplied mask or a test on the node block; no new function.
- Validation test: pencil gap <= 1e-13 at eight frequencies on three models; m = 0 survey parity within its bar
  (it sits at 9.4e-11 of 1e-10, so this change may need a re-pin). Wrong variant that must fail: skip on the
  support rows too, MPA1 axis 0.88. Not run.
- Falsifier: a pencil gap above the reproducibility level. Checked at seven points: none.

### 2.5 Proposal 5 — return the corrected root, not the evaluated point

Observation [C]: `certify` accepts when the step estimate is <= 1e-10 and returns `omega`, the point it
evaluated; the step is not applied (`qnm_mode_mod.f90:1093-1097`).

Measured [M], N1 sphere, survey roots against exact-slope Newton references (`taylor_n1_sphere.log`):

| root | Im omega | calls | relative gap in Re | absolute gap in Im | gap / Im |
|---:|---:|---:|---:|---:|---:|
| 4.857381 (l = 4 p1) | 3.592e-7 | 1 | 2.3e-12 | 5.1e-12 | 1.4e-5 |
| 7.128529 | 5.398e-8 | 1 | 8.4e-12 | 2.6e-11 | 4.8e-4 |
| 10.526808 | -3.012e-7 | 1 | 5.4e-12 | 7.9e-11 | 2.6e-4 |
| the other eight | \|Im\| 3.4e-8 .. 8.2e-4 | 2 (one of them 1) | <= 1.0e-14 | <= 1.1e-14 | <= 5.7e-8 |

- The stop rule alone leaves weakly damped modes with a damping error of 1e-5 .. 5e-4; two survey settings of the
  same star then disagree in Im at 4.5e-10 absolute (MPA1, section 2.2).
- Proposal: return omega - mu/mu' with the exact slope y^H S' x / y^H G x of the evaluation just made (the
  Hermite-route call already holds S'), or the Taylor-pencil root of proposal 3. No extra evaluation.
- Rounding is not the limit: the Cowling pencil is exactly real at real omega (|Im D|/|D| <= 1.3e-18 at eight
  frequencies, sphere and MPA1 0.88), so Im S comes from the metric part alone and the references above
  reproduce Im to 6e-15 absolute below omega = 9. What remains is discretisation, outside this study.
- Existing body: `certify`; the slope expression exists at `potential_qnm_mod.f90:1151-1157`.
- Validation test: N1 sphere survey: every root within 1e-13 absolute in Im of the exact-slope reference.
  Wrong variant: the model finite-difference slope in place of the exact one must miss that bar on a one-call root.
  Not run.

### 2.6 Proposal 6 — degree guards on a subsample of nodes

Counted from code [C], timed by stage [M]:
- vacuum terms: four passes over all nodes, of which the held-out pass at (1+i)/2 is a guard with all six jets
  (`qnm_tensor_grid_mod.f90:628`; passes cost 6 + 3 + 1 + 6 jet evaluations, `potential_qnm_mod.f90:1411-1413`):
  6/16 of 2.4 s = 0.9 s;
- grid nodes and surface points: samples x = 2, 3 of three are guards (:1513-1533): 2 of 4 node passes without
  rotation, 2 of 6 with; 0.37 s (N1), 0.41 s (MPA1);
- quadrature nodes: one of the three samples (:1585-1603): 1 of 4 or 1 of 6; 0.19 s, 0.20 s.

Total about 1.45 s of 4.2 s (N1) and 1.5 s of 5.0 s (MPA1 rotating): [P] 2.6 % of a survey, 13 % of a seeded root
with its setup. The guarded statements are the polynomial degrees and pole forms measured on every node of four
backgrounds in `il_phase1.md` (<= 3.2e-15) and re-measured by the guard itself at each setup (1e-15).
- Proposal: evaluate the guards on every k-th node (or on the surface-support nodes plus a subsample), keep the
  1e-12 refusal. Risk: a background that breaks the form at unsampled nodes only.
- Not timed as a variant. Lowest priority of the measured items.

### 2.7 Proposal 7 — the pencil of a smaller trial set is a principal submatrix

Measured [D by exact check], 201 x 8, sphere and axis 0.99, five frequencies (`nested_201_*.log`): the (6,1) pencil
and Gram matrix equal the corresponding rows and columns of the (8,1) ones with gap 0 exactly. Reason [C]: column
k of the metric solution depends on trial k alone (`potential_qnm_mod.f90:1712-1732`) and the trial families do
not depend on j_max (`trial_functions_mod.f90:83-98`).
- Use 1: the trial-set fallback of the survey (`select_qnm_trial_set`, `qnm_mode_mod.f90:1642`; preferences
  (8,1), (6,1), (8,2)) can take (6,1) from the (8,1) setup: no second setup (4-5 s), and a (6,1) survey after an
  (8,1) one needs no LU for its samples.
- Use 2: a trial-truncation estimate for every certified root at no LU: the Newton step of the sub-pencil at the
  certified frequency. This is the missing error bar for small Im(omega) (item 5 of the brief).
- Not measured: how often the fallback is taken; the size of the truncation estimate.

### 2.8 Proposal 8 — one-node blocks in the block LU (deferred item, new number)

Standing verdict: phase 4a not dispatched, reopening when the LU exceeds 90 % of an evaluation
(HANDOFF 2026-11-21). The condition is still unmet: 40 % of an evaluation with derivatives.
New evidence [M]: inside the LU `zgetrs` on the upper block takes 65 %, at a fifth of the `zgemm` rate per flop
(section 1.1). Kernel benchmark on a random operator of the same pattern (120 nodes of 80 unknowns, reach 3;
`block_kernel_bench.f90`): three-node block-tridiagonal 0.160 s, one-node block-banded 0.115 s, ratio 1.40,
residuals 2.8e-15 both, solutions equal to 2.5e-15.
- [P] LU 0.61 -> 0.44 s, about 10 % of an evaluation. Pivoting would be confined to 80 x 80 blocks, every solve of
  both closures changes bits, and the m = 0 parity has no margin. Verdict unchanged: deferred; the number replaces
  the 1.34x and 1.7x flop counts.

## 3. Rejected directions

| Direction | Evidence | Reopen when |
|---|---|---|
| Symmetric or Hermitian structure of S or of the Cowling pencil D (free left vectors, free adjoint solutions) | [M] 201 x 8 sphere: \|S - S^T\|/\|S\| 3.9e-2 .. 9.2e-2, \|D - D^T\|/\|D\| 3.0e-2 .. 5.7e-2 (also 2.1e-2 .. 2.6e-2 on MPA1 0.88, measured as a by-product) | a symmetrised weak form is adopted |
| Skipping exterior substitutions | [C] only the forward sweep of U and the backward sweep of U'' can stop at the surface: the derivative right-hand sides b' - A'U act on the whole grid (`potential_qnm_mod.f90:1900-1937`). [P] at most 1/6 of the solve share, under 3 % | derivatives are no longer requested |
| Sparsity of the off-diagonal blocks inside the LU | [M] entries per row <= 30 off the support but 156 on rotating surface rows; no route found that lowers the cost of D^-1 U under pivoting | a factorisation that does not form D^-1 U |
| Precomputed sparse assembled terms (`il_algorithm_research.md`, [P] 0.05 s) | after proposal 4 the assembly is 0.17 s; the surface rows carry exp(lambda (phi(y) - phi(s_i))) factors (`potential_qnm_mod.f90:2054-2066`) and are not of the polynomial-plus-poles form | assembly above 15 % of an evaluation after proposal 4 |
| Reuse across different \|m\| | [C] axis powers change the angular matrices (`helicity_powers`); only background data and the +-m relation are shared; not measured | surveys of m = 3..5 become routine |
| Reuse across neighbouring backgrounds | no exact relation found; roots of the previous model as proposals would give up the completeness of the survey | never, under the "no dropped roots" ruling |
| Higher precision for small Im(omega) | [M] rounding floor of Im(omega) <= 6e-15 absolute below omega = 9, 1e-13 near 10; the stop rule (proposal 5) and discretisation dominate | Im below 1e-12 is needed |

## 4. Predictions and how they fared

| Prediction (made before the measurement) | Result |
|---|---|
| About 20 of 29 LUs of a spherical survey are certification | 18 of 27 |
| Taylor-2 pencil gap <= 1e-12 at production offsets | held: <= 2.9e-13, at the reproducibility level |
| m = -2 list equals the m = +2 list at Omega = 0 to rounding | held, and stronger: the reflected pencil is bitwise equal |
| S and D are not symmetric to rounding | held |
| Exterior skip halves the solves, gain <= 10 % | failed in the first half: only two of six sweeps can stop; gain under 3 %, not measured |
| One-node blocks 2.6x faster by kernel rates | failed: 1.40x measured |
| Off-diagonal blocks are ray-diagonal (from the earlier record) | failed for the stored blocks (noise) and for rotating surface rows |
| Realistic-EOS rotating survey costs like the N1 one | failed: the direct band fell back to native sampling (proposal 2) |

## 5. Not verified

- Every wall: loaded host, single runs. No quiet-machine timing.
- Proposals 1-7 are not implemented. Savings marked [P] are counts times measured stage times.
- No symbolic check was run (no `wolframscript` call, hence no `wolfram/egal_il_math_study.wl`): the Omega = 0
  identity and the vanishing mixed coefficient rest on exact numerical checks and on code reading.
- Proposal 2: the nested 17-point rule itself; SLy_SRq; axis ratios other than 0.88; why 13 samples lower the
  certification count (observed: 18 -> 12, 17 -> 13, 17 + 5 -> 10).
- Proposal 3: the rule inside `certify` with its floor retry; its interplay with the guard fit; the seeded-root
  variant (needs a retained factor); k_max > 1; n_mu > 8.
- Proposal 4: the wrong variant; the m = 0 and Dirac callers of the shared assembly.
- Proposal 6 and the truncation estimate of proposal 7: not timed, not sized.
- The spherical non-radial block was not run here; its 83.6 s is the HANDOFF figure for the same model.
- One instrumentation artefact: in the later runs the first assembly of a process carries the fill count
  (4.6-4.9 s) inside the stage "form assemble" only. The survey runs of section 1.1 predate it, the assembly split
  uses the inner timers, and the seeded-root wall of section 1.2 has it removed.
- The symmetry check was registered for one case at 201 x 8; a second case (MPA1, 401) ran as a by-product of the
  assembly timing. Same verdict.

## 6. Resources [M]

| Job | Size | Wall, s | Peak RSS |
|---|---|---:|---:|
| scratch build, `-j 2` | library + harness | 32 | 0.58 GB |
| N1 sphere survey | 401 x 8, 27 LUs | 55.6 | 0.85 GB |
| MPA1 axis 0.88 survey, both signs (three runs: 9, 13, 9 samples) | 401 x 8, 104 / 53 LUs | 168.8 (first) | 1.12 GB |
| Taylor check, N1 | 401 x 8, 11 roots | 127.3 | 0.85 GB |
| Taylor check, MPA1 axis 0.88 | 401 x 8, 6 roots | 83.7 | 0.85 GB |
| seeded root, N1 | 401 x 8 | 20.2 | 0.95 GB |
| symmetry, reflection, nested, fill, jet-skip runs | 201 x 8 and 401 x 8 | 6-40 each | 0.36 GB at 201; not recorded at 401 |
| kernel benchmark | 9600 complex unknowns, dense storage | under 5 | not recorded; about 3 GB by array sizes |

One job at a time. Swap 1.78 of 3.07 GB used at the start. No Wolfram kernel was started; PID 2582 untouched.
About 0.3 CPU-h of runs.

## 7. Reproduction

```sh
git archive b0487f1 | tar -x -C build/study_src
cp records/qnm/il_math_study_evidence/study_clock_mod.f90 build/study_src/src/core/
cp records/qnm/il_math_study_evidence/il_study.f90 build/study_src/tests/qnm/
python3 -I records/qnm/il_math_study_evidence/instrument.py build/study_src
printf '\nadd_executable(il_study qnm/il_study.f90)\ntarget_link_libraries(il_study grass_ci_lib)\n' \
  >> build/study_src/tests/CMakeLists.txt
cd build/study_src && mkdir -p Cont Res && cp <eos>/neutral_N1_K100.dat <eos>/MPA1_SR.dat eos/
cmake -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build -j 2 --target test_potential_qnm il_study
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MallocLargeCache=0
build/tests/test_potential_qnm <evidence>/n1_sphere.nml survey          # section 1.1, N1
build/tests/test_potential_qnm <evidence>/mpa1_axis088.nml survey       # section 1.1 and 2.2 (9 samples)
build/tests/test_potential_qnm <evidence>/mpa1_axis088_h13.nml survey   # section 2.2 (13 samples)
build/tests/test_potential_qnm <evidence>/n1_sphere.nml root 401 8 8 1.6615 8.2e-4   # section 1.2
build/tests/il_study <evidence>/n1_401_sphere.nml taylor <evidence>/n1_sphere.roots       # 2.3, 2.5
build/tests/il_study <evidence>/mpa1_401_axis088.nml taylor <evidence>/mpa1_axis088.roots # 2.3
build/tests/il_study <evidence>/n1_201_axis{10,0999,099}.nml reflect    # 2.1
build/tests/il_study <evidence>/n1_201_axis10.nml symmetry              # section 3
build/tests/il_study <evidence>/n1_201_axis{10,099}.nml nested          # 2.7
build/tests/il_study <evidence>/{n1_401_sphere_three,mpa1_401_axis088_four}.nml jet5          # 2.4
gfortran -O3 -march=native <evidence>/block_kernel_bench.f90 -framework Accelerate && ./a.out # 2.8
```

EOS tables: `neutral_N1_K100.dat` md5 `672a8a1fbbd060f0ac746c7d63fa1c2d`, `MPA1_SR.dat` md5
`3f4045ae10275f3d3e6e3c17954d6672`, copied from the main tree's `eos/` (untracked there). The instrumented stage
tables come from the logs named `*_survey.log`, `*_root.log`, `assemble_*.log` in the evidence directory; the
python script and the driver are disposable evidence tooling.
