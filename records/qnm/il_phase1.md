# IL potential QNM solver, phase 1: exact coefficient form of the evaluation (2026-11-21)

**Result.** On the last step's tree (head `a43553f`), one evaluation at 401x8 takes 1.0-1.08 s (one first
repetition 1.25 s), down from 3.0-3.3 s, and a seeded root's solver wall drops from 20.4-20.7 s to 9.4-9.6 s. The form
route reproduces the pointwise pencil to 9e-16 at admitted complex points, and to 3e-13 at the near-real points
beside the band. Statuses and margins are identical, and the pointwise route that certifies the root is
byte-identical to `5d1411e`. Setup costs 3.8 s (nonrotating) and 4.5 s (rotating) once per background and m. Peak
RSS of an evaluation process is 0.68 GB.

**Lane.** Brief `~/.celephais/briefs/brief_il_phase1_opus_20261121.md` with its turn-2 rulings. Base `5d1411e`,
detached worktree `il_phase1`, commits `a94e3c1` (step 1), `ea91c30` (step 2), `e48e6ab` (step 3) and `a43553f`
(step 4). Release (`-O3 -march=native`), CI panel, Accelerate. One job at a time under `/tmp/GRASS-suite.lock.d`,
`OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MallocLargeCache=0`. Model for every gate: N=1 K=100, e_c 2.0e15,
`tests/qnm/potential_qnm_rotating.nml`, MDIV 21, j_max 8, k_max 1 (nt 18). Walls are loaded-host
observations, since other lanes were active. Labels: [M] measured here, [C] read from code.

**Driver.** A disposable driver (`scratch/il_phase1_bench.f90`, untracked) is linked to each tree's
`libgrass_ci.a`, built with `-cpp` (`-DFORM` for the new tree). Its modes are `dump` (pointwise pencils as Z16.16
words at the four phase-0 factors), `gate` (both routes in one process, the pointwise route forced by the
`lagrangian_ratio` request; the six factors and the extra points, then lambda = 0, NaN and -m Omega_e x {1, 0.95,
1.05}), `profile` (three evaluations), `root` (Muller from omega_0 (1, 1 +- 1e-3), tolerance 1e-10) and `degree`
(the lambda degree of each vacuum unit jet at every node). Timing splits come from temporary `system_clock` lines
applied by a script to separate build trees; they are not in any commit.

## Design as built

Line numbers are those of the final tree.

- D1, poles and projectors. `prepare_potential_point` has three optional outputs: `poles`, `projectors` and
  `pole_count` (`potential_closure_mod.f90:35`, computed at :103-122 before admission). They come from the numerator
  and determinant already coded at :126-131: N(s) = s^2 q - 2 v r^T - i s X, with X(a,b) = phi^a eps_b(v) -
  2 phi^b eps_a(r) exactly as coded, and det = s(s^2 - c), c = 2 r.v_low. The poles are 0 and +-sqrt(c). The
  residues are N(0)/(-c) and N(+-sqrt(c))/(2c), i.e. P_0 = v r^T/(r.v_low) and P_+- = (q - P_0 -+ i X/sqrt(c))/2.
  This is exact algebra for any v and r; it does not use r = v/2. That relation holds only to rounding: the
  `partial_u` term uc(d) d_c log u^t (:72, :91) cancels in the epsilon sum only in exact arithmetic, u(4) =
  Omega/sqrt(n) is not exactly Omega u(1), and the factor order differs (:92-93). Admission keeps kappa2 = v.v_low
  (:101). There is one pole (q at s = 0) only for v = r = 0 exactly and three for r.v_low > 0; otherwise
  `pole_count` = 0 and the form is refused. When the optionals are absent no new code runs, and the step-1 IL rows
  were byte-identical.
- D2, residues and polynomial parts. `prepare_potential_form` (`potential_qnm_mod.f90:466`) handles each fluid grid
  node (`grid_node`, :577) and each quadrature node (`quadrature_node`, :635). It probes the poles with
  `prepare_potential_point` at lambda = 1, which is admitted at every node.
  - Residue = the map at lambda_k = i sigma_k/u^t - i m Omega with Q = P_k, minus the same call with Q = 0. The
    unit jets come from one `qnm_node_block` call per pole.
  - Polynomial part: samples at s = i c and -i c (c = max(1, kappa)); guard at 2 i c, and the constant maps are
    also checked at -i c. The gap is relative to the largest entry of the directly evaluated map at each node.
  - Bar 1e-12, otherwise NEUTRAL_DEGENERATE (:509-513).
  - Matter and right-hand-side arithmetic is the moved production loop `potential_node_sources` (:409), which both
    routes call.
- D3, operator. This is arrangement (c).
  - Vacuum node blocks: `quadratic_block_terms`/`quadratic_block_value` (`qnm_tensor_grid_mod.f90:466,532`)
    applied to the node blocks packed as one block row (600, n_s n_mu), through the callback `vacuum_nodes`
    (:522).
  - Per evaluation, Horner gives the node blocks, the matter block is added as M_0 + sum f_k M_k, and one pass of
    the existing jet map runs through `assemble_qnm_metric_band(..., node_blocks_given=.true.)`
    (`qnm_tensor_grid_mod.f90:262`, branch at :358).
- D4, right-hand sides: (B_0 + sum f_k B_k)/chi per fluid node (`evaluate_potential_form`, :723).
- D5, projection.
  - `helicity_field_jets(first_order_only, radial_reach)` (`qnm_mode_mod.f90:1520`) calls
    `field_jets(radial_reach)` (`perturbation_grid_mod.f90:532`). The band is exact because Dr and Drr vanish
    beyond the reach (:167). The pointwise route does not pass it.
  - Then value, d_r and d_theta are interpolated with `interp_stencil` weights. `interp_stencil` was moved from
    `displacement_qnm_mod.f90` to `toolkit_mod.f90:225`, and m=0 now calls it at `displacement_qnm_mod.f90:480`.
  - Then one 3 x 33 map per quadrature node.
- D6, admission. One loop serves both routes (`potential_qnm_mod.f90:207-225`), and the form route records
  point%s there. Statuses and margins are therefore the pointwise ones bitwise.
- D7, route selection (:203). The form is taken when the setup holds it, the metric is on, the phase is outgoing
  and `lagrangian_ratio` is absent. Cowling, `incoming_phase` and `lagrangian_ratio` take the pointwise route, so
  the final evaluation of `solve_potential_qnm` (which requests `lagrangian_ratio`) is pointwise. The form is on by
  default (`prepare_potential_qnm`, `coefficient_form`).
- D8, setup.
  - The phase-0 switches are used throughout: `skip_rows` and `gradient_only`.
  - Step 4: `qnm_node_block(max_jet)` (`qnm_tensor_grid_mod.f90:168`) limits the unit jets. The matter and
    quadrature samples use t <= 3.
  - The vacuum callback samples each unit jet by its degree. At lambda = -1 it computes t <= 3 and at lambda = 2
    it computes t = 1. The t = 4..6 entries repeat lambda = 1, and t = 2, 3 at lambda = 2 are the line through
    1 and -1. The held-out sample (1+i)/2 is complete and guards the whole form.
- G0 ruling. Moving the pointwise weak-form lines (closure + `term`) into `potential_weak_terms` changed 11 and 77
  of the 1308 dump lines (last-bit changes in mu and pencil words) at axis 0.84 and 0.88; nonrotating stayed
  identical. Discriminating builds: the step-1 tree was identical, and step 2 with only those lines restored was
  identical, so no other move changed a word. Those lines stay in place (`potential_qnm_mod.f90:306-309`); the form
  route reaches the same closure through `potential_weak_terms` (:443), which repeats the one-line `term`.
  Mechanism (FMA contraction of the moved expression) not verified: no `-ffp-contract=off` build was run.

## G0 · Certifying route unchanged

The pointwise pencils were dumped on the last step's tree (prepared with `coefficient_form=.false.`, `dump` mode)
at the 12 phase-0 points (three models x omega_0 {1, 1.01+0.002i, 0.97, 1.05-0.01i}, 401x8). Each dump was
compared by `cmp` against the `5d1411e` build: **nonrotating, axis 0.84 m=+2 and axis 0.88 m=-2 are all
byte-identical, 1308 lines each (S and mu as Z16.16 words)**. The same comparison was identical after steps 2 and
4. One intermediate step-2 variant differed; it is described under the G0 ruling above.

## G1 · Pencil of the two routes

Relative Frobenius gap ||S_form - S_point||_F/||S_point||_F, measured in one process per model on the last step's
tree. "Six" means omega_0 x {1, 1.01+0.002i, 0.97, 1.05-0.01i, 1.3, 0.7+0.1i}.

| Model, m | omega_0 | points | S gap | bar |
|---|---|---|---:|---:|
| nonrotating, +2 | 1.6615+8.2e-4i | six; 3.57, 4.86 | 2.3e-16 .. 8.0e-16 | 1e-12 |
| axis 0.84, +2 | 0.5158+1e-6i | six; 0.30, 2.0 | 3.3e-16 .. 6.9e-16 | 1e-12 |
| axis 0.88, -2 | 2.289+6.06e-3i | six | 4.5e-16 .. 8.9e-16 | 1e-12 |
| axis 0.88, -2 | | 1.9027+9.7e-6i, 1.9615+1e-5i (beside the band) | 3.1e-13, 1.1e-13 | 1e-11 |
| axis 0.998, +2 | 1.6497+8e-4i | six; 1.0, 2.5 | 2.8e-16 .. 4.5e-16 | 1e-12 |
| axis 0.84, +3, 201x6 | 1.2+1e-4i | six | 3.4e-16 .. 6.3e-16 | 1e-12 |

The brief names the two extra axis-0.88 points as "real 1.9027 and 1.9615". The research measured them at
1.9027+9.7e-6i and 1.9615+1e-5i (`il_algorithm_evidence/fast2_rot088m_401.log`), and those values are used here.
Exactly real, both points lie inside the band at this background: both routes refuse them with status 6 (G2 rows).
The prototype's gaps at these two points were 8.8e-13 and 1.9e-13.

## G2 · Refusals and margins

At every admitted G1 point the margins of the two routes differ by exactly 0, because the admission loop is
shared; the near-real points have margins 3.48e-5 and 4.56e-5 in both. Refusal statuses agree (form/point) on all
five models: lambda = 0 gives 6/6 and NaN omega 1/1. The rotating models' -m Omega_e x {1, 0.95, 1.05} (inside the
band) give 6/6 at all three points, and so do the exactly real 1.9027 and 1.9615 at axis 0.88.

## G3 · Roots

The CI rows are `test_potential_qnm` (ci, 201x6) and `test_potential_qnm_rotating` (rotating_ci). Both pass with the
form on by default.
- ci root: 1.6617129003082E+00 + 8.2220572897496E-04i -> 1.6617129003081E+00 + 8.2220572897484E-04i.
- rotating_ci root: 1.4167773413677E+00 + 3.4579449108931E-04i -> 1.4167773413677E+00 + 3.4579449109011E-04i.
- |d omega|/|omega| <= 1e-13 for both. Iterations are unchanged (4 and 5).

Seeded 401x8 roots use the `root` mode, start omega_0 (1, 1 +- 1e-3), tolerance 1e-10, run base then new back to
back:

| Root | base solver wall | new solver wall | new setup | iterations | factorizations base -> new | |d omega|/|omega| |
|---|---:|---:|---:|---|---|---:|
| nonrotating m=+2, seed 1.6615+8.2e-4i | 20.74 s | 9.42 s | 3.70 s | 2 -> 2 | 6 pointwise -> 5 form + 1 pointwise | 2.0e-14 |
| axis 0.84 m=+2, seed 0.5158+1e-6i | 20.43 s | 9.58 s | 4.47 s | 2 -> 2 | 6 pointwise -> 5 form + 1 pointwise | 5.6e-15 |

- Root words: nonrotating `3FFA95832E57F3B2 3F4ADF90AF5871EB` (equal to phase 0) -> `3FFA95832E57F44B
  3F4ADF90AF5893C0`; axis 0.84 `3FE081B9BA00D596 3EC08B7BB6A4E714` -> `3FE081B9BA00D57D 3EC08B7BB6C2FE40`. At axis
  0.84, Im omega = 1.97e-6 moves by 4.2e-10 of itself (8e-16 absolute, inside the Muller tolerance 1e-10 |omega|).
- rcond, margin and Lorenz ratio at the roots are unchanged to the printed digits. Factorizations are counted from
  `muller_qnm_root` (3 starts + 1 per iteration, then the final, pointwise, evaluation). Process wall including
  setup and the equilibrium solve: 21.00 / 20.75 s -> 14.28 / 13.31 s.

## G4 · Wall and memory, base `5d1411e` -> new

The runs used `profile` mode (three evaluations at omega_0), base then new back to back per model, from the
instrumented build trees. Splits are means of the three evaluations, and admission (about 0.01 s) is outside the
split. Peak RSS is from `/usr/bin/time -l` and covers the whole process: equilibrium, setup and three evaluations.

| Model (401x8) | base wall per evaluation | new wall per evaluation | base split op+rhs / factor+solve / projection | new split | peak RSS base -> new |
|---|---|---|---|---|---|
| nonrotating m=+2 | 2.99, 3.23, 3.19 s | 1.25, 1.08, 1.05 s | 1.24 / 0.82 / 1.07 s | 0.21 / 0.87 / 0.04 s | 0.459 -> 0.675 GB |
| axis 0.84 m=+2 | 3.32, 3.33, 3.01 s | 1.03, 1.01, 1.02 s | 1.26 / 0.87 / 1.08 s | 0.20 / 0.78 / 0.04 s | 0.459 -> 0.675 GB |
| axis 0.88 m=-2 | 3.13, 3.11, 3.11 s | 0.99, 1.05, 1.01 s | 1.26 / 0.80 / 1.06 s | 0.19 / 0.78 / 0.04 s | 0.459 -> 0.675 GB |

Against the bars: operator build + rhs 0.19-0.21 s (bar 0.35 s) and jets + interpolation + quadrature 0.04 s
(bar 0.15 s) both pass, as does peak RSS 0.675 GB (bar 3.5 GB). The expectation of 1.2 s per evaluation holds except
for the first nonrotating repetition (1.25 s). The seeded root process peaks at 0.92 GB, because the form terms are
held while the final pointwise evaluation runs.

Setup (D8). The split comes from the instrumented form setup; the remainder of the prepare is about 0.08 s.

| Setup | step 3 (four full vacuum passes) | final (step 4) | split final: vacuum / grid nodes / quadrature nodes |
|---|---:|---:|---|
| nonrotating | 5.21 s | 3.79 s | 2.36 / 0.58 / 0.77 s |
| axis 0.84 m=+2 | 6.21 s | 4.47 s | 2.32 / 0.88 / 1.18 s |
| axis 0.88 m=-2 | 6.21 s | 4.46 s | 2.31 / 0.89 / 1.20 s |

- The bar is 8 s rotating (pass), and step 4 was triggered above 5 s. Its target of 5 s rotating is met with a
  margin of about 10 % (4.47 s), so it is a marginal pass.
- Base prepare is 0.07 s. The setup equals about 1.4 pointwise evaluations, and is recovered after about two form
  evaluations.
- Degree guard gap (largest over the vacuum and all nodes): 1.0e-15 nonrotating, 1.6-1.7e-15 rotating, against a
  bar of 1e-12.

Step-4 degree claim, checked before the step (`degree` mode, 3192 nodes per background, held-out lambdas -1, 2,
(1+i)/2, 0.3+0.7i, gaps relative to the node block's largest entry):

| Background | t = 1 quadratic | t = 2, 3 linear | t = 4..6 constant |
|---|---:|---:|---|
| nonrotating | 3.05e-15 | 2.98e-15 | bitwise equal, 12768/12768 |
| axis 0.84 m=+2 | 3.13e-15 | 1.90e-15 | bitwise equal, 12768/12768 |
| axis 0.88 m=-2 | 3.18e-15 | 2.94e-15 | bitwise equal, 12768/12768 |
| axis 0.998 m=+2 | 2.34e-15 | 2.19e-15 | bitwise equal, 12768/12768 |

## G5 · Tests and sentinels

- **CTest.** On the last step's tree, 14/14 passed in 216 s: the tests/qnm rows (`test_qnm_pointwise`,
  `test_qnm_tensor_grid`, `test_qnm_block_sweep`, `test_qnm_sampled_roots`, `test_qnm_band_survey`,
  `test_potential_qnm`, `test_potential_qnm_rotating`, `test_displacement_qnm`, `test_m0_rotating_qnm`,
  `test_quasiradial_block`), both `test_static_tide` rows, and the two fixtures.
- **Sentinels.** Stdout was compared with `cmp` against the `5d1411e` build after dropping
  `^(PQNM_COST|DQNM_COST|STATIC_CPU_SECONDS) `. All are byte-identical, both after step 2 and on the last step's
  tree: `test_displacement_qnm` (76 lines), `test_qnm_band_survey` (30), `test_static_tide` (49) and its
  low-compactness row (49).
- **Pointwise test.** `test_qnm_pointwise` has 204 assertions, up from 183 (gate 8 added). Its first 44 lines are
  byte-identical to base.
- **IL test.** `test_potential_qnm` has 21 assertions in ci and 34 in rotating_ci, up from 12 and 25 (the route
  check, `PQNM_FORM`: pencil gap 1.8e-16..4.6e-16 at 201x6). CI cpu (setup, start, root) went from 16.1 s to 8.2 s.

## Routines added, reuse search, call sites

Searches run, by the operation computed, in src/qnm, src/perturbation, src/neutral and src/tool:
`rg -n -i "residue|projector|partial.fraction|\bpoles?\b"`, `rg -n -i "basis\(node\)|unit (columns|vectors)|interp\(.*basis|weights\(offset\)"`,
`rg -n "radial_reach"` and `rg -n "quadratic_block_terms|quadratic_block_value|coefficient_form"`.

| Routine (final tree) | Kind | Nearest existing body |
|---|---|---|
| optional `poles`, `projectors`, `pole_count` of `prepare_potential_point` (`potential_closure_mod.f90:35`) | new outputs on a shared body | no production body. Prototype `point_poles` (`il_bench_mod.f90:600`) took them from samples, which this phase replaces |
| `interp_stencil` (`toolkit_mod.f90:225`) | moved | `displacement_projection_stencil` (`displacement_qnm_mod.f90:457-475` at base), deleted |
| `potential_node_sources` (`potential_qnm_mod.f90:409`) | moved | the pointwise matter/rhs loop body (base `potential_qnm_mod.f90:215-233`); both routes call it |
| `potential_grid_point`, `potential_quadrature_point` (:376, :392) | moved | internal `grid_point`/`quadrature_point` of `evaluate_potential_qnm` (base :321-337), which now call them |
| `potential_weak_terms` (:443) | new, one line repeated | pointwise lines :306-309 kept in place (G0) |
| `prepare_potential_form` (:466) with internal `vacuum_nodes`, `node_poles`, `node_lambda`, `grid_node`, `matter_units`, `quadrature_node`, `unit_rows`, `weak_maps` | new | m=0 coefficient branch (`displacement_qnm_mod.f90:291-317`) and `prepare_displacement_projection` (base :477); prototype `prepare_fast` (`il_bench_mod.f90:709`) |
| `evaluate_potential_form` (:723) | new | m=0 coefficient path (base `displacement_qnm_mod.f90:667-737`); prototype `evaluate_fast` (`il_bench_mod.f90:952`) |
| optional `radial_reach` of `field_jets` (`perturbation_grid_mod.f90:532`) and `helicity_field_jets` (`qnm_mode_mod.f90:1520`) | new option, in place | none banded. `stationary_f_mode_mod.f90:693` bounds its own assembly loop by the reach |
| optional `node_blocks_given` of `assemble_qnm_metric_band` (`qnm_tensor_grid_mod.f90:262`) | new option, in place | its own jet map. The prototype's second copy `scatter_node_blocks` was not reused |
| optional `max_jet` of `qnm_node_block` (`qnm_tensor_grid_mod.f90:168`) | new option, in place | none |
| optional `coefficient_form` of `prepare_potential_qnm` (`potential_qnm_mod.f90:69`) | new option, default on | m=0 `coefficient_form` (`displacement_qnm_mod.f90:179`) |

Call sites of changed shared bodies; all default paths are unchanged:
- `prepare_potential_point`: `potential_qnm_mod.f90:386,402`; `test_potential_qnm.f90:501`;
  `test_qnm_pointwise.f90:152,201,210,223,290,299,322,332,364,430,431,477,480,483,492,496`.
- `assemble_qnm_metric_band`: `potential_qnm_mod.f90:259,761`; `displacement_qnm_mod.f90:329,679`;
  `test_qnm_tensor_grid.f90:126,152,154,175,198,226`; `test_qnm_block_sweep.f90:35,37,84,90,128,131`.
- `qnm_node_block`: `qnm_tensor_grid_mod.f90:362`; `qnm_mode_mod.f90:1599`; `potential_qnm_mod.f90:244,286,539,629,685`;
  `test_qnm_tensor_grid.f90:551,565,568`.
- `field_jets`: `perturbation_grid_mod.f90:180`; `axisymmetric_neutral_mod.f90:172,647`; `stationary_f_mode_mod.f90:152,
  174,175,209-211,290,292,504-506`; `displacement_qnm_mod.f90:880-884`; `qnm_mode_mod.f90:1544,1546`;
  `potential_qnm_mod.f90:119`. `helicity_field_jets`: `qnm_mode_mod.f90:1593`; `potential_qnm_mod.f90:273`
  (pointwise, without the band) and `:774`.
- `interp_stencil`: `displacement_qnm_mod.f90:480`; `potential_qnm_mod.f90:505`. `prepare_potential_qnm`:
  `test_potential_qnm.f90:155,301,306`; `test_qnm_sampled_roots.f90:73`.

## Not done, limits

- The mechanism behind the G0 byte change from moving the weak-form lines is an assumption: no `-ffp-contract=off`
  build was run. The decision did not depend on it, since the ruling left the lines in place.
- Cowling, `incoming_phase` and `lagrangian_ratio` evaluations, and therefore the final evaluation of every root,
  stay pointwise: about 3.1 s at 401x8, a third of a seeded root's solver wall (9.4 s).
- The factorization is about 80 % of a form evaluation (0.78-0.87 s of 1.0-1.08 s). Not attempted: block reuse or
  Newton with dS/dlambda.
- The form is refused (setup NEUTRAL_DEGENERATE) when any node lacks the pole form or a guard exceeds 1e-12. With the
  default on, that refuses a background the pointwise route would accept. It did not happen on any gate background
  (largest gap 1.7e-15).
- Stored form terms are about 0.22 GB at 401x8, a figure counted from the array shapes and not measured. The
  evaluation peak (0.68 GB) is set by the block storage of one operator.
- The full label set was not run; it is for dispatcher harvest. EOS tables are untracked copies (MD5
  `672a8a1fbbd060f0ac746c7d63fa1c2d` in all trees).
