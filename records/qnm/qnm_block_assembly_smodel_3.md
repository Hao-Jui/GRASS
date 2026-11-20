# Coefficient form A0 + lambda A1 + lambda^2 A2 of the m = 0 displacement closure (step C) — 2026-11-19

Continuation of `qnm_block_assembly_smodel.md` / `_2.md`; same lane and worktree; step-C commit on top of the step-B
commit ca6fbde. Brief Addendum 4 (owner): final-model calls from `solution_properties`, 1 min per call, F + H to
omega 11.54.

## Problem (8 lines)

Inputs: the displacement closure's metric operator in block storage (step A), N=1 K=100, CI panels, the A3 401x8 model.
Active path with the option: `prepare_displacement_qnm(..., coefficient_form)` builds A0, A1, A2 once per setup; each
evaluation forms A(lambda) in the blocks and factors/solves as before. Fixed: rows, closures' non-polynomial parts,
the solver, the root drivers. Varied: per-omega assembly (default, reference) vs the coefficient form. Measured: the
degree-guard gap (max-entry relative), roots with the option on vs off (root shift), byte identity with the option
off, wall per evaluation by phase, peak RSS, the B10 survey wall. Reference: the option-off build of the same tree and
the step-B tree.

## What was built (worktree line numbers, step-C commit)

- Choice: three assemblies at lambda = 1, -1, 2 and an exact Lagrange combination (`quadratic_block_terms`,
  `src/qnm/qnm_tensor_grid_mod.f90`). Reason: lambda enters the existing row bodies through the Ricci jets, the outgoing
  phase transform and the fluid rows; a coefficient-wise evaluation would need a second path through each body, the
  three assemblies reuse the one node loop unchanged. Degree guard: a fourth assembly at lambda = (1+i)/2 against the
  form, max |difference| / max |entry| <= 1e-12, else `NEUTRAL_DEGENERATE` and the setup refuses (never a silent fall
  back).
- `quadratic_block_value` (Horner in block storage) and `block_row_scale` (the assembler's row scale, moved out of the
  assembler so that the formed blocks get the same scaling; the assembler calls it).
- `displacement_qnm_mod`: setup fields `coefficient_form`, `coefficient_gap`, `block_first`, `operator_terms`;
  `displacement_grid_point` and `displacement_matter_block` (the matter loop moved out of `evaluate_displacement_qnm`
  unchanged, called by the per-omega path and by the prepare-time assembly callback); `evaluate_displacement_qnm`
  skips the matter block and the assembly on the coefficient path. The incoming-phase variant and Cowling keep the
  per-omega route.
- Not polynomial in lambda and still per evaluation (from code): the right-hand sides (`displacement_point` per trial
  and fluid node with v = lambda xi, divided by chi(lambda) = (1-s) exp(-lambda phi)), the projection on the quadrature
  nodes (chi h interpolation and `displacement_point` per trial), the eigenvalue and the diagnostics; plus the block
  LU, condition estimate and solves of A(lambda). Costs in the C4 table.
- Rows: `test_qnm_block_sweep` (+3 checks: vacuum operator held as the form, gap and agreement at lambda = i omega;
  cubic matter block refused); `test_displacement_qnm` and `test_m0_rotating_qnm` gain a namelist switch
  `coefficient_form` (default F; the committed namelists leave it off).
- Functions added and searches: `quadratic_block_terms` and `quadratic_block_value` (search `git grep -i
  'lagrange\|vandermonde\|quadratic' src`: nearest `lagrange_weights` / `lagrange3`,
  `axisymmetric_neutral_mod.f90:767-780`, three-point weights at a real argument for real profiles; lambda is complex
  and the form must hold the monomial coefficients A0, A1, A2, so they cannot serve without a complex variant; the
  assemblies themselves are the step-A assembler), `block_row_scale` (moved, not new), `displacement_grid_point` and
  `displacement_matter_block` (moved out of `evaluate_displacement_qnm`, not new).

## Results

### C1 degree guard — PASS (and the refusal fires)

Max-entry relative gap of the form against a fourth assembly: displacement closure 2.5e-16 (nonrotating 201x6, every
setup of `test_displacement_qnm`), 1.3e-16..3.8e-16 (axis 1, 0.998, 0.995, 0.99 of `test_m0_rotating_qnm`), 1.5e-16
(401x8 nonrotating), 1.9e-16 (401x8 axis 0.80), 3.7e-16 (B9 nonrotating model); vacuum operator 4.2e-16, and the form
equals the assembly at lambda = i omega to 6.6e-16. Wrong variant: vacuum operator plus a matter block 1e-2 lambda^3
(cheapest non-quadratic operator): gap 3.0e-9, refused with status 6. The research claim (quadratic fluid rows,
`qnm_algorithm_research.md:72-89`) holds with rotation; the STOP branch did not fire.

### C2 rows with the option on — PASS

`test_displacement_qnm` 25/25, `test_m0_rotating_qnm` 24/24 with `coefficient_form=T` (scratch namelist copies).
Largest root shift against the option-off rows: 9.0e-13 and 5.7e-13 (bar 1e-9). Row walls 41.0 -> 29.2 s and
27.9 -> 25.7 s; peaks 0.58 / 0.59 GB.

### C3 option off against the step-B tree — not byte-identical at rounding level; cause attributed

`test_qnm_tensor_grid` and `test_qnm_block_sweep` (against the step-A outputs, which step B does not reach; the latter
apart from its three new lines) and `test_potential_qnm` (both rows): byte-identical. `test_displacement_qnm` 1 line, `test_m0_rotating_qnm` 2 lines differ, all in the reduced-system
residual, a rounding-level quantity (9.942e-15 -> 9.941e-15; 1.293e-16 -> 1.292e-16; 2.683e-16 -> 2.684e-16); every root,
eigenvalue, overlap, defect and rcond is identical. Discriminating run: step-B and step-C trees rebuilt with
`-ffp-contract=off` give byte-identical `test_m0_rotating_qnm` output, so the source arithmetic is unchanged and the
difference is the compiler's fused multiply-add choice in the moved matter loop. Not fixed (would need the matter loop
duplicated back into `evaluate_displacement_qnm`).

### C4 timing, phase split, peak — reported (disposable instrumented copy; single thread; each run alone)

Wall per evaluation (s) by phase, option off -> on; prepare = setup time added by the form (four assemblies and four
matter blocks).

| model | closure node work | assembly / form | block LU | rcond | solve + residual | projection | total | prepare | peak |
|---|---|---|---|---|---|---|---|---|---|
| 201x6 nonrot (8,0), nt 9 | 0.163 -> 0.003 | 0.356 -> 0.020 | 0.163 -> 0.163 | 0.079 -> 0.078 | 0.030 | 0.033 | 0.824 -> 0.328 | 2.2 s | 0.21 -> 0.56 GB |
| 401x8 nonrot (8,0), nt 9 | 0.455 -> 0.010 | 1.003 -> 0.076 | 0.694 -> 0.766 | 0.290 -> 0.324 | 0.12 | 0.12 | 2.681 -> 1.424 | 6.3 s | 0.69 -> 1.94 GB |
| 401x8 axis 0.80 (5,3), nt 45 | 0.457 -> 0.048 | 1.026 -> 0.083 | 0.686 -> 0.787 | 0.292 -> 0.319 | 0.23 -> 0.27 | 0.45 -> 0.52 | 3.138 -> 2.023 | 6.4 s | 0.75 -> 2.00 GB |

Largest remaining phase with the option: the block LU (50 % at 201x6, 54 % at 401x8 nonrotating, 39 % at axis 0.80),
then the condition estimate (dlacn2, 16-24 %) and, with 45 trials, the projection (25 %). Gain 2.5x (201x6), 1.9x
(401x8 nonrotating), 1.55x (401x8 axis 0.80).

### C5 unstable side — PASS

B9 nonrotating model (e_c 2.61648e15), option on vs off: Muller roots +0.15153821403289 i / -0.15153803193585 i against
+0.15153821403318 i / -0.15153803193654 i (shifts 1.9e-12, 4.6e-12); seeded-model roots shift 2.5e-11, 4.1e-11 (bar
1e-9); guard gap 3.7e-16; the model root costs 3.8 s instead of 8.9 s (11 evaluations).

### C4 continued: B10 with the option on — the 1 min target is NOT met

Same survey as B10 (12 segments, rule 2, radial trials (8,0), nonrotating e_c 2.0e15); every segment stopped at degree 24.

| grid | samples / evaluations | survey wall | per evaluation | peak | roots (gap to the radial pencil of the same grid) |
|---|---|---|---|---|---|
| 201x6, option off (B10) | 300 / 309 | 268 s | 0.867 s | 0.21 GB | F, H1, H2, H3, 8.913 (4 nodes) |
| 201x6, option on | 300 / 308 | 109 s (+2.2 s prepare) | 0.354 s | 0.57 GB | the same five, within 1e-10 of option off |
| 401x8, option on | 300 / 310 | 443 s (+6.3 s prepare) | 1.430 s | 1.94 GB | F 0.725292 (2.2e-4), H1 3.573507 (1.6e-5), H2 5.448666 (3.3e-5), H3 7.205569 (5.7e-5) |

At 401 the pencil resolves two more overtones below 11.6 (8.9111 and 10.5899, roughness 0.05 and 0.09); the survey
did not certify them with 9 radial trials. Target 60 s: 201x6 needs 1.8x more, 401x8 7.4x more. The remaining cost is
the number of evaluations (300 samples for 12 segments at degree 24) times the block LU and condition estimate per
evaluation.

### Resources step C [M]

| job | wall | peak RSS |
|---|---|---|
| C1/C3 rows (8 CTest rows) | 127 s | 1.43 GB |
| C2 rows with the option | 29 s, 26 s | 0.58, 0.59 GB |
| C3 contraction check (two builds, two runs) | about 2 min | below 1 GB |
| C4 phase runs (6) | 72 s | up to 2.00 GB |
| B10 with the option, 201x6 / 401x8 | 112 s / 454 s | 0.57 / 1.94 GB |

### Not checked (step C)

Byte identity of the option-off rows under the production flags (C3, rounding-level FMA difference, see above); the
option on the IL closure (rational, out of scope); n_mu other than 6, 8; the incoming-phase variant with the option
(it takes the per-omega route by design); memory of the form at n_mu > 8 (three block sets: 1.1 GB at 401x8).
