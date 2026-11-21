# Shared perturbation layer and Jacobi m >= 2 trials — 2026-11-20

Lane: Opus, brief `~/.celephais/briefs/brief_trial_layout_m2_jacobi_opus_20261120.md`, worktree
`/Users/horay/ptmp/GRASS.wt/qnm_basis2`, base `dev` be28649. Owner: "Fund m>=2 Jacobi", "Use src/perturbation;
hoist the other two modules too". Precedents: `records/perturbation_layout.md` (move), `records/qnm/m0_orthogonal_basis.md`
(basis). Commits bacc903 (P1), a725ce9 (P2), 46804d4 (P3), db03b86 (P6 re-pin), this record. Done; one owner-ruled deviation.

## Layout as built

| Old | New |
|---|---|
| `src/neutral/nonaxisymmetric/trial_functions_mod.f90` | `src/perturbation/trial_functions_mod.f90` |
| `src/neutral/nonaxisymmetric/stationary_metric_mod.f90` | `src/perturbation/stationary_metric_mod.f90` |
| `src/neutral/nonaxisymmetric/f_mode_continuation_mod.f90` | `src/perturbation/f_mode_continuation_mod.f90` |

`src/neutral/nonaxisymmetric/` keeps `stationary_f_mode_mod` and `energy_projection_mod`. Module names and interfaces are
unchanged, so no `use` line changed. Paths changed in `CMakeLists.txt:44,46,47`, `Makefile:90,92,93` (`$(SRC_PERTURBATION)`)
and the tree in `docs/neutral_modes_plan.md:30-52`. `rg --hidden 'nonaxisymmetric/'` outside records and HANDOFF found nothing else.

**Deviation (owner ruling 2026-11-20, option A).** `shifted_jacobi_sequence` stays private in `trial_functions_mod`
(`trial_functions_mod.f90:170-199`). It was not moved to `spectral_hub_mod`. Evidence from the as-agreed P1 tree:
- `test_neutral_trial_functions`: m=0 span errors 6.456579E-15 / 7.926766E-16 -> 5.784698E-15 / 7.113828E-16, slope errors
  1.961445E-08 / 1.182758E-10 -> 1.961220E-08 / 1.132510E-10, Gram error 3.919087E-14 unchanged.
- `test_displacement_qnm` failed: Cowling root NaN after 1 iteration (base 1.883383810699 after 2), 7 checks failed.
- Object code: in base `trial_functions_mod.o` gfortran had built a specialised local copy of the recurrence
  (`shifted_jacobi_sequence.constprop.0.isra.0`, 402 disassembly lines: 7 fmadd, 6 fmsub, 20 fmul). The public body in
  `spectral_hub_mod.o` is general (761 lines: 12 fmadd, 14 fmsub, 40 fmul). Moving the other two modules left their code
  byte-identical (text md5 0227ed60…, 758f9acc… in both builds). Three untouched modules also compile identically, so the
  build is reproducible.
- Reproduction: with the same moves and the recurrence kept private, both rows are byte-identical to base.

Owner option, not taken: a public recurrence in `spectral_hub_mod`. It needs a re-pin of the m=0 results, and the Cowling
start must first be made robust (open item 1).

Dependencies after the move (`use` statements): `trial_functions_mod` -> precision, toolkit, neutral_result;
`stationary_metric_mod`, `f_mode_continuation_mod` -> precision, lapack_interfaces, neutral_result; `perturbation_grid_mod`
as in `records/perturbation_layout.md`. Users: trial <- `axisymmetric_neutral_mod`, `neutral_constraint_mod`,
`stationary_f_mode_mod`, `potential_qnm_mod`, `displacement_qnm_mod`; metric <- three `src/neutral/axisymmetric` modules,
`stationary_f_mode_mod`, `potential_closure_mod`, `qnm_metric_rows_mod`, `qnm_mode_mod`, `qnm_tensor_grid_mod`,
`displacement_qnm_mod`; continuation <- `axisymmetric_neutral_mod`, `stationary_f_mode_mod`, `displacement_qnm_mod`.
Direction: tool <- perturbation <- neutral, qnm. Known exception, out of scope: the status codes still come from
`neutral_result_mod` (src/neutral).

## One radial-family body

`radial_family(r_bar, power, factor, slope)` (`trial_functions_mod.f90:150-166`, private) returns r^p q_j(r^2) and its
r-derivative, with q_j(t) = sqrt(2(2j+beta+1)) P_j^(0,beta)(2t-1) and beta = p+1/2. Its arithmetic statements are those of
the former m=0 loop. It has three callers:
- `:61`, the m >= 2 scalar potential, p = l = m+2k: r^l q_j(r^2) P_l^m(mu)/P_m^m(0), k outer, j inner;
- `:109`, the m=0 radial displacement, p = 2k+1;
- `:119`, the m=0 polar displacement, p = 2k.

No family loops over the recurrence itself any more. The gradient leads (`:128-136`) keep their analytic form.

Readers of m >= 2 coefficients: the enrichment embedding (`neutral_constraint_mod.f90:84-90`) stays exact with no change,
because column (j,k) does not depend on (j_max, k_max). The writer (`stationary_f_mode_mod.f90:743`) writes
`NONAXISYMMETRIC_TRIAL_BASIS` (`trial_functions_mod.f90:10`); the reader (`neutral_constraint_mod.f90:148-149,173-174`)
refuses untagged and m=0-tagged m >= 2 references. Surface rows (`stationary_f_mode_mod.f90:363,366`) and the
leading-trial reference (`:368`) change only by constant factors, normalised away at `f_mode_continuation_mod.f90:79-82`
and `:46-49`. `test_potential_qnm.f90:680-682` reads the l4/l2 ratio by k-block; report-only, value now basis-dependent.

No tracked untagged m >= 2 input exists, so the module has no monomial-to-Jacobi conversion and `jacobi_monomial_matrix`
stays in the test. Stale-basis inputs, not regenerated: the reference chains in
`records/neutral/physical_fmode_evidence/runs/branch{3,4,5}-*.nml`, which point to monomial mode files in /private/tmp.

The r/r_e caps at `potential_qnm_mod.f90:95-96` and `displacement_qnm_mod.f90:165-166` are unchanged. They are still needed,
because Jacobi trials grow like monomials of the same degree.

## P1/P2 identity (bitwise, once)

Reference build: `build-base` (be28649, Release, gfortran 15.2.0, `-O3 -march=native`), built before any edit. On it all
20 rows passed (410.6 s, 0.85 GB). P1 and P2 were checked together on the option-A tree, which is a725ce9. The rows
compared were the P1 set plus `test_m0_rotating`, `test_m0_rotating_qnm` and `test_qnm_sampled_roots`: 14 rows, run with
`ctest -V -j 1`. Only the build directory name and timing lines were masked.
- Result: 14/14 rows byte-identical, 16/16 tests passed (367 s, 0.80 GB).
- The newtonian mode file md5 is 82e76304b510ce6acc4405e425d48ef8, the same as base.

## P3 m >= 2 basis: unit results

`test_neutral_trial_functions`: 265 passed. For m = 2..5 at (16,3), the span errors were 1.095686E-14 (each trial in the
monomial span) and 8.203268E-16 (each monomial in the trial span), and the flat Gram error was 4.607426E-14 (all bars 1e-12).
All trials were finite at r = 4 with orders (16,16).

`FINITE_RANGE` (reported only). At r/r_e = SMAX/(1-SMAX) = 1.0e9, the last node of the uncapped callers
`stationary_f_mode_mod.f90:148` and `axisymmetric_neutral_mod.f90:193`, the 20 angular nodes of MDIV = 41 give the largest D
for which every (j_max, k_max) split is finite. Here D = m+2(j_max+k_max), and for m=0 D = 2(j_max+k_max)+1.

| m | monomial | Jacobi | split refused only by Jacobi |
|---:|---:|---:|---|
| 0 | 33 | 33 | none |
| 2 | 34 | 32 | (0,16), D = 34 |
| 3 | 33 | 33 | none |
| 4 | 32 | 32 | (10,5), D = 34 |
| 5 | 33 | 33 | none |

The admitted range therefore narrows by one degree only for m = 2. Concrete case: m=2 (j_max, k_max) = (0,16) is finite in
monomials today and is refused (NEUTRAL_BAD_INPUT) with Jacobi trials; m=4 (10,5) behaves the same way.

Owner option, not applied: cap :148 at min(r/r_e, 4) as `potential_qnm_mod.f90:96` does. In the probe below that cap left
every printed result of the newtonian and relativistic rows byte-identical in both bases. It changes only the vacuum
delta_U column of mode files beyond 4 r_e.

`test_neutral_dispatch` passes, including the new untagged and m=0-tagged m >= 2 refusals.

## P4 identity of results, old vs new basis (once)

The neutral rows were taken from the reach runs. The noise columns come from a span-preserving rescaling, run once per
basis: every volume trial column k is multiplied by 1+1/(k+2) in a disposable copy of `stationary_f_mode_mod`. The bar is
relative gap ≤ 1e-9, or within 10x the measured noise.

| Row | Quantity | Old -> new gap | Old-basis noise | New-basis noise |
|---|---|---:|---:|---:|
| fixed_mass | axis ratio, T/\|W\| | 4.5e-13, 1.9e-12 | — | — |
| fixed_mass | continuity, surface | 7.8e-12, 1.3e-10 | — | — |
| newtonian | continuity | 2.78e-10 | 4.2e-10 | 1.1e-10 |
| newtonian | surface | 1.40e-9 | 1.84e-9 | 7.1e-10 |
| relativistic | continuity | 1.32e-10 | 4.2e-10 | 7.0e-13 |
| relativistic | surface | 1.64e-8 | 1.57e-8 | 1.26e-10 |
| newtonian | λ = -108.25 (report), \|Δλ\| | 3.47e-5 (3.2e-7 rel.) | 2.1e-6 | 8.0e-5 |
| relativistic | λ = -5.04e-8 (report), \|Δλ\| | 1.88e-12 | 5.8e-13 | 1.24e-12 |
| fixed_mass | λ (report), \|Δλ\| | 4.9e-12 | — | — |

**The raw 1e-9 bar is missed for the surface residual in two rows: newtonian (1.4x) and relativistic (16x).** Both gaps
lie within 1.05x of the old basis's own noise, so they pass by the brief's noise clause.

Two candidate causes were tested:
- Vacuum trial values out to r/r_e ≈ 1e9: refuted. Capping at 4 gave byte-identical results in both bases.
- Old-basis rounding: confirmed by the rescaling, which moves the old relativistic surface residual by 1.57e-8.

The new basis cuts the noise of the surface residual 15-125x and of continuity up to 600x. Conversely, the newtonian λ is
noisier in the new basis (7.4e-7 relative, against 2.0e-8 in the old). λ is reported only and was not investigated.

On fixed_mass the projected-null residual fell from 2.63e-9 to 7.15e-11. The axis shift (7.232873e-6) and continuity
(1.869283e-2) agree to seven digits, and both refusal rows still isolate their guard.

Potential closure, bar 4 x 4.4e-9: the `test_potential_qnm` root gap is 2.4e-12 and the `test_potential_qnm_rotating` root
gap is 3.7e-12.

## P5 conditioning and floor (once, reported)

| Consumer, background | Set | cond₂(G) monomial | cond₂(G) Jacobi |
|---|---|---:|---:|
| IL closure, N=1 K=100 2e15, 201 x 6, m=2 | (4,2) | 1.77e8 | 34.1 |
| | (8,1) | 1.199e14 | 12.3 |
| | (8,2) | 1.17e15 | 38.4 |
| | (12,2) | 1.36e18 | 43.3 |
| Neutral, `relativistic.nml` 401 x 41, m=3 | (4,2) | 1.86e8 | 3.68e5 |
| | (8,1) | 6.85e13 † | 9.18e5 |
| | (8,2) | 4.70e14 † | 7.03e7 |
| | (12,2) | 3.99e17 † | 2.60e9 |

† The monomial solve failed: status 6, physical-field continuation failed. All four Jacobi solves returned status 0.

IL (8,1) five-point floor proxy (Q3 of `records/qnm/qnm_survey_diagnosis.md`): ω = 4.858, 4.4432e-9 -> 7.77e-16 (μ scatter
2.63e-7 -> 3.77e-14); ω = 2.486, 4.4000e-10 -> 2.61e-15. Known answers reproduced on the base: 1.20e14, 4.44e-9, 4.40e-10.
Drivers (disposable, lane scratchpad): `p5/il_cond.f90`, reusing the background and stencil of the archived
`qnm_survey_driver.f90` / `noise_stencil.inc`; neutral cond₂ from a copy of `stationary_f_mode_mod` printing after
`project_energy_conservation`.

## P6 reach, pins and sentinel (once)

The P3 tree was run against base on all 20 rows: P1 and P2 sets, all `physical_f_mode_*`, and `test_potential_qnm_rotating`.
`test_static_tide` was excluded, because `solve_static_tide` uses no trial functions.
Sentinel: the m=0 rows `test_displacement_qnm`, `test_m0_radial`, `test_m0_rotating`, `test_m0_rotating_qnm` and
`test_m0_tangent` are byte-identical to base, and therefore to P2. Only `test_qnm_sampled_roots` failed ("every certified
root is a Muller root"), because of better conditioning: the IL band now certifies all four roots in [1.2, 5.2], and the
monomial pins of roots 2 and 4 carried that basis's floor. Re-pin (db03b86): Jacobi Muller roots from the old pins on the
same setup; shifts 5.7e-12, 2.55e-10, 5.54e-11, 6.79e-9, at most 1.53x the recorded floor (STOP bar 10x). The row then
reports 28 passed, band roots within 2.8e-14 of the pins (165 s, 0.22 GB). `band_resolved=T,F,T,F` is unchanged; all T is
an owner option. No other pin moved.

## Open items

1. **Cowling start of `test_displacement_qnm`** (not fixed). Under last-digit changes of the m=0 trials (the as-agreed P1
   tree) the Cowling root becomes NaN after 1 iteration and the l=2 checks fail.
   Unverified hypothesis: the Muller iterates go to complex ω, where ZGGEV fails on the exactly real Cowling pencil, and
   the DGGEV fallback only applies at real ω (`displacement_qnm_mod.f90:494-497`).
2. Newtonian λ noise grew from 2.0e-8 to 7.4e-7 in the new basis (P4). It is report-only; the cause is unknown.

## Functions added

`radial_family` (private; search `rg -n -i '\b(jacobi|legendre_sequence|radial_factor|radial_family)\b' src tests -g
'*.f90'`; nearest bodies: the m=0 loops it replaced, and `legendre_sequence` at `spectral_hub_mod.f90:13`, which cannot serve:
beta = 0, scalar, no derivative) and the constant `NONAXISYMMETRIC_TRIAL_BASIS`. Test only: `check_scalar_trials` (reuses
`check_family`, `jacobi_monomial_matrix`) and `report_finite_range` (no prior body).

## Manuscript

`~/ptmp/Manuscript/GRASS/main.tex` already defines this basis: eq:radial-trial-family (:401-404), eq:shifted-jacobi
(:424-427), and eq:trials (:493-497) with p = m+2k and P_{m+2k}^m(μ)/P_m^m(0). It matches the code, so no change is needed.

## Resources [M]

| Job | Wall | Peak RSS |
|---|---:|---:|
| `-j 2` build, base / lane | 38.1 / 38.7 s | 0.29 GB |
| 20 rows base / P3; 14 rows option A | 410.6 / 396.2 s; 367.2 s | 0.85 GB |
| IL P5 driver base / new; 26 neutral P5 and probe runs | 76.1 / 52.8 s; 5.3-11.0 s each | 0.43; 0.94 GB |

All jobs ran serially under `/tmp/GRASS-suite.lock.d`, single-threaded, with zero swaps; untracked `build-base/`, `build-alt/`. Logs, mode files and disposable drivers are in the lane scratchpad (`basis2/`).
