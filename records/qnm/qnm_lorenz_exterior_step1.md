# Lorenz repair, step 1: does the existing Lorenz exterior close? (1-D probe, 2026-11-23)

[M] **On an analytic Schwarzschild exterior, every closure-sensitive bar of step 1 passes except E1b, the registered angle bar between the outgoing- and incoming-selected subspaces.**
- In all 30 cases (3 frequencies × 2 propagation signs × 5 harmonics) the native exterior selects exactly the registered columns, with no near-null and no extra column.
- The physical master is outgoing to ≤ 3.4e-9 on the real axis and to a Cauchy-pair angle ≤ 5.8e-12 at the complex f frequency.
- E1b misses its bar (minimum angle ≥ 1e-3) at both registered cuts. The measured angles match the continuum near-zone degeneracy of outgoing and incoming waves and do not depend on resolution; at a reported-only far cut they are 0.23–0.52. Ruling on E1b: the owner's.
- No STOP condition was met. The probe gave no evidence that the native exterior fails to close.
- Every bar is necessary only. Designer's question for every bar below: "would a repair that cannot give the right rotating damping also pass this?" Yes.
- E5 was not run (Continuation 1, ruling 6), so rotational harmonic mixing in the exterior is untested by step 1.

## Problem as run

[P] Detached `b2db74e`; `src/` unedited, so there is no `scratch.patch`. Probe `build-test/lorenz_im/exterior1/{ext1_mod,probe}.f90`, linked against the existing `build-test/lorenz_im/cmake/libgrass_ci.a`; its `source/src` differs from `src` only in the `displacement_qnm_mod` export list.
- **Operator.** The native 2-D band from `assemble_qnm_field_band` (`src/qnm/qnm_tensor_grid_mod.f90:328-566`), with the displacement route's options (`src/qnm/quasiradial/displacement_qnm_mod.f90:791-793`: blocks, `mixed_nodes=.false.`). n_s = 401, n_mu = 8, m = 0. End rows: the sixth difference at s = SMAX = 1−1e-9 (`T:459-470`). Incoming sign: `incoming_phase` (`T:367-369`). The band is restricted to each total tensor harmonic by projecting onto native helicity patterns of Martel–Poisson tensors (`helicity_components`, `T:116-133`).
- **Background.** Analytic isotropic Schwarzschild (γ = ln N + 2 ln ψ, ρ = ln N − 2 ln ψ, α = 2 ln ψ) with M = 0.0653587927 and r_e = 0.2565073673 code lengths from the N1 donor header. Nodes below s = 0.515 are flat and unused.
- **Geometry.** Ghost layer: nodes 210–212. Exterior rows: nodes 213–401 (s ≥ 0.53). Cuts: node 241 (s = 0.6, r = 1.5 r_e, areal R = 0.4529) and node 301 (s = 0.75, r = 3 r_e, R = 0.8363). Far master fits at R = 240 and 120.
- **Readouts.** Cauchy data: native `Dr` plus the native d log χ/dr. C, ∇(aC b) and ∇h: `helicity_field_jets` → `metric_jets_from_units` → `evaluate_qnm_metric_rows` (`src/qnm/qnm_mode_mod.f90:2549-2592`, `src/qnm/qnm_metric_rows_mod.f90:21-84`). Gauge test: least-squares fit by `pure_gauge_metric` (`L:90-122`). Masters Z_E and Z_O: `records/qnm/qnm_stage1b_rulings.md:39`. Normalisation (ruling 1): unit norm of (value, r_c × derivative) at cut 1, weighted (1, L, Lμ/2).

## E0 known answers

| Item | Bar | Measured |
|---|---|---|
| (a) unit outgoing master power = 3ω²/16π, both cuts, real ω | 1e-10 | 5.5e-12 (RW), 2.9e-12 (Zerilli) [M] |
| (b) series vs propagation, R = 120 and 60 from 240 | 1e-10 | 1.0e-14 [M] |
| (b) M = 0 series vs Hankel / propagation vs Hankel | 1e-13 | 2.2e-16 / 1.5e-14 [M] |
| (b) Fortran series vs Wolfram (dispatcher replay) | 1e-9 | Zerilli 3.6e-16, RW (v3) 2.1e-16; controls 2.0 and 3.6e-4 [M] |
| (c) N1 f pole, existing binary + archived snapshot | 14 digits | 1.6615157141112 + 8.2006674936502e-4 i, identical [M] |
| (d) harmonic leakage of the native operator | 1e-12 | ≤ 2.4e-14 [M] |
| (d) M = 0 exact bare-tt column ∈ outgoing S | 1e-8 | 4.7e-13, 4.0e-13 [M] |

[M] Further harness checks: d_rθ coefficient / max = 8.6e-17 (the `mixed_nodes` drop is exact); native reduced-row residual of readouts ≤ 1.2e-11; MP reconstruction ≤ 1.4e-15; background metric gap 2.7e-16; finite-difference jet check 2.5e-10, the size of the h² difference error. DeWitt normalisation identity (dispatcher, `wolfram/exterior1_dewitt_normalisation.wls`): current ratios 1 and 1, wrong variant 0.918. That gap is a numerical zero (N::meprec warnings), not a symbolic one.

## E1 column counts (closure-sensitive) and E1b

[M] All 30 cases give (reduced, subsidiary-violating, residual gauge, physical) = polar l=0 (4,2,2,0), polar l=1 (6,3,3,0), axial l=1 (2,1,1,0), polar l=2 (7,3,3,1), axial l=2 (3,1,1,1); dim ker C = 2/3/1/4/2.
- **Rank at both cuts:** resolved F everywhere. s_F/s_1 ≥ 2.8e-2 against s_{F+1}/s_1 ≤ 5.3e-15; residual-based error bound δ/s_1 ≤ 4.5e-8, refinement step 3e-13.
- **Square exterior block, no near-null:** σ_min/σ_max ≥ 2.1e-5 against τ/σ_max ≤ 2.9e-13. At 801 it is 5.2e-6, scaling like h², so a genuine operator.
- **C rank** gap s_{r+1}/s_r ≤ 1.7e-10. **Master rank on ker C:** s_2/s_1 ≤ 6.6e-12.
- **Gauge columns:** pure-gauge fit residual ≤ 2.4e-10 (201/401/801: 1.2e-8 / 2.1e-10 / 5.6e-12). Physical column 0.46–0.97, subsidiary columns ≥ 0.077.

**E1b: MISS of the registered bar** (minimum principal angle ≥ 1e-3 at s = 0.6 and 0.75). Each cell is measured minimum angle [M] / leading near-zone estimate z^(2l'+1)/((2l'+1)!!(2l'−1)!!) [H], with z = ωR and l' the highest Cartesian-harmonic content. Far column: ω = 0.725 / 1.661. The complex frequency agrees with ω = 1.661 to 3 digits.

| harmonic (l') | ω=0.725 s=0.6 | ω=0.725 s=0.75 | ω=1.661 s=0.6 | ω=1.661 s=0.75 | far s=0.95 (reported) |
|---|---|---|---|---|---|
| polar 2 (4) | 1.85e-10 / 4.5e-10 | 6.60e-8 / 1.1e-7 | 4.73e-7 / 7.8e-7 | 1.39e-4 / 1.9e-4 | 0.226 / 0.235 |
| polar 0 (2) | 1.16e-4 / 8.5e-5 | 2.28e-3 / 1.8e-3 | 9.79e-3 / 5.4e-3 | 0.139 / 0.115 | 0.496 / 0.236 |
| axial 1 (2) | 9.50e-5 / 8.5e-5 | 2.10e-3 / 1.8e-3 | 8.07e-3 / 5.4e-3 | 0.129 / 0.115 | 0.523 / 0.239 |
| axial 2 (3) | 1.43e-7 / 2.6e-7 | 1.39e-5 / 1.9e-5 | 6.59e-5 / 8.7e-5 | 5.30e-3 / 6.3e-3 | 0.521 / 0.239 |
| polar 1 (3) | 1.93e-7 / 2.6e-7 | 1.61e-5 / 1.9e-5 | 8.92e-5 / 8.7e-5 | 6.11e-3 / 6.3e-3 | 0.500 / 0.236 |

- [M] Measured exponents match 2l'+1 = 9/5/5/7/7: in ω, 9.5/5.4/5.4/7.4/7.4; between the cuts, 9.6 (polar 2) and 7.5 (axial 2). The angles do not depend on resolution: polar 2 at ω = 0.725, 201/401/801 = 2.67e-10 / 1.85e-10 / 1.93e-10 at s = 0.6 and 6.54e-8 / 6.60e-8 / 6.60e-8 at s = 0.75.
- **Is rank([S_out S_in]) = 2F resolved at the registered cuts?** Against the empirical numerical scale (401↔801 difference ≤ 1e-11, refinement 3e-13): yes, except polar l=2 at ω = 0.725, s = 0.6, where σ_min = 1.31e-10 is only 26× the 401↔801 difference and so falls short of the 1e3 rank margin (unresolved). The rigorous residual-based subspace bound, ≤ δ/s_F ≤ 1.6e-6 (Wedin), resolves rank 2F only where σ_min > 1.6e-3, which is few of the registered-cut entries.
- **What the miss implies [H]:** the outgoing and incoming selections are distinct. The small angles at the registered cuts are the continuum near zone, where outgoing and incoming waves of degree l' differ by about (ωR)^(2l'+1). A column admitted by both signs would give a zero angle at every radius; at s = 0.95 the smallest angle is 0.23. Entries meeting the bar: polar 0 and axial 1 at s = 0.75 (both ω) and at s = 0.6 (ω = 1.661); polar 1 and axial 2 at s = 0.75 for ω = 1.661; polar 2 nowhere. Where the continuum estimate is below 1e-3, even exact outgoing and incoming solutions cannot meet the bar at that cut [P]. The miss implies no closure defect.

## E2, real axis

[M] **Closure-sensitive: unwanted incoming master amplitude / outgoing, bar 1e-6.**

| Case | cut 1 | cut 2 |
|---|---|---|
| polar ω = 0.725 | 3.4e-9 | 3.0e-10 |
| axial ω = 0.725 | 2.5e-9 | 1.4e-10 |
| polar ω = 1.661 | 7.7e-11 | 1.4e-11 |
| axial ω = 1.661 | 4.5e-11 | 2.0e-11 |

Error bounds, separately: integration (tolerance 1e-10 vs 1e-12) ≤ 2.2e-8; asymptotic fit (R = 240 vs 120) ≤ 1.2e-11; series order (40 vs 45) 0. Worst upper bound 2.5e-8: a pass by 40×. Because that is within 100× of the bar, the ladder was run: polar cut 2 at 201/401/801 = 1.1e-8 / 3.0e-10 / 5.5e-11. The incoming sign is the exact time reverse (identical moduli, signed current −1.000000).

[M] **Instrument checks** (identities on C = 0 data, ruling 1), relative to the unit TT current (J_unit = 4.8e-7 at ω = 0.725, 3.7e-5 at ω = 1.661): gauge cross-work ≤ 2.3e-8 (201/401/801: 1.4e-6 / 2.3e-8 / 2.1e-10); DeWitt Gram cut 1 vs cut 2 ≤ 1.6e-8 (1.1e-6 / 1.6e-8 / 4.6e-10); |J_pp − J_master|/J_pp ≤ 5.7e-9; J_pp/(w_l ω|A|²) = 1.000000. Off the real axis the current is not conserved, so the same printouts at the complex ω (up to 3e-2) are not a bar.

## E3, complex ω = 1.66144677455 + 0.00081934163 i

[M] Sine of the angle between (Z, R∂*Z) of the selected physical column and the analytically continued outgoing pair: polar 1.5e-12 (cut 1) and 5.1e-12 (cut 2); axial 9.2e-13 and 5.8e-12. Incoming admixture from the real-radius fit ≤ 7.7e-11, integration error ≤ 2.3e-10. Bar 1e-6: pass.

## E4 wrong variants (each reproduces its known error)

[M]
- **(a) Propagation sign swapped:** the physical column becomes incoming. Signed current / w_l ω|A|² = −1.000000, i.e. relative error 2 against outgoing.
- **(b) Bare H_tt = outgoing Hankel × Y_20 at M = 0:** J_d(b,b)/(ω/64π) − 1 = −6.1e-10 and −1.6e-11 (DeWitt work 1/2 with zero TT). C(b) is nonzero (max 46 and 3.1), so b is excluded from ker C. At the N1 mass, reported only: the S combination with a bare e_t e_t Y_20 screen amplitude (fit residual 1.5e-15) has J_d at the cuts / (ω/32π)∮d(A,A) − 1 = −2.2e-9 and −5.0e-10.
- **(c) b mixed with a gauge column at M = 0:** J_d(b,g) = 3.149e-5 against the screen-amplitude prediction, relative 2.7e-9. Cross terms at phases 0 and π/2 match 2Re(e^{iα}X) to ≤ 4.9e-9.
- **(d) Native screen TT of the physical quadrupole (instrument check):** (zz mean/a)² = 16/225 to 5.1e-15; quadrupole purity 1.7e-16.

## Reported, not barred

[M] Real N1 donor snapshot, same native operator: harmonic leakage ≤ 1.9e-14; exterior metric and first jets differ from analytic Schwarzschild by ≤ 4.9e-5 (relative); mixed coefficient 8.4e-17. The analytic background therefore hides a radial off-shell error of about 5e-5, not harmonic mixing [P].

Lorenz-gauge log terms: no degradation seen. Gauge-fit and C-rank errors converge at about order 6 (1.2e-8 / 2.1e-10 / 5.6e-12), and the N1-mass bare column's cut current matches its screen amplitude to 2.2e-9.

## New code (scratch only), with search and nearest existing code

- **Y_l0, Martel–Poisson basis tensors, helicity patterns.** `rg -n -i "tensor.harmonic|moncrief|zerilli|regge|martel|master" src build-test/lorenz_im -g '*.f90'` finds only `stage1b/wave_work.f90:76-127` (l=2 TT seeds); uses native `helicity_components`.
- **Analytic isotropic Schwarzschild jets.** `rg -n -i "isotropic|schwarzschild" src -g '*.f90'` finds comments only; consumed by `prepare_point_geometry` (`src/perturbation/stationary_metric_mod.f90:130-206`).
- **Harmonic restriction of the native band** (`extract_exterior`, `block_entry`): calls `assemble_qnm_field_band`; no second assembly. **Native readout composition:** as `classify_qnm_root` (`qnm_mode_mod.f90:2598-2640`).
- **DeWitt current:** `rg -n -i "dewitt|green current|flux_form"` finds nothing. **MP masters and areal conversion:** rulings:39; nearest scratch `build-test/lorenz_im/charge.f90`.
- **RW/Zerilli series and propagation:** port of `wolfram/egal_fullgr_reference1d.wl:55-65,217-231` (the lane cannot run Wolfram), integrated with the existing `d02pcf` (`src/tool/nag_compat_mod.f90:107`); confirmed by the dispatcher replays.
- **Pure-gauge fit:** wraps `pure_gauge_metric`, as `stage1b/wave_work.f90:714-735`. **Screen amplitude:** copy of `qnm_mode_mod.f90:2659-2678` keeping the complex TT tensor. **LAPACK wrappers:** `lapack_interfaces_mod.f90:121-150`.
- **Wolfram** (`build-test/lorenz_im/wolfram/`): `exterior1_zerilli_reference.wls`, `exterior1_rw_series.wls` (v3), `exterior1_dewitt_normalisation.wls`. Earlier versions kept as `_v1`/`_v2`: v1 had `r_*)` closing a comment; RW v2 used Cancel on inexact coefficients.

## Harness fixes (standing authority) and resources

- `flat_checks` declared `gcol` with coefficient length instead of vector length. Diagnosed with `-fcheck=bounds`; the E4(c) numbers of `logs/flat-401.log` are void, and `logs/flat-401-final.log` holds the final results.
- The archived EOS table `neutral_N1_K100.dat` was extracted into `exterior1/runtime/eos/` for E0(c).

[M] `/usr/bin/time -l`, single thread, serial under the suite lock. Zero new swapouts in every run (233160 before and after); machine swap 2677 MB used throughout, pre-existing.

| Run | Wall (s) | Peak RSS (GiB) |
|---|---|---|
| E0(c) replay | 21.6 | 1.25 |
| n1 401 (final, bounds-checked) | 47.0 | 0.87 |
| flat 401 | 8.1 | 0.83 |
| donor 401 | 2.9 | 0.40 |
| n1 201 (ω1) | 4.0 | 0.43 |
| n1 801 (ω1) | 100.1 | 1.99 |
| build | 2.4 | 0.16 |

## Not checked

E5 (rotational mixing). The donor's own exterior as the probe background: only leakage and the metric difference were measured. Outgoing direction of non-physical columns beyond E1b: no independent propagation of the full reduced system. n_mu other than 8. Lorenz-gauge asymptotics near s = 1 for gauge and subsidiary columns beyond the cut checks. A 201/801 ladder at ω = 1.661 and complex ω, because no bar there is within 100×.

Scratch kept in `build-test/lorenz_im/exterior1/` (3.2 MB, with logs). Nothing committed.
