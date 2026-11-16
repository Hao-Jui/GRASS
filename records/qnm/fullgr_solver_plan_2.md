# Full-GR general-m QNM solver plan, continued — 2026-11-16

Continuation of [P1–P4](fullgr_solver_plan.md). Same labels (VERIFIED, PROPOSED, ASSUMPTION, ODN).

## P5 — Gauge in the discrete system

Decision (PROPOSED): a square reduced system, with ten trace-reversed reduced rows plus the weak-form R30
for eleven fields, and C_b monitored. No explicit C rows.
- Row form: `delta R_ab - nabla_(a C_b) - 8 pi delta(T_ab - g_ab T/2)` is the background trace reversal of
  `Mred_ab=E_ab-K(C)_ab` (design:27–28). The trace reversal of `K(C)` is `nabla_(a C_b)`; the remaining
  difference is proportional to the background Einstein residual (BG-E1, `fullgr_einstein_4.md:126–133`).
  This is the house form (`stationary_response:446–447`) and reuses `trace_reversed_stress`. Named check
  W-TR (lane 1, Wolfram): exact equality modulo BG-E1. Decision it changes: if W-TR fails, rows are
  assembled in the E form of design:28.
- Why no explicit C rows: 15 rows for 11 fields break the square band LU and the scalar root function. The
  reduced system already contains `L1 C/2`, and explicit C=0 is the physical restriction (design:84). Its
  determinant symbol is `-H P^10 Q(k,k)/1024` (`fullgr_gauge_2.md:49–50`); local complementing is
  delivered (design:86).
- Residual gauge: `h -> h+2 nabla_(a z_b)` maps reduced solutions to reduced solutions iff `L1 z=0`
  (`fullgr_gauge_2.md:147–181`). With regular centre and axis, C1 traces and the outgoing factor, that kernel
  is K_vec, empty off the vector-resonance set (design:60–63). The four residual fields are therefore fixed by
  the same data; nothing extra is imposed.
- Spurious roots: pure-gauge (`h=2 nabla W`, W in K_vec) and constraint-violating (`0 != C` in K_vec) roots
  occur only at vector resonances (`fullgr_lorenz_attainment_3.md:6–30`; design:64).
- `classify_qnm_root` at each converged root omega*:
  1. C ratio: weighted `||C||/||nabla h||` over the grid; for a physical root it must fall with resolution.
  2. Vector-resonance test: assemble the 4-field operator `L1(omega*)` through the same rows, using
     `C[2 nabla_(a z_b)] = L1 z` (`fullgr_gauge_2.md:147–149`). C needs only first jets of h, so
     `pure_gauge_metric` supplies them from z jets and background `ddg`. Solve through `solve_band_system`
     with rcond. rcond at omega* within a factor 10 of its values at `omega*(1±1e-3)` means not a
     resonance, so the root is physical.
  3. If `L1(omega*)` is singular: take its null vector W, project h onto `2 nabla W`, and evaluate the A6
     diagnostics (Delta p/H at surface nodes, Delta rho, TT part of `u_s(1)`). A pure-gauge root is excluded.
     Anything else is a "resonant physical candidate" whose coverage depends on O_W (design:158): STOP and
     report. Surface Delta p/H vanishes on every regular branch (design:92), so it is never sufficient.

## P6 — Eigen-solve

`T(omega) x = 0` is rational in omega (Q poles at `s=0,±kappa`, excluded by admission), carries the entire
factor chi, is non-self-adjoint, and has no polynomial linearisation with the same domain (design:97–98).
Route (PROPOSED): project onto the trial space, then run Muller on one selected eigenvalue.
1. For each trial `V=psi_j` (j=1..nt): metric rows `B(omega) u_j = -c_j(omega)`, the delta T source of
   psi_j. One real 2N factorisation per omega, nt right-hand sides (`solve_band_system`).
2. `S_ij(omega) = <psi_i, R30[psi_j, h_j]>` from the jets of `h_j` at surface-fitted nodes (`field_jets`,
   `interp` on Re/Im, pattern `axisymmetric_neutral_mod.f90:659–667`) and `evaluate_potential_closure`.
   `G_ij=<psi_i,psi_j>` with the quadrature volume weights. Bilinear throughout.
3. `zggev(S,G)` (new declared interface). Stage 3 selects the smallest |lambda| (isolated root). Stage 4
   selects by complex V-overlap with the previous step.
4. `muller_qnm_root`: complex Muller on `f(omega)=lambda_sel(omega)`, starts `omega0(1±1e-3)`, stop at
   `|d omega|/|omega| <= 1e-10`, at most 30 iterations, otherwise a non-convergence status.
Not chosen: the determinant (the 2N real embedding gives |det|^2, losing the phase, with over/underflow);
contour integrals (many factorisations per contour); inverse iteration on a linearised pencil (none exists).
`lambda_sel` has poles where `det B(omega)=0` (metric resonances at fixed V). `det T = det B · det S`
assumes such poles do not coincide with roots generically (ASSUMPTION); a root within 1e-6 (relative) of a
detected pole is reported. Continuation in rotation (stage 4): equilibria at fixed central density and
decreasing axis ratio; predictor = quadratic extrapolation of the last three roots; selection by overlap
(the principle of `select_physical_overlap`, `f_mode_continuation_mod.f90:170–216`, complex after its
in-place parameterisation, ODN); branch lost -> stop. No lowest-frequency selection.

## P7 — Stage ladder

Reference values for N=1 K=100 l=2 complex frequencies: **not verifiable offline** (only the IL92 PDF is in
`~/.celephais/briefs/refs/`). The barred reference is a disposable Wolfram 1-D integrator (evidence tooling of
lane 3, stored with its logs under `records/qnm/`, not production). It reuses the held Detweiler–Lindblom polar
rows of `wolfram/egal_m0_general_omega.wl`, section `polar`, which are verified against all ten Einstein rows
(`m0_general_omega_limits.md:77–101`). It uses an analytic N=1 K=100 TOV star at the GRASS central density and
a Zerilli exterior on a complex contour, matched to the outgoing series. Run only through
`/Users/horay/ptmp/Formosa/developer/wolfram_run.sh`; estimate < 1.5 GiB (polar section precedent peak 1438
MiB, `m0_general_omega_limits.md:102`). Self-check R0: each root is invariant under two contour angles and two
step/precision settings to 1e-8 relative. Its M and R against the GRASS model are reported (table EOS vs
analytic). Literature values, if quoted, once and labelled unverified.

| Stage, lane | Deliverable | Known answer | Bar (measure) | Wrong variant | Memory, wall |
|---|---|---|---|---|---|
| 1, lane 1 | optional outputs of `linearized_ricci`; `evaluate_qnm_metric_rows` | K1: conformal identity `h=2fg`, f carrying complex lambda and m (extend `test_stationary_metric.f90:160–191`, today `grad(1)=0`, :162); K2: Wolfram exact delta R (10), C (4), `nabla_(a C_b)` (10), `nabla h` at 3 rational rotating points, ten independent h jets, m in {0,2,3}; W-TR | K1: max entry gap / f <= 2e-11 (existing bar :190); K2: relative gap per entry <= 1e-12 (precedent `test_axisymmetric_fluid_rows`) | `lambda -> -lambda` misses K2 by > 1e-3; dropping the t–phi mixed jet fails K1 | < 0.1 GB; Wolfram < 1.5 GiB (E1/E2 precedent 609 MB, `fullgr_einstein_3.md:19`) |
| 2, lane 1 | `potential_closure_mod` pointwise | Q·M_IL20 = q on u-perp (Fortran internal); Omega=0 gives Q=q/s (`fullgr_boundary_2.md:100–106`); Wolfram exact Q, F, flux `HQW`, zeroth-order terms, delta u, delta rho, delta T at the K2 points; kappa^2 from IL22 vs the regular closed form (`fullgr_admission.md:157–160`); Q_IL24 vs existing Euler matrix at real s (P2) | identities 1e-13 relative; Wolfram 1e-12 relative; admission refusals at s=0, ±kappa, real 0<\|s\|<kappa, passes nonreal and \|s\|>kappa, at kappa=0 only s=0 | `Q^ab <-> Q^ba` in the flux (design:107) misses by > 1e-3 at a rotating point | as stage 1 |
| 3a, lane 2 | `qnm_tensor_grid_mod`: frame jets, (q,p) angular matrices, centre unknowns, chi, real 2N assembly | G-FLAT: flat background, exact outgoing pure-gauge solution `h=2 d_a d_b chi`, `chi=exp(i omega t) h_2^(2)(omega r) Y_2m`, satisfies all rows at complex omega (`delta R=0`, `C=Box d chi=0`), residual on nodes r > r_e/4 (chi is singular at r=0); G-PAR2: sector closure of the assembled operator; last-row finiteness check (P4) | G-FLAT residual decreases at 201, 401, 801 (slope reported, no order claim beyond three points); G-PAR2 exact zeros | incoming phase in G-FLAT: residual does not decrease | 401 x 8: 2.3 GiB; 801 x 8: 4.6 GiB |
| 3b, lane 3 | `potential_qnm_mod`, `qnm_mode_mod`, reference (evidence) | 1-D reference at e_c = 2.0e15 (stable, `tests/neutral/m0_radial.nml:3`), m=2, even sector, n_mu=8 | f: \|Re d omega\|/\|omega\| <= 1e-3, \|Im d omega\|/\|Im omega\| <= 0.1; **w (deciding test of P4)**: \|d omega\|/\|omega\| <= 1e-2 and the 401–801 gap below the 201–401 gap; P4 falsifiers (b)–(d) once each at 401; G-CONJ m=-2 at 201: `omega_-2 = -conj(omega_2)` to 1e-9 relative (root tolerance 1e-10); G-ANG n_mu 8 vs 10 at 401 once; G-CLS classifier on both roots; G-TWO (only under the proposed ownership): m=0 displacement closure on the same bodies, same bars | as stated; Im bar marginal-pass rule within 10 % | drop F (IL10) in the weak form: f-mode moves > 100x its bar; incoming phase: no root within the bar | as 3a; ~16 roots x ~10 evaluations, tens of s to ~2 min each (ASSUMPTION) |

CTest scope: lane 1 one program `test_qnm_pointwise`. Lane 3 adds one CI row (201 x 6, f-mode only,
<= 240 s, TIMEOUT 240 as the neutral rows). The resolution, angular, falsifier and w-mode runs go in a
disposable driver, with tables in the record.

Stage 4 (one paragraph): slow rotation, m=±2, prograde and retrograde f branches continued from the stage-3
roots in Omega steps on equilibria at fixed e_c (P6). Each step reports per-node admission (`rigid_admission`,
minimum `dist(s^2,[0,kappa^2])/|s(s^2-kappa^2)|`, design:69) and the classifier. Checks: the exact conjugation
symmetry, and continuity of roots to the stage-3 values as Omega -> 0. Literature slow-rotation splittings are
not offline-verifiable and are reported only. It needs the complex overlap (ODN) and the odd sector only for
axial branches; trial parity offset (ODN).

Stage 5 (one paragraph): rapid rotation along the same sequences to the stored-node admission limit
(design:73–79), with per-mode admission reported at every step. Re omega of the m=2 f-branch must approach
zero toward the neutral solver's root (`src/neutral`; owner ruling HANDOFF 2026-11-15 "IL full-GR formulation
excludes zero frequency"): continuity is checked from omega != 0 only, never at omega=0. Angular need decides
n_mu; if more than 10 at 801, the owner request of P3 applies.

## P8 — What stays assumed, and the symptom of each failure

| Assumption | Observable symptom in the solver |
|---|---|
| ASSUMED (Fredholm), outgoing vector realisation (design:61) | roots that do not converge with resolution; a band of small `min|lambda|` with no isolated zero; dependence on the phase parameter b (P4) |
| ASSUMED (weighted theory), `x^N` endpoint (design:87) | trial-size stall: roots not converging in (j,k); growth of `cond(G)` or of `S` with trial size; V oscillating near the surface |
| Physical coverage at a vector resonance needs `O_W=0` (design:63) | a branch disappearing or jumping near an omega where `L1` is singular; classifier case 3 (STOP) |
| Discrete background not exactly on-shell (W-TR modulo BG-E1) | C ratio at a physical root not falling with resolution |
| Outgoing selection by the factored phase (P4) | P4 falsifiers (a)–(d), first seen on the w-mode |
| Sector decoupling (G-PAR, G-PAR2) | nonzero cross-sector entries; omega differing between equivalent sector bases |
| Real-s targets inside the inertial window (design:69) | `rigid_admission` refusal; ill-conditioning growing like `1/Im s` |

## P9 — First implementation lane (lane 1)

Model: Opus (layout change: new `src/qnm` shared module and closure directory, build lists, a new test).
Worktree: detached, off the dev tip, because the m=0 lane works uncommitted in the main checkout. Start
with `git rev-parse HEAD`. Scope: stages 1 and 2, pointwise only (no grid, no solve).
Files: `src/neutral/nonaxisymmetric/stationary_metric_mod.f90` (optional outputs only, P1);
new `src/qnm/qnm_metric_rows_mod.f90`, `src/qnm/potential/potential_closure_mod.f90`,
`tests/qnm/test_qnm_pointwise.f90`, `tests/reference/qnm_pointwise.ref`, `wolfram/egal_fullgr_pointwise.wl`
(held-source imports only: `egal_fullgr_einstein.wl`, `egal_fullgr_gauge.wl`, `egal_il92_full_gr.wl`). Build lists:
`CMakeLists.txt:41–52`, `Makefile` SOURCES, `tests/CMakeLists.txt`, one `docs/TESTING.md` row. These sit
next to the m=0 entries (`CMakeLists.txt:52`, `Makefile:47,97`, landed 76b04da): list-line merge at harvest.
Procedures: `evaluate_qnm_metric_rows`, `pure_gauge_metric`, `prepare_potential_point`,
`evaluate_potential_closure`, `rigid_admission`, plus the two optional dummies of `linearized_ricci`.
Gates (each once, scope as stated):
1. K1 conformal identity, complex lambda, m in {0,2,3}: bar 2e-11.
2. K2 Wolfram pointwise, metric and closure rows: bar 1e-12 per entry.
3. W-TR (Wolfram): trace-reversed rows = trace reversal of Mred modulo BG-E1.
4. Q·M = q and Omega=0 Q = q/s: 1e-13. Q_IL24 vs the existing Euler matrix at real s: report the outcome
   (decides the P2 deviation).
5. Admission refusals and passes as in P7; kappa from two formulas: 1e-13.
6. G-PAR: rows at mirrored points with reflected background jets (pattern `test_axisymmetric_fluid_rows.f90:59`),
   predicted parity per row and component: 1e-13.
7. Wrong variants: `lambda -> -lambda`, dropped t–phi jet, `Q^ab <-> Q^ba`: must fail.
8. Refusals: non-finite input, H<=0 or K<=0 in the closure, admission failure: non-OK status, no finite output.
9. Bitwise (arithmetic reach = callers of `linearized_ricci`): `test_stationary_metric` stdout,
   `physical_f_mode_{newtonian,relativistic,fixed_mass,weighted_normalization}` outputs (relativistic md5
   566cb19de75ae99c53e3b31e39a0071a per commit 94aef4f), `test_static_tide`, `test_static_tide_low_compactness`,
   and the m=0 radial QNM test (`radial_qnm_mod.f90:241` calls `linearized_ricci`) once it has landed.
   One sentinel outside reach: `test_m0_radial` stdout.
Must not touch: `src/qnm/quasiradial/*`, `axisymmetric_fluid_rows_mod.f90`, `radial_neutral_mod.f90`,
`f_mode_continuation_mod.f90`, `trial_functions_mod.f90`, `stationary_f_mode_mod.f90` (the angular extraction is
lane 2's), the m=0 tests and namelists, `src/para_panel.f90`.
Cost: Fortran < 0.1 GB, Wolfram < 1.5 GiB per section through `wolfram_run.sh`, lane <= 4 h; one build dir,
`-j 2`, serialized suite lock.
STOP on: K1 or K2 failing after a harness check (rows wrong); W-TR failing (decides the row form); G-PAR
failing (sector design).

## Top risks

1. The outgoing device may not reject the incoming branch for strongly damped modes (P4). The w-mode
   decides it; the Chebyshev exterior fallback is new code.
2. Angular need at rapid rotation may exceed n_mu=10 at 801 points (real 2N storage over the cap), which
   requires the owner request for in-place complex `solve_band_system`.
3. Accuracy of Im omega for the f-mode: tiny relative to Re omega, limited by the N=1 surface kink (order 2)
   and trial truncation. The 0.1 bar may be marginal. Cross-session contention on `linearized_ricci` and the
   build lists is the procedural risk; it is decided by the ODN rows.

Unverified here: every number above marked ASSUMPTION; sector decoupling (gate); the Wolfram reference's
existence of converged roots; the Q_IL24 vs Euler-matrix equivalence; all literature values.
