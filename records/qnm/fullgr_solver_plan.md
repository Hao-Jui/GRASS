# Full-GR general-m QNM solver: implementation plan — 2026-11-16

Plan lane (Opus), brief `~/.celephais/briefs/brief_fullgr_solver_plan_opus_20261115.md`.
Start HEAD `c6351341e6c7884422d2f9cf20931c37e5b079a3`; at writing `76b04da86f503043a0c4bd4debf5c26644e59ad8`
(the m=0 session landed f69a8bb, 94aef4f, bc18f7e, 8c8df29 and 76b04da: `src/qnm/quasiradial/radial_qnm_mod.f90`
with build-list entries `CMakeLists.txt:52`, `Makefile:47,97`; its stage-3a test is still uncommitted).
Mathematics: `records/qnm/fullgr_design.md` (cited "design:"). No code, run, build or agent here.
Labels: VERIFIED = read in the cited file at this HEAD; PROPOSED = plan decision;
ASSUMPTION = not checked; ODN = OWNER DECISION NEEDED. Continuation: `fullgr_solver_plan_2.md`
(P5–P9, stage ladder, end report).

Reuse searches run (rg, excluding Legacy_branches, build*, .claude):
`rg -n -i 'lorenz|de ?donder|harmonic gauge|divergence|dconnection|zgb|zge|complex\(wp\)' src`;
`rg -n -i 'vorticity|levi|epsilon\(' src`; `rg -n -i 'muller|secant|newton' src -l`;
`rg -n "^\s*include\s+'|^#include|^#define|^#if" src`; `rg -n 'linearized_ricci' src tests`;
`rg -n 'call (solve_band_system|select_physical_overlap|prepare_stationary_grid|surface_fitted_quadrature|make_trial_functions|field_jets|trace_reversed_stress|prepare_point_geometry)' src tests`;
`rg -l -i 'lindblom|detweiler|andersson|kokkotas|benhar|w-mode' records docs HANDOFF.md`; `ls ~/.celephais/briefs/refs/`.
Results used below: no Fortran Lorenz, divergence, vorticity, complex LAPACK or complex root
body; no include/preprocessor anywhere in src; only reference PDF offline is IL92.

## Settled by the records (cited, not reopened)

- Fields and rows: eleven interior `(h_ab,V)`, ten exterior `h_ab`; `Mred=E-K(C)` (ten),
  IL Eq. 30, `C_b=0` (design:16–31; `fullgr_einstein_2.md:63–80`).
- Admission: `s^2 not in [0,kappa^2]`; at `kappa=0` only `s!=0` (design:33–35).
- Surface: indicial roots 0 and 1-N (`fullgr_boundary_2.md:66–71`), second branch rejected
  (:128–141). The tailed EOS refuses Gamma>2 (`src/core/eos_mod.f90:116`), so N>=1 in code and
  the rejected branch is unbounded or logarithmic: a finite regular expansion of V selects the
  regular branch without a surface row (design:41: no `V0=0`, no `zeta=0`).
- Transmission `[h_ab]=[d_n h_ab]=0`, `C=0` both sides (`fullgr_surface_trace_2.md:126–129`):
  satisfied by a C1 solution on one global chart; no explicit surface rows for h.
- Centre/axis: Cartesian helicity coefficients `rho^|m-s| f_s(rho^2,z)` (`fullgr_boundary_3.md:17–35`).
- Infinity: `bar h ~ exp(-i omega R_*) A(theta)/R`, `R_*=R+2M log R` (`fullgr_boundary_3.md:153–157`).
- Pure-gauge diagnostics (Delta p/H, Delta rho, TT amplitude) necessary only
  (`fullgr_lorenz_attainment_3.md:32–47`); obstruction pairing bilinear, no conjugation (design:61).

## P1 — Module layout and ownership

Dependency one way: `src/qnm/potential` -> `src/qnm` (shared) -> `src/neutral` -> `src/core`,
`src/tool`. `src/qnm/quasiradial` (m=0 session) -> `src/qnm` (shared) -> `src/neutral`.
Interface convention (PROPOSED): shared bodies take a complex time factor `lambda` (`d_t -> lambda`)
and integer m (`d_phi -> i m`), never omega. Contract: `lambda=i omega` (design:12). m=0 session:
`lambda=s` of `axisymmetric_fluid_rows_mod.f90:12` (`exp(s t)`). No sign convention lives in a shared body.

| Path (procedures) | Content | Owner | Conflict with the m=0 brief |
|---|---|---|---|
| `src/neutral/nonaxisymmetric/stationary_metric_mod.f90` (`linearized_ricci`, optional outputs only) | expose the connection change `dGamma^a_bc` and its gradient, already formed at :483–499 | PROPOSED full-GR — **ODN** | its continuation item 1 earmarks "Lorenz outputs of linearized_ricci" for 3b/3c (`brief_m0_qnm_stage1_opus_20261115.md:153–154`) |
| `src/qnm/qnm_metric_rows_mod.f90` (`evaluate_qnm_metric_rows`, `pure_gauge_metric`) | ten trace-reversed reduced rows, `C_b`, `nabla_(a C_b)`, `nabla h`; pure-gauge jets `2 nabla_(a z_b)` | PROPOSED full-GR — **ODN** | 3b/3c would otherwise build Lorenz rows (m0 brief:17–19) |
| `src/qnm/qnm_tensor_grid_mod.f90` (`helicity_frame_jets`, `outgoing_phase`, `assemble_qnm_metric_band`) | tensor angular/centre discretisation, outgoing factor, band assembly | PROPOSED full-GR — **ODN** | 3b, 3c need the same tensor grid and exterior |
| `src/qnm/qnm_mode_mod.f90` (`solve_projected_qnm`, `muller_qnm_root`, `classify_qnm_root`) | Schur projection, complex root driver, gauge classifier | PROPOSED full-GR — **ODN** | 3b/3c eigen-driver |
| `src/qnm/potential/potential_closure_mod.f90` (`prepare_potential_point`, `evaluate_potential_closure`, `rigid_admission`) | IL potential closure: Q, F, flux, delta rho, delta T, Eq. 30 weak-form terms, admission | full-GR | none |
| `src/qnm/potential/potential_qnm_mod.f90` (`solve_potential_qnm`) | general-m driver (stage 3 on) | full-GR | none |
| `src/qnm/quasiradial/*`; displacement rows; real pencil; radial bodies (`radial_qnm_mod`, `prepare_radial_node`, `real_generalized_eigenpairs`) | m=0 closure | m=0 session | none |
| Stage 3 = nonrotating l=2 outgoing f/w deliverable + 1-D reference | one deliverable on the shared bodies | PROPOSED full-GR; the m=0 session's 3b becomes its displacement closure on the same bodies vs the same reference (two-closure check) — **ODN** | replaces m0 brief stage 3b (:18). **Alternative (one line): 3b is dropped and stage 3 here is the only nonrotating l=2 deliverable.** |

Why one deliverable (VERIFIED): at Omega=0, kappa=0 admits every m for omega!=0 (design:35), l=2
frequencies of a spherical star do not depend on m, and 3b uses the same Lorenz operator
(`m0_general_omega.md:84–96`). Under either owner outcome, or if the shared rows are assigned to the
m=0 session instead, the lanes below keep their scope, files and gates; only the committing session changes.

`linearized_ricci` call sites (rg at 76b04da): `stationary_metric_mod.f90:446` (`stationary_response`,
which feeds `solve_stationary_metric` and `project_stationary_trials` of `stationary_f_mode_mod.f90` and
the static tide); `tests/neutral/test_stationary_metric.f90:180`; `src/qnm/quasiradial/radial_qnm_mod.f90:241`.
Bitwise rule (PROPOSED): add two trailing `optional, intent(out)` dummies
(`connection_change(4,4,4)`, `connection_change_gradient(4,4,4,4)`), filled by copies of the
existing local arrays after the Ricci loop inside `if (present(...))`; no existing statement is
edited or reordered, so existing outputs are bitwise unchanged at every call site. Verified by the
byte rows of lane 1 (plan_2, P9). All Lorenz and `nabla h` contractions live in
`qnm_metric_rows_mod`, not in src/neutral: `C_b=g_bd g^ac dGamma^d_ac`;
`nabla_c h_bd=dGamma_bcd+dGamma_dcb` (lowered first index; one-line identities, checked by Wolfram in lane 1).

## P2 — Reuse map

| Operation | Existing body | Decision |
|---|---|---|
| point geometry, jets, inverse, connection | `prepare_point_geometry` `stationary_metric_mod.f90:130–206` | call as is |
| guarded stationary preparer | `prepare_stationary_point` :29–116 | cannot serve: refuses m outside 2..5 and Omega<=0 (:46–51), real `sigma_ut=m Omega u^t` (:75) |
| circular u, `grad ln u^t` | `circular_velocity` :118–128 | call as is |
| Ricci variation (complex, any jets) | `linearized_ricci` :469–513 | call as is + optional outputs (P1) |
| trace-reversed stress | `trace_reversed_stress` :451–467 (real `de,dp`, :453) | call twice by linearity: (Re de, Re dp, v, h) + i·(Im de, Im dp, 0, 0); exact, no constant term |
| stationary response rows | `stationary_response` :208–449 | cannot serve: SF six-field basis, `d_t=0`, m 2..5, no Lorenz term |
| m=0 displacement rows | `evaluate_axisymmetric_fluid_rows` `axisymmetric_fluid_rows_mod.f90:18` | other closure (m=0 session); not used here |
| EOS, H, c_s^2, H^2/K and surface limits | `pe_at_h(...,density_response)` `eos_mod.f90:605`; `eos_tail_state` :409–498 (limits :440–453); `p_at_e_dual` :531 | call as is |
| radial stencils, compactified chain | `deriv_s_and_ss_1d` `ope_eq_mod.f90:198–278` via `prepare_stationary_grid` `stationary_f_mode_mod.f90:519–527` | call as is |
| angular nodes, weights, background regrid and jets | `prepare_stationary_grid` :475–551 (`gauss_legendre(2 n_mu)` positive half :496–498; `regrid_fields` :544) | call as is (n_mu is an argument) |
| angular derivative matrices with sin^q, parity | `prepare_stationary_grid` :499–513 (exponent m, mu^2-even only) | parameterise in place: exponent q, parity p (byte-identical at q=m, p=0); src/neutral edit, stage-3 lane, **ODN** with P1 row 3 |
| field jets | `field_jets` :955–966 (real) | call as is on Re and Im |
| interpolation to quadrature nodes | `interp` `toolkit_mod.f90:188`, pattern `axisymmetric_neutral_mod.f90:659–667` | call as is on Re and Im |
| surface-fitted quadrature | `surface_fitted_quadrature` :395–463 | call as is |
| scalar trial basis for V | `make_trial_functions` `trial_functions_mod.f90:44–61` (m 2..5, l-m even) | call as is for stage 3 (m=2, even sector); parity offset and m=0,1 later, **ODN** (neutral refusals :32–36 kept) |
| banded solve, rcond, residual | `solve_band_system` :899–953 (real `dgbtrf`) | call as is on the real system of size 2N (2x2 blocks [Re,-Im;Im,Re]) |
| band assembly from unit jets | `solve_stationary_metric` :784–897 | cannot serve: coefficients from `stationary_response`, real, Dirichlet `outer_h`; pattern (`jet_map` :864–866, radial-major indices, band :826) reused in a new assembler |
| projected trial matrix | `project_stationary_trials` :258–393 | cannot serve (real stationary energy projection); pattern reused |
| real pencil eigenpairs | `real_generalized_eigenpairs` `f_mode_continuation_mod.f90:148–168` | cannot serve (real); declare `zggev`, `zgeev` in `lapack_interfaces_mod.f90` (:4–109 has none) |
| overlap selection | `select_physical_overlap` `f_mode_continuation_mod.f90:170–216` (real) | stage 4: parameterise in place for complex vectors after the m=0 lane releases the file, byte-gated, **ODN** |
| real root finders | `brent_core` (`brent_mod`), radial fit roots | cannot serve complex omega; new Muller |
| static exterior | `static_tide_exterior_pair` :772–782 | cannot serve: real omega=0 l=2 Schwarzschild pair |
| surface-truncated integrals | `surface_truncated_integrals` `analysis_mod.f90:236–277` | not needed (background-grid diagnostic) |
| I/O | `write_stationary_f_mode` :968 pattern | no writer before stage 4; tests print |

New procedures (search above; nearest body; why it cannot serve):
- `evaluate_qnm_metric_rows`, `pure_gauge_metric` — nearest `stationary_response`: restricted fields, no time
  jets, no Lorenz term.
- `prepare_potential_point` (u, `nabla u`, IL22 vorticity, IL23 Omega-vector, kappa^2, IL24 Q, `D_f`) — nearest
  Euler inverse `prepare_stationary_point:71–112` (real sigma, 4x4 `sigma g+nabla u` with the u-direction, LU).
  Lane 1 runs the discriminating check `Q_IL24 · M_existing|u-perp = q` at real `s=sigma_ut`; if it passes, the
  two are one operation by two algorithms and keeping both is an **ODN** deviation (reason: complex s and the
  admission determinant need the closed form; the neutral path is byte-pinned). If it fails, they are different
  operators and nothing is duplicated.
- `evaluate_potential_closure` (IL10 F, W, `v=iQW`, IL27 delta u, IL28 delta rho, flux `H Q^ab W_b`,
  `(H^2 s/K) V+(sH/2) q^ab h_ab`, `-(nabla_a p) Q^ab W_b`) — nearest: displacement rows (other closure).
- `rigid_admission` — nearest Wolfram only (`egal_fullgr_admission.wl`).
- `helicity_frame_jets`, `outgoing_phase`, `assemble_qnm_metric_band` — nearest the fixed bases of
  `stationary_response:281–340` and `potential_variation_metric:88–120`, and the assembler above.
- `solve_projected_qnm`, `muller_qnm_root`, `classify_qnm_root` — nearest `find_projected_mode` (real pencil,
  rejects complex pairs, `f_mode_continuation_mod.f90:13–143`); no complex root body exists.

## P3 — Discretisation (minimal scheme)

Unknowns. Metric: the ten Cartesian-helicity coefficients of design:37 in the flat cylindrical
orthonormal frame `(t, rho^, phi^, z^)` with `rho^=sin(theta) d_r+cos(theta) d_theta/r`,
`z^=cos(theta) d_r-sin(theta) d_theta/r`, `phi^=d_phi/(r sin theta)`: four spin 0 (`h_tt,h_tz,h_zz`, C0),
spin ±1 (`t`,`z` with `rho^ ± i phi^`), spin ±2 (C_±±) (`fullgr_boundary_3.md:19–34`). Frame factors are
explicit and smooth; `helicity_frame_jets` maps unit helicity jets to coordinate jets (value, d_r, d_theta,
second jets) for `evaluate_qnm_metric_rows`; `d_t`, `d_phi` enter through lambda and m.
V: the scalar trial expansion (`make_trial_functions`), not grid values.

Angular. Same half-sphere Gauss nodes as the neutral solvers (`stationary_f_mode_mod.f90:496–498`). The
GRASS background lives on mu in [0,1], so it is reflection symmetric by construction. The cylindrical frame
keeps helicity under z -> -z, so each coefficient has a definite parity `epsilon (-1)^(n_z)` in a sector
epsilon = ±1, with no pairing of s and -s. Each coefficient is `sin^q(theta) mu^p G(mu^2)` with `q=|m-s|`,
`p in {0,1}`: the existing angular construction with exponent q and parity p (P2). Sector decoupling is
not assumed: it is gate G-PAR of lane 1 (pointwise) and is asserted on the assembled operator in lane 2.

Centre. `C_s/r^(q+p)` is even in r (from the Cartesian smoothness of design:37; ASSUMPTION until lane 2's
G-FLAT and centre rows confirm it). Components with `q+p>=1` vanish at r=0: drop node 1 as the neutral
assembler does (`stationary_f_mode_mod.f90:863`). Components with `q+p=0` (s=m, z-even) carry one
centre unknown each, shared by all angular nodes.

Radial and exterior. GRASS grid `s in [0,SMAX]`, `r=r_e s/(1-s)`, `SMAX=1-1e-9` (`tests/CI/para_panel.f90:92`),
nodes 2..n_s, outgoing factor of P4. Ordering radial-major, angular inside, fields innermost
(`stationary_f_mode_mod.f90:833`). Radial reach is 5 (7-point one-sided rows at i=2, n-1,
`ope_eq_mod.f90:244–269`; reach loop `stationary_f_mode_mod.f90:533–538`), so
`band = 10((5+1) n_mu - 1) + 9`.

Surface. No surface node, no surface row: h is one C1 field (transmission above); V lives on trials; delta T
is formed on grid nodes with `H>0` and is zero outside. With N=1 (CI polytrope) delta rho jumps at the
surface (H^2/K finite, `eos_mod.f90:452`), with N>1 it vanishes there: expected surface-limited radial
order 2 (ASSUMPTION; precedent HANDOFF 2026-11-15 "O(h^2) surface kink").
Fluid row. Weak form of R30 on trial functions psi_i with the surface-fitted quadrature: the meridional
divergence term is integrated by parts; its surface flux `H Q^nb W_b psi` vanishes because H=0 and W is
finite on the regular branch (design:41). Only first jets of h enter (F, IL10). Killing-direction derivatives
of the divergence stay algebraic (lambda, m). The pairing is bilinear (no conjugate), as for the obstruction.

Complex storage. The complex band matrix is passed to `solve_band_system` as the real system of size 2N
with interleaved 2x2 blocks (`band_r=2 band+1`). It holds the matrix and its factors,
`(5 band_r+2)·2N·8` bytes (:917,:930); right-hand sides (nt <= 45) add < 1 %.

Memory per reflection sector, N = 10 (n_s-1) n_mu (estimate from those formulas; cap 10 GiB):

| n_mu | 401 points, real 2N | 401, native complex | 801 points, real 2N | 801, native complex |
|---:|---:|---:|---:|---:|
| 6 | 1.3 GiB | 0.6 | 2.6 | 1.3 |
| 8 | 2.3 | 1.1 | 4.6 | 2.3 |
| 10 | 3.6 | 1.8 | **7.2** | 3.6 |
| 12 | 5.2 | 2.6 | 10.3 **> cap** | 5.2 |
| 16 | 9.2 (marginal, 8 % under cap) | 4.6 | 18.3 > cap | 9.2 |
| 40 (CI MDIV-1) | 57.2 > cap | 28.6 > cap | 114 > cap | 57.2 > cap |

Largest configuration that fits with margin: 801 x n_mu=10 (7.2 GiB); at 401, n_mu=12 (5.2 GiB);
401 x 16 is a marginal pass. Stage 3 (spherical star, l=2) needs few angular nodes; PROPOSED n_mu=8,
one angular check at 10. If stages 4–5 need n_mu>10 at 801, the plan raises the in-place complex
conversion of `solve_band_system` as an owner request (call site `stationary_f_mode_mod.f90:895`; real
callers then pass complex data), not designed here. Wall per real factorisation, 8 N band_r^2 flops:
2.4e11 (401 x 8), 4.7e11 (801 x 8), i.e. tens of seconds at an assumed 5–20 GFLOP/s (ASSUMPTION).

## P4 — Exterior and outgoing condition

Recommendation (PROPOSED): one global grid to SMAX with a factored outgoing phase. Each helicity
coefficient is `C_s = chi(s) u_s` with `chi=(1-s) exp(-i omega phi(s))`,
`phi(s) = r_e s/(1-s) - 2 M log(1-s)` (= `r + 2M log(1+r/r_e)`: regular at r=0, `R_*` up to a constant at
infinity; the isotropic-to-areal shift is a constant). The `(1-s)` factor makes `u_s` finite at s->1
(`C_s ~ 1/r`). M is the background ADM mass in code length units (precedent `stationary_f_mode_mod.f90:30`;
the lane checks the unit). `chi` and its s-jets are explicit, entire in omega. The rotating `+i J m/R^2`
phase (`fullgr_boundary_3.md:179–182`) is smooth in 1-s and stays in `u_s`.
Damped sign `Im omega > 0` (design:58). No explicit continuation step: the discrete problem is defined for
every omega, and its roots in `Im omega>0` are the continued outgoing roots only if the device rejects the
incoming branch. The incoming branch in factored form is `exp(2 i omega phi)`. At real omega it oscillates
without limit at s->1 (excluded by smoothness). At `Im omega>0` it is smooth and flat at s->1, so grid
smoothness alone does not exclude it (analysis, ASSUMPTION). For small `Im omega r_e` it stays unresolved
on the grid and is excluded in practice; for `Im omega r_e = O(1)` it can be resolved.
**Deciding test: the first w-mode at stage 3.**
Falsifiers (any one refutes the device): (a) the w-mode misses the 1-D reference beyond its bar or does
not converge over 201/401/801; (b) the root moves beyond the bar when `phi -> phi + b s` (b = r_e; a
change of representation only); (c) the incoming variant `exp(+i omega phi)` reproduces the same root;
(d) spurious roots cluster near the w-mode and move with resolution.
Fallback if refuted (named, not designed): a vacuum exterior domain in `sigma=1/r` with a Chebyshev
spectral representation (`cheb_diff_matrix`, `src/tool/cheb_mod.f90:144`) joined C1 to the grid at a
vacuum radius. It represents analytic behaviour only. A complex-contour exterior is available only for the
nonrotating reference, not for the rotating background.
Lorenz amplitudes at infinity: all ten `u_s(1)` are free; the four leading Lorenz relations and the four
gauge amplitudes (`fullgr_boundary_3.md:155–160`) are not imposed. C is monitored up to s=SMAX (P5).
Nonradiative l=0,1 parts are carried by the same factored fields (no separate channel).
Row at the last node: the reduced rows in `u_s`, row-scaled by `solve_band_system` (:920–928). Named check
for lane 2: the scaled coefficients stay finite as s->SMAX. If they do not, replace that row by the
leading radiation row `(D_{R*} + i omega)(R bar h)=o(1)` (`fullgr_boundary_3.md:155–156`).
