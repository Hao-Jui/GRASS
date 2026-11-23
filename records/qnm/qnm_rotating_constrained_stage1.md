# Rotating constrained operator, stage 1a: the 2-D constrained work on spherical donors

[M] **STOP.** Two registered bars fail.

**S1b fails.** The new assembly and the prototype radial action converge to different limits. On the frozen 801 donor, the N1 F gap is 5.64e-5, 6.26e-5 and 6.39e-5 at receivers 201, 401 and 801: it does not fall, and it exceeds 5e-5 at 401.

**S3b fails, on its margin only.** Releasing the axial frame anchor gives exactly one null value. The next singular value is only 176 times the tolerance, against 1e3. The lapse release passes at 8.3e5 times.

S0, S1a, S2, S3a, S6b and S6d pass. The one discriminating observation attributes the S1b offset to the off-shell donor: at receiver 401 the N1 F gap falls 2.54e-4, 6.26e-5, 1.50e-5 for the 401, 801 and 1601 donors, by the same factor 4 as the donor's own residual of R₃ = 16πe and ΔN = 4πN(e+3p). No second construction was made.

[M] Base: detached HEAD `b2db74e7007b936116f9a2283f3a87be47c44413`, 49 commits behind dev `72a9020`; scratch only, production unchanged. Paths are relative to `build-test/lorenz_im/`. Bodies: `stage1/constrained_work.f90`, driver `stage1/driver.f90`, prototype integrand `stage1/ritz_pullback.f90`. Runs: `bash stage1/run-1a.sh <job>` (suite lock, 10 GiB watchdog, `/usr/bin/time -l`, one job at a time); logs in `logs/stage1-*.log`. Brief: `~/.celephais/briefs/brief_rotconstrained_stage1_opus_20261123.md` with Continuation 1.

## Problem as run

[P] **Unknowns and gauge.** The unknowns are z = (u, δN, w^r, w^θ, w^φ, b^r, b^θ, b^φ), with:
- h_ij = 4uγ_ij;
- δK^ij = λ(Lw)^ij, where (LW)_ij = D_iW_j + D_jW_i − (2/3)γ_ij D·W;
- δβ = λb;
- maximal slicing;
- t = p_TT = 0. This is exact for ℓ = 0. For ℓ ≥ 2 it is a CFC-like truncation, since U1 is not ruled.

[P] **Energy form.** The density is assembled as ½ qᵀBq for q = (fluid trial amplitudes x, z).

Static part, gravity terms:
- −√γ N |Du|²/2π − 6√γ N p u²;
- −√γ Du·DδN/2π − 2√γ e u δN.

Static part, matter terms:
- √γ (e+p)/(2N c²) Y², with Y = N c² D·ξ − ξ·∂N;
- the u-ξ terms: −6p u ξ·∂N − 6pN ξ·∂u − 6pN u D·ξ + 6N(e+p)c² u D·ξ;
- the u-u term: N(18(e+p)c² − 6p) u²;
- the δN terms: e ξ·∂δN − p δN D·ξ − 6p δN u.

Kinetic part T:
- √γ (e+p)/(2N) |ξ+b|²_γ;
- −κN√γ |Lw|² and −κ√γ (Lw)·(Lb), with κ = 1/16π.

Condensation and pencil:
- K = D0 − C0ᵀA0⁻¹C0 and M = D2 − C2ᵀA2⁻¹C2;
- the pencil is K x = ω² M x.

Line references: `constrained_work.f90:407-535`, with the coefficients at lines 448-472 and 494-530.

[P] **Symbolic checks.** Both were replayed by the dispatcher with exit 0.
- `wolfram/stage1_weak_constraint_adjoint_v2.wls`: the static density has the same Euler-Lagrange expressions in (u, δN, ξ^r, ξ^θ) as the exact second-order expansion of N√γ̃R̃₃/16π (γ̃ = (1+4u)γ, general static axisymmetric diagonal metric) and of the Lagrangian-label matter energy. This holds modulo R₃ = 16πe, ΔN = 4πN(e+3p) and the hydrostatic and barotropic identities. Gaps are {0,0,0} and {0,0,0,0}.
- `wolfram/stage1_spherical_reduction_v2.wls`: the assembled Hamiltonian row H obeys J′ = kH + βJ for J = δm|_R + 4πR²(e+p)X, with k = −4πR′/A and β = −4πrA³(e+p)/R′. So H = 0 with J(0) = 0 gives J = 0, the prototype's c = 0 relation.
- v1 failed for two script errors: VariationalMethods was not loaded, and v1 tested the wrong statement J′ = kH. Neither failure was in the row.
- Neither script carries a wrong variant.

[P] **Discretisation**, as registered in progress note 1:
- Fields are nodal on the 401×8 perturbation grid and are evaluated at quadrature points with the `interp_stencil` value and derivative weights (`src/tool/toolkit_mod.f90:322-347`).
- θ-derivatives use `angular_derivative_matrices` with the field's axis and parity powers (`src/perturbation/perturbation_grid_mod.f90:621-658`).
- Gravity terms use 4 Gauss points per grid interval over [0, SMAX] on every ray.
- Points that are physically single share an unknown. Scalars and φ-components at r = 0 share one unknown across rays; w^r = b^r = 0 at r = 0. At s = SMAX every field is Dirichlet 0, unless an anchor is released to one shared unknown.
- Solves use the band LU with symmetric equilibration and two refinement steps with quad-precision residuals. Backward error falls from 4.6e-18 to 6.1e-19.
- Ω ≠ 0 is refused. "General 2-D" (generic 3-metric, lapse and surface; no spherical shortcut) is therefore exercised only on spherical donors in this stage.

[M] **One change made before the registered runs, after a diagnosed defect (harness, not a density term).**
- Defect: with the fluid terms on the native cut-cell Gauss-Legendre nodes (`src/qnm/quasiradial/displacement_qnm_mod.f90:252-284`), the solved u violated J = 0 at 9.3e-2 of scale. The error was a grid-scale sign-alternating pattern: u′ went 4.58, 3.61, 3.02, 2.33 between r/r_e = 0.41 and 0.66 (`logs/stage1-n1-own401-debug2.log`).
- Cause: `interp_stencil` changes stencil at interval midpoints, so the nodal test functions jump there, and the GL nodes do not align with the jumps.
- Ruled out first: raising the gravity Gauss points 4 → 12 left J at 9.1e-2.
- Fix: the fluid terms now use Gauss points on half-intervals split at the switch points, clipped at the fitted surface. EOS state and trial jets are evaluated there with `uniform_background_enthalpy`, `pe_at_h`, `p_at_e_dual` and `make_trial_functions`, as `low/mesh.f90:11-65` and `prepare_displacement_qnm` do (`constrained_work.f90:932-1003`).
- Effect on N1 own-401: interior J fell to about 1e-7; the S1b F gap fell from 9.47e-3 to 2.54e-4; the matrix gaps fell from 2.9e-4 / 5.6e-6 to 2.4e-6 / 7.1e-7.
- Raising this quadrature to 12 points changed F by 3e-9.
- All registered bars below use this quadrature. No coefficient of the density was changed at any time.

## Bars (frozen donors unless "own"; receivers 201/401/801; trials (8,0) unless (5,2))

[M] **S0, pass.** The radial action reproduces N1 F/H1 0.7251487019698616 / 3.573517695031033 (relative 0 / 1.24e-16) and SLy 1.405121578145833 / 5.204615313583124 (3.16e-16 / 0). The f pole reproduces 1.6615157141112 + 8.2006674936502e-4 i in every printed digit. Logs: `logs/stage1-s0-known.log`, `logs/stage1-s0-quadrupole.log:14,16`.

[M] **S1a, pass on every run.**

| Run | skew K / M | Cholesky M | ‖Im ω‖/‖ω‖ F, H1 | affine at ω₃ = 1.3 | nodes F/H1 |
|---|---|---|---|---|---|
| N1 own 401 (8,0) | 3.8e-16 / 2.2e-16 | 0 | 0 / 0 | 6.4e-15 | 0 / 1 |
| SLy own 401 (8,0) | 1.9e-16 / 2.8e-16 | 0 | 0 / 0 | 4.6e-15 | 0 / 1 |
| N1 / SLy ladders, all receivers | ≤ 5.2e-16 | 0 | 0 / 0 | — | 0 / 1 |
| N1 (5,2), 6 radial columns | 6.5e-16 / 2.8e-16 | 0 | 0 / 0 | — | 0 / 1 |
| SLy (5,2), 6 radial columns | 4.1e-16 / 4.0e-16 | 0 | 0 / 0 | — | 0 / 1 |
| Unstable N1, own 401 and 801-donor ladder | ≤ 7.1e-16 | 0 | — | — | 0 / 1 |

For the unstable donor, ω² = −2.32447e-2 (own 401) and −2.33960e-2 / −2.33949e-2 (801-donor ladder, receivers 401 / 801). Re ω = 0 exactly.

[M] **S1b, fail.** The gap is the relative frequency gap to the prototype integrand (`low/low_ritz.f90:22-52`, unchanged) evaluated on the pulled-back X_j = R′ξ_j + 2u_jR.

| Frozen 801 donor | 201 | 401 | 801 | Verdict |
|---|---|---|---|---|
| N1 F | 5.640e-5 | 6.256e-5 | 6.390e-5 | rises; > 5e-5 at 401 |
| N1 H1 | 9.34e-7 | 1.40e-6 | 1.92e-6 | rises |
| SLy F | 2.350e-5 | 4.530e-5 | 4.322e-5 | does not fall twice |
| SLy H1 | 1.701e-5 | 5.640e-6 | 5.080e-6 | order 0.15 < 1 on 401→801 |
| Unstable N1, ‖ω‖ | 1.556e-3 | 1.674e-3 | 1.697e-3 | rises |
| Matrix gap K / M, N1 | 6.2e-7 / 1.8e-7 | 6.1e-7 / 1.8e-7 | 6.1e-7 / 1.8e-7 | flat |
| Matrix gap K / M, SLy | 4.8e-6 / 4.9e-7 | 7.6e-7 / 3.6e-7 | 7.6e-7 / 3.6e-7 | flat |

[M] **The new assembly converges, but not to the prototype.**
- N1 F (new): 0.72522294, 0.72522743, 0.72522838, order 2.2.
- N1 F (prototype on the pullback): 0.72518204, 0.72518206, 0.72518204.
- The residual ω² offset is about 7e-5 on both N1 donors, stable and unstable, and the near-marginal unstable root amplifies it.
- Own-donor 401 gaps (reported only): N1 F 2.54e-4, H1 7.2e-6; SLy F 1.70e-4, H1 1.9e-5; unstable 6.75e-3.

[M] **Diagnostics, reported only** (`driver.f90:debug_checks`):
- The pullback moves the prototype by at most 3e-7: native against pulled-back trial space, N1 at the 801 receiver 2e-10, SLy at 401 2.8e-7.
- Trace consistency div b − 6u is 1.7e-6, 1.2e-6, 1.2e-6 on the N1 ladder (flat) and 4.9e-6 own-401.
- The J relation holds to about 1e-7 for r < 0.95 r_e. Its maximum sits at the fitted surface: 7.7e-3, 3.9e-3, 2.0e-3 of scale on the N1 ladder, order 1.0.
- The donor's own residuals of R₃ = 16πe and ΔN = 4πN(e+3p) on 0.05 < r/r_e < 0.95: N1 own-401 3.9e-4 / 2.6e-4 and 801 donor 9.7e-5 / 6.6e-5; SLy 1.6e-3 / 1.4e-3 and 4.0e-4 / 3.6e-4.
- The exterior mass tail is ≤ 6e-6 of the interior u scale. [H] The surface J error halves per receiver doubling while the gap stays flat, so the surface discretisation does not set the plateau.

[M] **The one discriminating observation: the N1 1601 donor (`logs/stage1-discriminate-n1-donor1601.log`).** The predictions were registered in progress message 3: a donor-driven gap gives about 1.6e-5; a pullback- or quadrature-driven gap stays near 6e-5.

| Quantity at the 401 receiver | 401 donor | 801 donor | 1601 donor |
|---|---|---|---|
| F gap | 2.54e-4 | 6.26e-5 | 1.50e-5 |
| H1 gap | 7.2e-6 | 1.4e-6 | 1.2e-7 |
| Donor residual of R₃ = 16πe | 3.9e-4 | 9.7e-5 | 2.4e-5 |
| K-matrix gap | 2.4e-6 | 6.1e-7 | 1.5e-7 |
| div b − 6u | 4.9e-6 | 1.2e-6 | 3.3e-7 |

At the 801 receiver on the 1601 donor the F gap is 1.59e-5.

[M] **Reading.** The F gap falls 4.06× then 4.17×. The donor residual falls 4.0× then 4.0×. The ratio of gap to residual stays at 0.62 to 0.65.

[H] **Attribution: the off-shell donor.** Pullback and quadrature are excluded by the checks above. The cause is the off-shell donor residual, second order in the donor spacing. The assembly uses R₃ = 16πe, ΔN = 4πN(e+3p) and hydrostatics where the prototype uses its TOV simplification; on a donor that misses those equations at O(h²) the two forms differ at that order. The registered S1b bar, at 5e-5 and falling under receiver refinement on the 801 donor, sits below that donor's floor of 6.3e-5. Whether an identity-free or exactly on-shell donor closes the gap to receiver order was not checked.

[M] **S2, pass.** The whitened ratios LH/LL, HL/HH, LH/HH and HL/LL of K − ω²M (as `design3/mixed.f90:15-35`; (5,2), own 401) are:
- N1 at ω = 0.72530134: 2.80e-14, 1.20e-14, 1.20e-14, 2.80e-14;
- SLy at ω = 1.40602532: 2.05e-14, 8.87e-15, 8.87e-15, 2.05e-14.

The absolute cross norms are 4.1e-12 and 6.5e-12.

[M] **S3a, pass.** Matrix-free residuals of the weak constraint densities (`constrained_work.f90:776-895`), with the ratio ‖r_g‖/(‖H_g‖‖z‖ + ‖f_g‖), max over trials:

| Group | N1 | SLy |
|---|---|---|
| H | 7.3e-22 | 1.0e-21 |
| M_r | 3.7e-23 | 9.1e-23 |
| M_θ (no source from radial trials) | 1.5e-26 | 4.5e-26 |
| M_φ (unit compact axial current, 0.2 < r/r_e < 0.7) | 7.8e-25 | 1.5e-24 |

[H] As concern 3(a) predicted, the bar barely tests anything: ‖H_g‖ is dominated by the large compactified outer rows.

[M] **S3b, fail on the axial margin.** Rank uses inverse subspace iteration on the equilibrated band LU, with tolerance n·ε·σmax (`constrained_work.f90:610-702`).

| System, N1 own 401 | n | σ1, σ2 / σmax | below tolerance | next / tolerance | Verdict |
|---|---|---|---|---|---|
| Static, anchored | 6386 | 4.6e-7, 1.2e-6 | 0 | 3.3e5 | full rank |
| Static, lapse anchor released | 6387 | 2.7e-22, 1.2e-6 | 1 | 8.3e5 | pass |
| Kinetic, anchored | 19170 | 6.4e-10, 9.1e-10 | 0 | 151 | full rank |
| Kinetic, axial frame (w^φ) released | 19171 | 4.7e-18, 7.5e-10 | 1 | 176 | fail (< 1e3) |
| Kinetic, b^φ released (information only) | 19171 | 1.6e-16, 9.1e-10 | 1 | 214 | — |

SLy gives the same numbers to two digits (axial 177).

End rank:
- The four smallest kinetic Ritz vectors lie 100% in the last 5% of radial nodes, the outer end; the static ones lie 0.96, 0.04, 0.91 and 0.08 there.
- Their share in the first 5% (the centre) is ≤ 2e-4.
- A sawtooth (−1)^i on the first or last 20 nodes gives ‖A_s v‖/(‖v‖σmax) of 9.2e-2 / 6.0e-2 (static) and 1.0e-2 / 5.4e-2 (kinetic), centre / outer. The grid-scale envelope is seen at both ends.
- The U2 midpoint branch therefore did not apply.

[H] The small kinetic values are smooth far-zone modes, consistent with conformal-Killing directions of the nearly flat exterior pinned only by the single node at s = SMAX. An elliptic operator on an unbounded domain has no spectral gap. Not checked: how they scale with resolution.

[M] **Wrong variants, both fail as required.**
- S6b: dropping the metric-induced compression moves F from 0.72522743 to 2.22702674 (relative 2.07) at the frozen-donor 401 receiver. The requirement was > 100 × 6.26e-5. SLy moves by 1.65.
- S6d: a 0.01 rad L/H trial rotation raises LH/LL to 1.47e-3 (N1) and 1.84e-3 (SLy), against the 1e-5 requirement.

## New bodies and searches

[M] Searches run:
- `rg -n -i 'second.variation|saddle|hamiltonian_constraint|momentum_constraint|maximal' src -g '*.f90'` finds only `src/qnm/quasiradial/dirac_qnm_mod.f90:2,366` (strong projected rows; source and readout from different maps; no adjoint rows) and `src/neutral/axisymmetric/axisymmetric_fluid_rows_mod.f90:109-169` (basis second derivatives).
- `rg -n -i 'iterative refinement|inverse (subspace )?iteration|dgbtrf|dsytrf|singular value' src -g '*.f90'` finds only `src/perturbation/perturbation_grid_mod.f90:692`.

| New scratch body | Nearest existing body | Why it cannot serve |
|---|---|---|
| `assemble_constrained_work`, `ring_scatter`, `local_geometry`, `conformal_killing_map/form` | `project_dirac_rows`, `src/qnm/quasiradial/dirac_qnm_mod.f90:498-586` | Strong second-derivative rows, not one symmetric action with source = return transpose |
| `fluid_points_on_ray` | cut-cell nodes, `src/qnm/quasiradial/displacement_qnm_mod.f90:252-284` | Not aligned with the stencil switches (the defect above). It reuses the EOS and trial bodies listed above |
| `condense`, `equilibrate`, `band_residual_qp` | `solve_band_system`, `src/perturbation/perturbation_grid_mod.f90:660-714` | Row-scaled single solve. S1a needed symmetric scaling and refined solves. For a landing, merge into it |
| `rank_probe` | none | Dense SVD (`low/mesh.f90:143`) does not fit about 25k unknowns |
| `constraint_residuals`, `trace_consistency`, `axial_current_rhs` | — | Scratch diagnostics |
| `ritz_pullback` | `low/low_ritz.f90:22-52` | Same integrand, X supplied |
| driver | `low/driver-known.f90:93-105`, `control-driver.f90:72-79`, `design3/mixed.f90:15-35` | Extends them |

## Resources (per job class; zero swaps in all 19 timed jobs)

| Job class | Jobs | Wall (s) | Peak RSS |
|---|---|---|---|
| Scratch build | 1 | 3.2 | 152 MB |
| S0 known, two stars | 1 | 1.5 | 87 MB |
| S0 f pole | 1 | 21.2 | 1.08 GB |
| Frozen-donor ladder, 3 receivers, one star | 3 | 33.8-40.3 | 2.85 GB |
| Own 401 with rank, residual and affine | 2 | 41.9-43.2 | 2.15 GB |
| Own unstable 401 | 1 | 9.2 | 0.85 GB |
| (5,2) mixed | 2 | 29.6-29.8 | 0.87 GB |
| Discriminating 1601 donor, 2 receivers | 1 | 28.4 | 2.50 GB |

## Not checked

- Anything at Ω ≠ 0; the ℓ ≥ 2 sector with TT data (U1); stage 1b (lift, exterior, S4, S5).
- Resolution scaling of the outer-edge near-null cluster; SLy at the 1601 donor.
- Whether a fully on-shell (or identity-free) donor closes the S1b offset.
- Debugging runs `logs/stage1-n1-own401-*` and `logs/stage1-debug*` precede the registered runs; they are listed and their numbers are superseded.
