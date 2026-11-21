# IL potential QNM solver: structure and acceleration research — part 2

[Part 1](il_algorithm_research.md): scope, profile, exact structure, exact fast evaluation. Labels as there.

## 4. Fewer factorizations per root: exact derivative [M]

With the coefficient form, dS/d lambda comes from the factorization already made: U' = A^-1 (B' - A' U) (18 more
solves, 0.085 s at 401x8, and sparse products), then S' by the same quadrature maps. `il_bench ... newton`:
- dS against a central difference of S (step 1e-5 relative): 1.2e-10 (401x8), 1.4e-10, 2.2e-10, 2.1e-9 (201x8,
  three cases): the difference is the truncation of the finite difference.
- Newton on the smallest eigenvalue, mu' = y^H S' x / y^H G x (left and right vectors of the pencil), against the
  production `muller_qnm_root` driving the same fast evaluation, both to a relative step of 1e-10:

| predictor error | Newton factorizations | Muller evaluations |
|---|---:|---:|
| 1e-4 | 3 | 5 |
| 1e-3 | 3 | 5 |
| 1e-2 | 4 | 6 |
| 3e-2 | 4 | 7 |

  Identical counts for nonrotating 401x8, nonrotating 201x8, axis 0.84 m=+2 and axis 0.88 m=-2 (201x8); both
  drivers end within 8e-14 of the reference root (Newton run to stagnation). The 401x8 Newton root 1.661502057103645 + 8.201080769901e-4 i is
  1.3e-11 from the lane-4 production root (1.6615020570817 + 8.2010807761e-4 i).
- Cost of an evaluation with derivative in the prototype 1.46 s (401x8) against 1.0 s without; 0.26 s of the
  difference is the full-storage combination of A'. [P] 0.95 s with sparse terms.
- Stored production logs (`fullgr_qnm_lane5_evidence`, 19 roots): Muller iteration counts 2-14 (median 4), i.e.
  5-17 evaluations per root (median 7); Newton needs no three-point start.

## 5. Band surveys: projection model of the metric response [M]

SUPERSEDED IN PART 2026-11-21 (`il_phase3b.md`): on the full survey band [0.3, 11.5] at 401x8 the model with 6
Hermite snapshots reaches only 9.4e-7 (fixed row scale, Galerkin), certification stays at two true calls per root,
and the projected survey wall is 0.86x baseline (0.63x only with a counted, unbuilt evaluation and no guard):
NO-GO as a survey speed-up. The tables below stand for what they measure (bands of width 3-4, 201x8).

Idea: S = D + C U. D, C, B and A are exact and cheap at any frequency (section 2); only U(lambda) = A^-1 B
needs factorizations. Sample U and U' at K frequencies, span V, and at any other frequency solve the projected
system (row-scaled; least squares or Galerkin) and form S with the exact closure.
`il_bench ... model 201 8 8 1 <lo> <hi> <axis> 2`: K Chebyshev sample points in the band, largest relative
Frobenius error of S over 15 held-out real frequencies; "Chebyshev" is entrywise interpolation of S through
that many true samples (what a windowed sampling rule does).

| factorizations | nonrotating [1.2, 5.2] (4 roots): values + derivatives | values only | axis 0.84 m=+2 [0.35, 3.35]: values + derivatives | values only |
|---:|---:|---:|---:|---:|
| 2 | 2.6e-5 | 6.9e-4 | 3.1e-5 | 7.8e-4 |
| 3 | 6.1e-8 | 9.1e-5 | 5.4e-7 | 9.6e-5 |
| 4 | 2.0e-9 | 1.2e-5 | 2.0e-8 | 2.0e-5 |
| 5 | 4.9e-10 | 6.3e-7 | 9.9e-10 | 2.9e-6 |
| 6 | 9.1e-11 | 3.7e-8 | 1.8e-10 | 7.0e-7 |
| 7 | 4.4e-12 | 2.9e-9 | 1.6e-11 | 1.4e-7 |
| 8 | 1.6e-13 | 1.1e-9 | 2.6e-12 | 2.3e-8 |

| true samples of S, Chebyshev | 4 | 8 | 12 | 16 | 20 | 24 | 28 |
|---|---:|---:|---:|---:|---:|---:|---:|
| nonrotating | 3.4e-2 | 5.0e-4 | 7.3e-6 | 1.2e-7 | 1.9e-9 | 2.5e-11 | 4.0e-13 |
| axis 0.84 | 1.5e-2 | 1.6e-4 | 2.0e-6 | 3.5e-8 | 5.2e-10 | 1.1e-11 | 2.5e-13 |

- A model of the whole band to 1e-9 takes 4-5 factorizations with derivatives against 20 true samples: a factor
  3.4-5 in factorizations at equal accuracy (each carries one extra solve set, +13 %).
- Galerkin with the same basis is as accurate as least squares (axis 0.84, values + derivatives: 1.0e-8, 8.2e-10,
  5.3e-10, 2.5e-11, 2.3e-12 at K = 4..8), so the projected operator can be precomputed term by term.
- The node poles of the rotating case spanned omega in [-2.445, -0.229] (corotation -1.337); the band started
  0.58 above them.
- Not built: the cheap reduced evaluation (the experiment forms A V at every test frequency, about 1 s), root
  extraction from the model, any window nearer the refused band, 401, more than one window.

## 6. One setup for both signs of m [M]

Production evaluations at axis 0.88, 201x8: mu_{m=-2}(2.2 + 0.05 i) = -0.7397748750857 + 0.3674337886314 i and
mu_{m=+2}(-2.2 + 0.05 i) = +0.7397748750852 + 0.3674337886319 i, i.e. mu_{-m}(omega) = -conj(mu_m(-conj omega))
to 5e-13; at the m=-2 root 2.288984212248 + 6.057988515e-3 i the m=+2 pencil at -conj(root) has |mu| = 1.4e-13.
The prograde branch is the set of roots of the m > 0 pencil with Re omega < 0: no second setup, no second
coefficient form. (The harness already tests this as a symmetry, `conjugate` mode; it is not used to save work.)

## 7. Reusing a factorization at a nearby frequency [M], conflicts with a standing ruling

Stationary refinement U <- U + A(l0)^-1 (B(l1) - A(l1) U) from the first-order prediction U(l0) + (l1 - l0) U'(l0),
401x8 nonrotating, to an unscaled relative residual of 1e-13: 2, 3, 4, 7, 22 corrections for |l1/l0 - 1| = 1e-4,
1e-3, 1e-2, 5e-2, 0.2; S equals the freshly factorized S to 9e-16 .. 2e-15 in every case; 0.37, 0.52, 0.67 s for
the first three against 1.0 s fresh (prototype, dense products). 201x8: 1-2, 2-3, 3-5 corrections (three cases).
Conflict: HANDOFF 2026-11-21 drops factor reuse in the m=0 certification (refinement stalled at 4e-13..1.4e-12
against a 1e-13 bar on the row-scaled residual, where a fresh solve sits at 5.5e-13 [M here, :241]). The present
measurement uses a different measure (S against the fresh S) and does not overturn that ruling. It only supports
using a stale factorization for intermediate, uncertified Newton iterates, with the final evaluation freshly
factorized. Worth at most one factorization per root; ranked last.

## 8. Investigated and ruled out, or not pursued

| route | verdict | basis |
|---|---|---|
| coefficients by black-box rational fit | refuted | [M] 2.6e-9, 6.7e-9 beside the band (section 3) |
| deflating S by the known node poles; "U is analytic across the band" | refuted | symbolic identity 4: poles of U shift by g |
| single-point Taylor model of a window | not reopened | standing m=0 refutation (HANDOFF 2026-11-20); for IL the node poles add singularities at the band edge. Derivatives are used here only inside a projection (section 5) or for Newton |
| Krylov for the metric solve at a general sample | standing verdict kept | QNM-ALG count; only the near-frequency refinement of section 7 behaves differently |
| exterior Dirichlet-to-Neumann elimination | standing verdict kept | lambda-dependent, nothing reusable |
| sharing between different \|m\| | none in A | axis exponents \|m - s\| change the angular matrices (`helicity_powers`); only background data and section 6 |
| angular (l) decoupling of the blocks | exact only at Omega = 0 | IL exists for rotating stars; not measured |
| single-precision factorization with refinement | not pursued | rcond 5.8e-7 [M] times single epsilon is about 0.1: no reliable contraction |
| narrower block-banded LU (one radial node per block) | not measured | [P] 1.7x fewer flops, smaller BLAS blocks; reopen when the factorization is > 90 % of the wall |
| fluid velocity as a grid unknown, linearised eigen-solve, Arnoldi | not pursued | owner ruling 2026-11-20 (no Celephais reimplementation); clearing denominators adds band roots |

## 9. Findings, ranked by measured effect on a 401x8 root or survey

1. Exact coefficient form of the IL evaluation: 4.8-5.3x per evaluation [M], [P] 6.5x with sparse terms; pencil
   equal to production to <= 9e-16 (<= 9e-13 beside the band). Needs a setup of [P] 3 s ([M] 12-18 s untuned).
2. Projection model for bands: 3.4-5x fewer factorizations than sampling S [M, 201x8, one window per case].
   Not a survey speed-up at 401x8 on the full band (NO-GO 2026-11-21, `il_phase3b.md`).
3. Exact derivative and Newton: 3-4 factorizations per root against 5-7 evaluations [M].
4. Dead and duplicated work in the pointwise route (section 1): [P] 5.5 -> about 2.9 s per evaluation with
   byte-identical output (sum of the measured phases: estimate and residual 0.39, quadrature node block 0.85,
   matter node block 0.43, unused jets 0.63 + 0.18, Ricci for the gradient 0.26 s).
5. One setup per |m| for both branches [M].
6. Stale-factor iterates: <= 1 factorization per root, conflicts with a ruling (section 7).

Projected walls at 401x8, rotating [P from the measured pieces; today's figures from 5.3 s per evaluation]:
one root from a predictor 27-37 s today -> about 15-20 s after item 4 -> 7-11 s with item 1 -> 6-8 s with item 3
(setup 3 s included); both m = +-2 branches about 10 s against 54-74 s. A band of 100 evaluations: 530 s today
-> 85-125 s with item 1; with item 2 a band of three windows is about 15-18 sampled factorizations plus two
evaluations per root.

## 10. Phased proposal (nothing implemented; each phase needs the owner's approval)

Phase 0, byte-identical: `skip_rcond`/`skip_residual` in search evaluations (flags exist; estimate and residual
stay in the final evaluation); `qnm_node_block` without rows where only unit jets are read; gradient without
Ricci at quadrature nodes; jets t = 1..3 only; unit jets of the matter loop shared with the assembly.
Gate: S byte-identical at four frequencies on three models, the two IL CTest rows byte-identical.
Phase 1, exact to rounding: coefficient form (sections 2-3) in `potential_qnm_mod`, pointwise route kept as the
reference and for the diagnostics at the root. Gate: relative Frobenius gap of S <= 1e-12 at eight frequencies
per model including two real ones within 3 % of the band edge, on nonrotating, axis 0.84 m=+2, axis 0.88 m=-2
and axis 0.998; stage-4/5 roots within 1e-9; identical refusals and margins; wall and peak per evaluation.
Not bitwise: QNM rows assert bars, not hashes (precedent `b672c77`).
Phase 2: derivative output and a Newton driver beside `muller_qnm_root` (Muller stays the default until the
stage-4/5 sequences reproduce to 1e-9 with fewer factorizations); prograde branch from the m > 0 setup.
Phase 3: IL callbacks for `survey_qnm_band` (landed rules first), then the projection model as a search stage
with the landed rules as fallback and every root certified by a true evaluation, as now.
Phase 4, conditional: narrower factorization blocks; stale-factor iterates (needs the ruling of section 7).

Reuse (search: `rg` over `src/` for the operation, not the name):

| needed operation | existing body | proposal |
|---|---|---|
| quadratic terms of the vacuum operator | `quadratic_block_terms`, `quadratic_block_value` (`qnm_tensor_grid_mod.f90:446`, :512) | call as is |
| interpolation weights to quadrature nodes | `interp` on unit vectors, `displacement_qnm_mod.f90:472` | move to the common owner, call from both closures |
| cached affine B, C, D with one product per evaluation | `displacement_qnm_mod.f90:385-480`, :657-740 (polynomial) | extend: IL adds residue terms; the m=0 maps have no poles, so the bodies differ by that term only |
| estimate/residual switches, kept factors | `solve_block_system` (`perturbation_grid_mod.f90:288`) | call as is |
| unit jets without rows; gradient without Ricci | `qnm_node_block` (:165), `evaluate_qnm_metric_rows` (`qnm_metric_rows_mod.f90:20`) | optional argument in place (shared bodies of the full-GR session) |
| poles and projectors of Q | closed form inside `prepare_potential_point` (`potential_closure_mod.f90:65-103`) | expose them there; no second body |
| Newton step with a derivative | `certify` (`qnm_mode_mod.f90:787`, derivative from the model) | optional exact-derivative callback |
| band survey | `survey_qnm_band` (`qnm_mode_mod.f90:1082`) | IL prepare/evaluate/node-count callbacks |

New bodies with no existing counterpart: residue assembly of the IL closure (rational terms); the projected
(reduced) evaluation of Phase 3.

## 11. Falsifiers for the unbuilt parts

- Phase 0: any byte difference in S. Phase 1: gate above; additionally a residue taken at an almost merged pole
  pair (axis 0.998) must hold 1e-12, else the projectors must come from the closed form, not from samples.
- Setup prediction (3 s): time the jets-only and gradient-only paths on one node sweep before building the rest;
  fail above 6 s at 401x8.
- Projection model: (a) Galerkin with precomputed projected terms reproduces the table of section 5 within 10x
  at K = 4..6; (b) a window whose lower edge is 0.05 above the node poles still reaches 1e-8 with <= 8
  factorizations; (c) every model root certifies with one true evaluation; (d) 401x8 repeats (a).
  Fail of (b) confines the model to bands away from the inertial range.
- Newton: a stage-5 step near Re omega = 0 (axis 0.72) must converge with an absolute bar; relative steps are the
  wrong measure there (HANDOFF 2026-11-19).

## 12. Unverified, scope limits

One EOS and central density (N=1 polytrope); no table with a Gamma < 2 surface; k_max 1, nt 18 only; n_mu 6
and 8; m = 2, 3, -2, -4. All timings on a loaded host, one thread, prototype code. Whole-root and survey walls
of section 9 are sums of measured pieces, not runs. Refusal paths, Cowling and incoming-phase variants and
root diagnostics were not exercised on the fast form. The projection model was measured at 201x8 on one window
per case. Memory of a sparse-term implementation is a count, not a measurement.

## 13. Resources [M]

| job | size | wall | peak RSS |
|---|---|---:|---:|
| scratch build, `-j 4` | library + driver | 20 s | 0.33 GB |
| profile, solve split | 401x8 | 17 s, 11 s, 10 s | 0.70-0.72 GB |
| structure (three cases) | 401x8 | 14 s each | 0.03 GB |
| fast check | 401x8 | 37-48 s | 2.25 GB nonrotating, 3.04 GB rotating |
| Newton and refinement | 401x8; 201x8 | 79 s; 39-47 s | 2.43 GB; 1.24-1.63 GB |
| band model (two cases) | 201x8 | 202 s, 245 s | 1.46, 1.92 GB |
| Wolfram identities | — | 2 s | 0.19 GB |

One job of this study at a time except one overlap (band model 1.9 GB with the 401x8 Newton run 2.4 GB); swap
1394 MB used before and after. Scratch copy and build left in the session scratchpad, not in the repository.
