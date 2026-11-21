# IL potential QNM solver: structure and acceleration research — 2026-11-21

Part 1 of 2 ([part 2](il_algorithm_research_2.md): derivative and Newton, band model, symmetry, ruled-out
routes, ranked findings, phased proposal, falsifiers, limits, resources).

Owner brief: independent, first-principles study of the Ipser–Lindblom (IL) QNM solver for exact reductions and
algorithmic gains; research and benchmark only, production untouched.
Base: `f9fee16` (scratch copy by `git archive`); the IL sources and shared QNM bodies are unchanged at `5bfc755`
(`git diff f9fee16 5bfc755 -- src/qnm/potential src/qnm/qnm_*.f90 src/perturbation`: empty). No `src/` or
`tests/` file changed. Functions added to production: none.
Labels: [M] measured here, [P] predicted (basis stated), [C] read from code.
Driver (disposable, not a deliverable): `il_algorithm_evidence/il_bench.f90`, `il_bench_mod.f90`, linked to
`grass_ci_lib` in the scratch copy (two lines appended to `tests/CMakeLists.txt`); logs in the same directory.
Command form: `il_bench tests/qnm/potential_qnm_rotating.nml <mode> SDIV n_mu j_max k_max Re Im axis m [nrep]`.
Model for every run: N=1 K=100, e_c 2.0e15, MDIV 21, equilibrium tolerance 1e-12, j_max 8, k_max 1 (nt 18),
Release, one BLAS thread, loaded host (another lane's 2.3 GB job and a Celephais Wolfram job were running).
Symbolic check: `wolfram/egal_il_rational_structure.wl` (10 identities PASS, 2 s, watchdog cap 2 GiB).

## 1. Where one evaluation spends its time [M]

`il_bench ... profile 401 8 8 1 <omega> <axis> 2`: production `evaluate_potential_qnm` and a line-by-line replica
with phase timers. The replica returns the production value bit for bit (|diff| = 0, both runs), so the phase
times are the production ones.

| Phase (`potential_qnm_mod.f90` line) | nonrotating, s | % | axis 0.84 m=+2, s | % |
|---|---:|---:|---:|---:|
| admission loop (:186-199) | 0.008 | 0.1 | 0.007 | 0.1 |
| matter loop: `qnm_node_block` at fluid grid nodes (:212) | 0.428 | 7.6 | 0.415 | 7.5 |
| matter loop: 60 closure calls per node (:217) | 0.041 | 0.7 | 0.039 | 0.7 |
| right-hand sides (:224-233) | 0.014 | 0.2 | 0.014 | 0.2 |
| `assemble_qnm_metric_band` (:237) | 1.104 | 19.5 | 1.037 | 18.8 |
| `solve_block_system` (:241) | 1.201 | 21.2 | 1.162 | 21.1 |
| `helicity_field_jets` for nt solutions (:249) | 0.365 | 6.4 | 0.365 | 6.6 |
| quadrature: `qnm_node_block` (:262) | 0.880 | 15.5 | 0.860 | 15.6 |
| quadrature: interpolation of 60 jets per trial (:272) | 1.268 | 22.4 | 1.266 | 23.0 |
| quadrature: metric jets and `evaluate_qnm_metric_rows` (:275-277) | 0.317 | 5.6 | 0.310 | 5.6 |
| quadrature: closure and accumulation (:281-288) | 0.032 | 0.6 | 0.025 | 0.5 |
| `zggev` | 0.0001 | 0.0 | 0.0001 | 0.0 |
| total | 5.66 | | 5.50 | |

Production wall per evaluation in the same runs: 5.53-5.65 s (nonrotating), 5.43 s (axis 0.84). Peak RSS 0.70 GB.

`solve_block_system` split (`il_bench ... solve`, N = 32001 complex, 18 right-hand sides): as called 1.134 s;
without the condition estimate 0.822 s; without estimate and residual 0.742 s; factorization alone 0.667 s;
18 solves 0.084 s. Assembly with or without the matter block 1.02 s.

Reading [C]:
- The factorization is 12 % of the wall. 78 % is node-local work outside the solve.
- Work whose result is discarded: the quadrature `qnm_node_block` (:262) computes 60 reduced-Einstein rows per
  node and only its `unit_jets` are used; `evaluate_qnm_metric_rows` (:276) computes the linearized Ricci and
  Lorenz rows per trial and only `gradient` is used; the closure reads values and first derivatives, so the
  jets t = 4..6 of every interpolated field (half of :272, half of :249) never reach the result.
- Work done twice: `qnm_node_block` at fluid grid nodes in the matter loop (:212) and again inside the assembly
  (`qnm_tensor_grid_mod.f90:343`).
- Diagnostics computed in every search evaluation: condition estimate and residual (:241 always passes
  `local_rcond`; the flags `skip_rcond`, `skip_residual` exist, `perturbation_grid_mod.f90:288`).
- `field_jets` multiplies by the dense n_s x n_s `Dr`, `Drr` (`perturbation_grid_mod.f90:530-541`), which are
  banded (reach <= 6).
- Standing profile for the m=0 closure (HANDOFF 2026-11-20: block LU 41 %, condition 27 %) does not transfer:
  the IL quadrature side evaluates metric rows per trial and has no coefficient form.

## 2. Exact frequency structure of the IL closure [M] + symbolic

Notation: lambda = i omega, s = -i u^t (lambda + i m Omega) = u^t (omega + m Omega) at a node
(`potential_closure_mod.f90:58`), kappa^2 = vorticity squared (:90), Q the rest-space inverse (:95-101).

Statements, each verified below:
1. Q(s) = P_0/s + P_+/(s - kappa) + P_-/(s + kappa). P_0 projects on the vorticity axis, P_+- on the two
   circular polarisations normal to it; they are rank one, mutually orthogonal (P g P = P) and sum to the
   rest-space metric. Nonrotating: Q = q/s, one pole.
2. The pole s = 0 is omega = -m Omega at every node (corotation, one global pole of rank = number of fluid
   nodes). The poles s = +-kappa are omega = -m Omega +- kappa/u^t, different at every node: the discretised
   inertial band, which is the refused set of `rigid_admission` (:176-199).
3. The closure is affine in Q and its Q-part is a polynomial in lambda of degree <= 2, so every node-local map
   is "polynomial + residues at the node's own poles":
   - matter block (10 x 10 x 3 per fluid node; unit jets t >= 4 contribute zero): c_0 + sum_k r_k/(s - sigma_k);
   - right-hand side times chi (10 x nt per fluid node): same form;
   - weak-form outputs at a quadrature node (term, flux_r, flux_theta for 30 unit u jets and 3 V jets):
     c_0 + lambda c_1 + sum_k r_k/(s - sigma_k), the fluxes without c_1.
   The residue is the closure evaluated at the pole frequency with Q replaced by P_k, minus its Q-free part.
4. The vacuum rows are exactly quadratic in lambda (known: `quadratic_block_terms`,
   `qnm_tensor_grid_mod.f90:446`). Hence, with f_k(lambda; row) = 1/(s_row(lambda) - sigma_k,row),

       A(lambda) = A0 + lambda A1 + lambda^2 A2 + sum_k diag(f_k(lambda)) R_k        (k = 1, or 0 + -)

   where R_k has entries only in fluid rows, and B(lambda) = X^-1 (B0 + sum_k diag(f_k) B_k),
   S = D(lambda) + C(lambda) U with D, C of the form in 3 (C carries the factor chi at the quadrature node).

Measured (`il_bench ... structure 401 8 8 1 ...`, 14 s each, every fluid grid node and quadrature node, fits on
the minimal basis from the first samples, largest held-out relative error on the remaining ones of 8 complex
frequencies):

| check | nonrotating (1600 + 3208 nodes) | axis 0.84 m=+2 (1524 + 3208) | axis 0.88 m=-2 (1543 + 3208) |
|---|---:|---:|---:|
| Q from the three-pole form | 8.0e-15 | 1.0e-12 | 4.6e-15 |
| pole position: \|c - kappa^2\|/kappa^2 | exact | 1.7e-15 | 8.8e-16 |
| vacuum node block on [1, l, l^2] | 1.1e-15 | 1.6e-15 | 1.6e-15 |
| matter block on [1, poles] | 1.6e-15 | 4.6e-15 | 1.9e-14 |
| rhs chi on [1, poles] | 1.4e-15 | 3.1e-15 | 1.3e-14 |
| quadrature outputs on [1, l, poles] | 1.3e-15 | 3.8e-15 | 1.5e-14 |
| quadrature fluxes on [1, poles] | 1.2e-15 | 4.9e-15 | 1.6e-14 |

Falsifier named and checked: a held-out error above 1e-12 on any minimal basis would refute the degree claims.
None occurred. Symbolic: closed-form inverse, determinant, partial fractions, idempotence, orthogonality,
completeness, rank, and the reduction of a linear or quadratic numerator over a node pole
(`egal_il_rational_structure.wl` sections 1-3, all PASS).

Sparsity of the assembled terms in block storage [M] (entries above 1e-14 of the block's largest; 401x8,
22.6e6 stored entries per term):

| term | nonrotating | axis 0.84 |
|---|---:|---:|
| A0 (with the constant matter part) | 943 641 (4.2 %) | 2 384 674 (10.5 %) |
| A1 | 299 833 | 376 441 |
| A2 | 31 920 (10 per node: diagonal) | 31 920 |
| R_k | 67 123 | 882 831; 1 167 040; 1 166 936 |

The mixed-derivative jet never appears (g^{r theta} = 0), so a row couples its own ray radially and its own
radius angularly ("cross" stencil).

Correction of a hypothesis of this study: the metric response U = A^-1 B is NOT analytic at the node poles. For a
rank-one pole, (A_r + a b^T/eps) u = B_r + a beta/eps gives u = A_r^-1 B_r + A_r^-1 a (beta - b.A_r^-1 B_r)/(eps
+ g), g = b.A_r^-1 a (symbolic, section 4): the pole moves by g, it does not vanish. Deflating S by the known
node poles is therefore not exact.

## 3. Exact fast evaluation built on that structure [M]

Prototype (`prepare_fast`, `evaluate_fast` in the driver), same discrete problem:
- once per background and m: A0, A1, A2 by the production `quadratic_block_terms` on the vacuum assembly;
  matter residues, B_k, C and D coefficients by the rule of statement 3 (poles and projectors from three
  samples of the production Q at s = c(i, -i, 2i)); constant and linear parts from two admitted complex
  frequencies; interpolation weights by `interp` on unit vectors (as `displacement_qnm_mod.f90:472`); band
  limits of `Dr`;
- per frequency: row-weighted sum of the stored terms, one `solve_block_system` without estimate and residual,
  value/d_r/d_theta jets by banded products, 9-point interpolation with stored weights, one 3 x 33 map per
  quadrature node, `zggev` through `smallest_qnm_eigenvalue`.

`il_bench ... fast 401 8 8 1 ...`, pencil compared with the production pencil at four frequencies that are not
construction frequencies (relative Frobenius gap of S):

| case (401x8) | S gap | fast, s | production, s | ratio |
|---|---:|---:|---:|---:|
| nonrotating, m=2, omega near 1.66 | 7.1e-16 .. 9.2e-16 | 0.98-1.00 | 5.18-5.25 | 5.3 |
| axis 0.84, m=+2, omega near 0.52 | 3.6e-16 .. 7.8e-16 | 1.04-1.08 | 5.17-5.29 | 4.9 |
| axis 0.88, m=-2, real omega 1.90 and 1.96 beside the band, and two complex | 2.6e-15 .. 8.8e-13 | 1.07-1.13 | 5.11-5.24 | 4.8 |

Fast-evaluation split (nonrotating / axis 0.84): term combination 0.24 / 0.31-0.33 s, factorization and solves
0.71-0.74 s, jets 0.008 s, quadrature 0.013 s. The combination sums full block-storage terms; with the measured
sparsity it is about 1.4e6 (nonrotating) to 6e6 (rotating) multiply-adds plus one block fill, [P] <= 0.05 s, i.e.
[P] 0.80 s per evaluation (6.5x) with the factorization at about 90 %.
At the nonrotating root the two smallest eigenvalues differ by 5e-13 (-2.2036e-10 + 6.02e-12 i against
-2.2085e-10 + 5.95e-12 i): a root shift of order 1e-13 relative.

Further cases at 201 (S gap, four frequencies each): axis 0.998, m=2 (0.054 Omega_K, poles nearly merged)
7.5e-16 .. 1.2e-15; axis 0.84, m=3, n_mu 6: 2.6e-16 .. 3.1e-16; axis 0.84, m=-4, n_mu 6, Re omega inside the
band and Im omega 1e-3: 1.3e-15 .. 2.9e-15; 201x8 repeats of the three table rows: <= 5.3e-14.

Refuted on the way [M]: obtaining the coefficients by a black-box fit over sampled assemblies. With clustered
samples the rotating pencil agreed only to 2.6e-9 (401x8); spreading the samples 4x and 10x gave 1.6e-12 and
4.8e-14 (201x8), and beside the band the fit still left 6.7e-9 (401x8, m=-2). The cause is the conditioning of
the fit, not the structure: the residue rule above removes it (table). A production version must take residues
from the projectors, never from a fit.

Setup cost of the prototype [M], 401x8: 11.8 s nonrotating (vacuum terms 4.2 s = four production assemblies;
quadrature maps 6.1 s; matter, rhs and scatter 1.5 s), 17.7 s rotating (4.2 + 10.9 + 2.5 s). Almost all of it
is Ricci work whose result is not needed (`qnm_node_block` for unit jets, `evaluate_qnm_metric_rows` for the
gradient). [P] about 3 s with a jets-only node block and a gradient-only row evaluation (operation count:
connection change without its gradient and contractions, >= 5x fewer terms); not built.
Peak RSS of the prototype 2.25 GB (nonrotating) and 3.04 GB (rotating): full block storage for every term.
[P] sparse terms: one block set (0.36 GB) plus about 0.1 GB.

Not covered by the prototype: the admission refusal (it needs s^2 against kappa^2 per node, both stored), the
Cowling and incoming-phase variants, the diagnostics at the root (rcond, residual, Lorenz and TT ratios).
