# QNM-ALG: algorithm research for the full-GR QNM solve — 2026-11-19

Lane: Fable, brief `~/.celephais/briefs/brief_qnm_alg_fable_20261119.md`, read-only on production.
HEAD read and measured: `03745db212dcb36c8f34840c9ad39ed86d980dde`. No production file changed; no function added.
Labels: [M] measured here (command given), [P] predicted (operation-count basis given), [C] read from code.
Driver: disposable `qnm_struct.f90` in a scratch copy (`git archive HEAD`, CI parameter panel), with two capture
hooks added to the scratch copy only (`solve_band_system` entry, `smallest_qnm_eigenvalue` entry); deleted at the
end of the lane. Model for every measurement: N=1 K=100 polytrope, e_c = 2.0e15 g/cm^3, MDIV 21
(`tests/qnm/potential_qnm.nml`, `potential_qnm_rotating.nml`), single thread unless stated.
Command form: `qnm_struct <nml> <task> <il|disp> <axis> <n_mu> <m> <Re omega> <Im omega> [SDIV] [...]`.

Classes used throughout (owner's brief): (1) exact reorganisation of the existing discrete operator; (2) approximate
method for the same discrete operator; (3) change of discretisation, needs separate physical validation.

## 1. What is solved now [C]

Both closures (IL potential, `potential_qnm_mod.f90:135-345`; m=0 displacement, `displacement_qnm_mod.f90:183-344`)
have the same algebraic shape. Unknowns: u = h/chi, ten helicity coefficients on (n_s-1) x n_mu nodes plus centre
values, complex N = 10 (n_s-1) n_mu + n_c; fluid: nt global trial coefficients c. Per omega (lambda = i omega):

    A(lambda) U = X(lambda)^-1 B(lambda)          one band LU, nt right-hand sides
    S(lambda)   = D(lambda) + C(lambda) X(lambda) U      nt x nt, quadrature over the fluid
    mu(lambda)  = smallest eigenvalue of (S, G);  Muller on mu = 0

A = reduced Lorenz-gauge metric rows + node-local matter block; X = diag(chi) at fluid nodes, chi =
(1-s) exp(-lambda phi(s)) (`qnm_tensor_grid_mod.f90:154-159`); B, C, D node-local closures. So the eigenvalue
condition already lives in an nt x nt matrix (nt = 18..45); the band solve is the Schur complement of the metric.
The cost is the factorisation of A: real 2N embedding, band 2(10((reach+1) n_mu - 1)+9)+1 with reach = 6
(`qnm_tensor_grid_mod.f90:265`, `perturbation_grid_mod.f90:149-154`), `dgbtrf`+`dgbcon`+`dgbtrs`+`dgbmv`
(`perturbation_grid_mod.f90:210-264`), 65-70 % of the wall in the owner's profile (HANDOFF 2026-11-19).

## 2. Measured structure of the assembled operator

### 2.1 Radial reach (M1) [M]

`qnm_struct potential_qnm.nml struct il 1.0 6 2 1.6615 0.0008` (201x6; 6.4 s, peak RSS 1.80 GB) and the three
variants below. Reach of a row = largest |radial node of row - radial node of column| over its nonzeros.

| closure, model | complex N | rows with reach 3 | reach 4, 5, 6 | nodes holding reach > 3 | fill of the band |
|---|---|---|---|---|---|
| IL, nonrotating, m=2 | 12001 | 11700 | 120, 120, 61 | 1, 2, 3, 199, 200, 201 | 0.269 |
| IL, axis 0.84 (0.539 Omega_K), m=2 | 12001 | 11700 | 120, 120, 61 | same | 0.356 |
| displacement, nonrotating, m=0 | 12003 | 11700 | 120, 120, 63 | same | 0.268 |
| displacement, axis 0.80 (0.613 Omega_K), m=0 | 12003 | 11700 | 120, 120, 63 | same | 0.356 |

The interior stencil is the sixth-order centred one, reach 3 (`ope_eq_mod.f90:271-276`). Reach 4-6 exists only in
the one-sided rows at the three innermost and three outermost radial nodes (`ope_eq_mod.f90:243-268`, the centre
rows `qnm_tensor_grid_mod.f90:269-279`, the sixth-difference outer rows :283-291). The band width is set by
those 2.5 % of the rows: the uniform band is twice what 97.5 % of the rows need, and two thirds of the band is
structural zero. The pattern is the same for both closures and with rotation, as expected from code: the matter
block is added node-locally before the jet map (`qnm_tensor_grid_mod.f90:299`).
Angular coupling is dense: 11941 of 12001 rows couple other rays (collocation matrices Dt, Dtt are full,
`perturbation_grid_mod.f90:171-208`). The natural unit is therefore a dense radial-node block of 10 n_mu unknowns.

### 2.2 lambda dependence (M2) [M]

Same runs. A captured unscaled at eight samples omega_k = omega_0 (1 + k (0.04 + 0.03 i)), k = 0..7; forward
differences Delta^k over the samples, Frobenius norm over a row class, relative to k = 0. A polynomial of degree
d gives Delta^(d+1) = 0 to rounding (about 1e-16 2^k).

IL closure, nonrotating (omega_0 = 1.6615 + 8e-4 i) / axis 0.84 (omega_0 = 0.5158 + 1e-5 i):

| k | vacuum + boundary rows | fluid rows | fluid rows x lambda | fluid rows x det(s) |
|---|---|---|---|---|
| 2 | 1.2e-7 / 1.3e-8 | 2.0e-5 / 2.6e-6 | 2.0e-6 / 5.1e-6 | 1.6e-2 / 1.3e-3 |
| 3 | 3.3e-16 / 3.2e-16 | 2.6e-6 / 1.4e-7 | 1.9e-9 / 2.4e-7 | 7.5e-4 / 1.8e-5 |
| 4 | 5.2e-16 / 5.1e-16 | 4.5e-7 / 9.5e-9 | 1.8e-15 / 1.6e-8 | 5.1e-8 / 4.0e-10 |
| 5 | 1.1e-15 / 1.1e-15 | 9.3e-8 / 8.4e-10 | 3.8e-15 / 1.4e-9 | 7.9e-11 / 2.4e-13 |
| 6 | 2.1e-15 / 2.1e-15 | 2.2e-8 / 8.9e-11 | 8.6e-15 / 1.4e-10 | 2.1e-14 / 1.1e-14 |
| 7 | 4.1e-15 / 4.0e-15 | 6.0e-9 / 1.1e-11 | 1.8e-14 / 1.7e-11 | 4.2e-14 / 1.9e-14 |

Displacement closure, nonrotating (omega_0 = 1.6615 + 8e-4 i) / axis 0.80 (omega_0 = 1.2 + 1e-3 i):

| k | vacuum + boundary rows | fluid rows |
|---|---|---|
| 2 | 1.2e-7 / 7.4e-8 | 1.9e-8 / 1.4e-8 |
| 3 | 3.3e-16 / 3.2e-16 | 4.3e-16 / 4.5e-16 |
| 7 | 4.2e-15 / 3.9e-15 | 5.7e-15 / 6.1e-15 |

Findings:
- Vacuum, centre and outer rows are exactly quadratic in lambda for both closures and with rotation. From code:
  d_t -> lambda enters the Ricci jets to second order (`qnm_metric_rows_mod.f90:119-124`) and the outgoing
  factor, once divided out, contributes a slope linear in lambda and its square
  (`qnm_tensor_grid_mod.f90:141-150`). The "frequency-dependent domain" of the continuum problem is carried
  entirely by chi; on the grid nothing non-polynomial is left in these rows.
- Displacement closure: the fluid rows are also exactly quadratic. The whole metric operator is
  A(lambda) = A0 + lambda A1 + lambda^2 A2, at any rotation (m = 0). From code: the local solve of rows 3, 4, 7
  uses the omega-independent `maps%inverse` (`displacement_qnm_mod.f90:543-548`), and lambda enters only through
  v = lambda xi and the metric rows.
- IL closure: the fluid rows are rational. Nonrotating, lambda A is exactly cubic: the only pole is s = 0, i.e.
  lambda = 0 (Q = q/s at kappa = 0, `potential_closure_mod.f90:95-101`). Rotating, the row of node (i,j)
  times its own det(s) = s (s^2 - 2 Omega_rot.omega) is a polynomial of degree 5; the poles are
  s = 0 (omega = -m Omega, corotation) and s^2 = 2 Omega_rot.omega (omega = -m Omega +- kappa_ij/u^t_ij), one
  pair per fluid node, all on the real omega axis inside the band the admission rule refuses
  (`potential_closure_mod.f90:176-199`). No other singularity exists in A.
- Not measured: B, C, D. From code they are the same node-local closures (polynomial for displacement,
  rational with the same node poles for IL) times chi^-1 (B) or chi (C) at fluid nodes
  (`potential_qnm_mod.f90:220-231`, :264-274; `displacement_qnm_mod.f90:263-268`, :318). chi is entire in lambda.
  So S(lambda) is meromorphic: poles only at zeros of det A (metric resonances, `fullgr_solver_plan_2.md:53`)
  and, for IL with rotation, the node poles in the refused band.

Conflict with standing text, and why this case differs: `fullgr_solver_plan_2.md:40` and `fullgr_design.md:97-98`
state there is "no polynomial linearisation with the same domain". That is a statement about the continuum family
(eleven fields, exterior to infinity). It stands. The discrete operator the code factorises is a different object:
A is a quadratic matrix polynomial (displacement) or quadratic plus node-local rational terms (IL), and the
non-polynomial part of the coupled problem is confined to the diagonal factor X = diag(chi) on fluid nodes.
The HANDOFF 2026-11-19 line "no factor reuse across omega is possible (lambda enters the matrix)" also stands for
the LU factors; what can be reused is A0, A1, A2 (assembly) and, through derivatives or samples, S itself (section 4).

### 2.3 Exact block-tridiagonal factorisation (M3) [M]

Partition by radial node: first block = centre unknowns + nodes 2..7, then blocks of three nodes (30 n_mu
unknowns), last block = the final 7..9 nodes. Every nonzero of A then lies in the block-tridiagonal pattern
(count of entries outside: 0, both resolutions), so block LU with partial pivoting inside the diagonal blocks
(`zgetrf`, `zgetrs`, `zgemm`) factorises the same operator. Compared on the same captured operator and right-hand
sides with the production arithmetic (real 2N, row scale, `dgbtrf`, `dgbcon`, `dgbtrs`) and with `zgbtrf`:

`qnm_struct potential_qnm.nml lu il 1.0 8 2 1.6615 0.0008 [401]`, IL nonrotating, 18 right-hand sides,
`VECLIB_MAXIMUM_THREADS=1`:

| step | 201x8 wall s | 401x8 wall s |
|---|---|---|
| `dgbtrf`, real 2N = 32002 / 64002, band 1119 | 2.33 | 4.53 |
| `dgbcon` | 0.54 | 1.71 |
| `dgbtrs`, 18 rhs | 0.32 | 0.74 |
| `zgbtrf`, complex N, half-band 559 | 0.87 | 2.01 |
| `zgbtrs`, 18 rhs | 0.26 | 0.54 |
| block LU, 64 / 131 blocks of 240 (ends 481), incl. extraction from the band | 0.34 | 0.63 |
| block solve, 18 rhs | 0.044 | 0.081 |
| max difference of solutions vs production, relative | zband 1.4e-13, block 1.0e-13 | 4.8e-13, 9.1e-13 |
| relative residual: production / zband / block | 2.8e-13 / 2.7e-13 / 2.5e-13 | 9.5e-13 / 9.4e-13 / 1.0e-12 |

Peak RSS 1.75 GB (201x8), 3.49 GB (401x8, driver holds all three forms). Four BLAS threads change nothing
(block LU 0.64 s; blocks of 240 are below Accelerate's threading size).
- Factorisation: 7.2x faster than `dgbtrf` at 401x8 (7.0x at 201x8); 3.2x faster than `zgbtrf`.
- Solves: 9.1x faster per right-hand side.
- Factor + condition + solve: 6.98 s -> 0.71 s (9.8x), with a condition estimate still owed by the block form
  ([P]: a 1-norm estimator is about five block solves, 0.02 s).
- Memory [P]: block factors 3 x 240^2 x 16 B x 131 = 0.36 GB against 2.87 GB (matrix + factors, real band).
- Accuracy: the residual equals the production residual; the solutions differ at 1e-12, i.e. rcond 5.8e-7 times
  rounding. Not bitwise: the pivot order differs.
- Falsifier checked: one nonzero outside the block pattern, or a residual above the production one. Neither occurred.
- Not measured: rotating operator and displacement closure in M3 (same pattern by M1), the 45-trial case,
  pivot growth near a metric resonance (rcond -> 0), n_mu > 8.
