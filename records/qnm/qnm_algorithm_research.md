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
- Factor + condition + solve: 6.98 s -> 0.71 s (9.8x), with a condition estimate still to be added to the block form
  ([P]: a 1-norm estimator is about five block solves, 0.02 s).
- Memory [P]: block factors 3 x 240^2 x 16 B x 131 = 0.36 GB against 2.87 GB (matrix + factors, real band).
- Accuracy: the residual equals the production residual; the solutions differ at 1e-12, i.e. rcond 5.8e-7 times
  rounding. Not bitwise: the pivot order differs.
- Falsifier checked: one nonzero outside the block pattern, or a residual above the production one. Neither occurred.
- Not measured: rotating operator and displacement closure in M3 (same pattern by M1), the 45-trial case,
  pivot growth near a metric resonance (rcond -> 0), n_mu > 8.

## 3. Measured structure of the frequency dependence

### 3.1 The projected pencil S(omega) is smooth where the modes are (M4) [M]

`qnm_struct <nml> scan il <axis> 6 2 <omega_0> 201 <low> <high> <K> <file>`: IL closure, 201x6, nt = 18, S captured
at the K+1 Chebyshev-Lobatto points of a real band [low, high] (each a full production evaluation, 2.9-3.2 s),
then the production Muller root from omega_0 (1, 1 +- 1e-3). Disposable `model.py` (numpy/scipy, scratch):
entrywise barycentric interpolation of S on nested subsets, held-out error at the unused samples (Frobenius, pencil
scaled by diag(G)^-1/2), roots of the smallest eigenvalue of the scaled pencil (QZ) of the model.

| case | band, samples | held-out error of the half model | model root vs production Muller root, relative |
|---|---|---|---|
| nonrotating, narrow | [1.56, 1.76], 17 | K=8: 1.2e-13; K=4: 1.3e-7 | K=16: 1.3e-11; K=8: 1.1e-11; K=4: 3.8e-9 |
| axis 0.84 (0.539 Omega_K), m=+2 | [0.47, 0.56], 17 | K=8: 1.2e-14; K=4: 2.6e-8 | K=16: 9.4e-10; K=8: 9.2e-10; K=4: 2.1e-9 |
| nonrotating, wide | [1.2, 5.2], 25 | K=12: 1.5e-5; K=6: 7.7e-3 | K=24: 2.1e-10; K=12: 1.6e-6; K=6: 6.9e-4 |

Production Muller on the same setups: nonrotating root 1.661712900319 + 8.222057283e-4 i in 2 iterations
(6 evaluations, 18.6 s); axis 0.84 root 0.515855855254 + 1.98102e-6 i in 12 iterations (16 evaluations, 46.9 s).
Peak RSS 0.83 GB. Runs 95 s, 69 s, 96 s.
- Narrow band: Chebyshev coefficients of S fall by about 1e-3 per two orders (1, 3.3e-3, 3.0e-6, 2.7e-9, 2.5e-12,
  then rounding). Five real-axis samples within +-6 % (nonrotating) or +-9 % (rotating) of the root give it to
  2-4e-9; nine give it to the Muller tolerance. At axis 0.84 the residual gap (5e-10 in Re omega, 4e-10 absolute in
  Im omega) is the size of the production root's own stagnation (HANDOFF stage 5: conjugation gap 3.6e-10 absolute);
  the K=16 and K=8 model roots agree with each other to 7e-11.
- Wide band: 25 samples over a band 2.4 times the f-mode frequency give four roots, 1.661712900665 + 8.2221e-4 i,
  2.486314208 + 1.0e-7 i, 3.573783054 + 1.98e-4 i, 4.857828116 + 2.3e-8 i, the first within 2.1e-10 of the Muller
  root (Im within 4e-8 relative). The other three against production Muller: section 3.3.
- Why the scalar route is harder than it need be: mu(omega), the smallest eigenvalue, is not analytic along the
  band. In the wide scan it jumps branch at omega = 2.2, 3.2 and 4.4 (sample values -2.67 after +2.98, etc.), where
  two eigenvalues of (S, G) exchange order. S itself has no such feature. Muller on mu sees branch points at every
  crossing; a model of the matrix does not. This is the same mechanism as the overlap-guard trip at axis 0.80 in
  stage 3c (HANDOFF 2026-11-19), where inertial modes cross the F branch.
- Hazard found: cond(G) = 1.2e14 for the trial set (j_max 8, k_max 1); 8.6e13 after diagonal scaling. Forming
  G^-1 S and taking plain eigenvalues turned a model accurate to 1e-10 into 303 spurious roots scattered over
  +-1e-3 round the f-mode; QZ on the pencil (what production does, `qnm_mode_mod.f90:44`) gives the clean result
  above. Any reduced method must keep the pencil form or orthonormalise the trials.

### 3.2 Where the singularities of S are (M6) [M]

`qnm_struct potential_qnm.nml qep disp 1.0 6 0 1.6615 0.0008` (displacement closure, nonrotating, 201x6; 9.6 s, peak
1.16 GB). A0, A1, A2 from three captures (omega_0, 1.05 omega_0, 1.10 omega_0); the reconstruction at a fourth
point (1.07 omega_0) has relative error 1.3e-16. Then shift-invert Arnoldi on the companion form of
K + tau C + tau^2 M about lambda_0 = i omega_0, one block LU of K, 120 steps (4.8 s, each step one block solve and
two band products).
- Converged eigenvalues of A (zeros of det A = poles of S) nearest the f-mode, with Ritz residual estimates
  1e-25..1e-8: clusters at omega = 1.679 + 0.589 i (4), 1.474 + 0.583 i (3), 1.279 + 0.581 i (7), 1.093 + 0.581 i
  (3), then 1.63 + 0.87 i and 1.87 + 0.87 i (residuals 1e-6..1e-3). Nearest distance 0.354 |omega_0|.
- They form rows parallel to the real axis at Im omega = 0.58 and 0.87 with spacing 0.2 in Re omega: damped metric
  resonances of the Lorenz-gauge operator on this grid, three orders of magnitude further from the real axis than
  the fluid modes (Im omega 1e-7..1e-3). Not classified here (gauge, strongly damped w-type, or outer-row
  artefact); the owner ruled strongly damped w-modes out of scope (HANDOFF 2026-11-16).
- Consequences: (a) A is far from singular at a physical root, so the factorisation of A is well conditioned
  exactly where the QNM condition degenerates; the degeneracy lives in the nt x nt S (rcond of A at the two roots
  above: 2.9e-6, 3.9e-6, its ordinary value). (b) S is analytic in a strip of half-width about 0.58 round the real
  axis for this sector, which is what the Chebyshev decay of 3.1 reflects. (c) The linearised shift-invert
  machinery works on the assembled operator: 17 eigenvalues to 1e-8 or better from one factorisation.
- Scope: m = 0 displacement operator. The m = 2 IL operator's poles were not located; its narrow-band decay
  (3.1) is at least as fast. With rotation the IL node poles (2.2) are additional singularities on the real axis
  inside the refused band; the distance to them is the admission margin (0.27-0.30 at stage 5).

### 3.3 Wide-band roots against production Muller [M]

`qnm_struct potential_qnm.nml scan il 1.0 6 2 <model root> 201 1.3 1.31 1 <file>` for the three other roots of
the 25-sample model (section 3.1), Muller started at the model root (1, 1 +- 1e-3):

| model root (25 samples) | production Muller root | relative gap | Muller evaluations, wall |
|---|---|---|---|
| 2.486314207965 + 1.010736e-7 i | 2.486314207772 + 1.010624e-7 i | 7.8e-11 | 8, 26.2 s |
| 3.573783054115 + 1.982828e-4 i | 3.573783054050 + 1.982827e-4 i | 1.8e-11 | 6, 19.1 s |
| 4.857828116126 + 2.271456e-8 i | 4.857828117403 + 2.282184e-8 i | 2.6e-10 | 9, 28.1 s |

All four roots of the band are reproduced to 3e-10 or better from 25 real-axis samples and no seed. Production
needs 6 + 8 + 6 + 9 = 29 evaluations for the same four when it is handed seeds already correct to 1e-10, plus
whatever locates the seeds (the harness uses a 31-point Cowling scan and a 9-point real scan,
`tests/qnm/potential_qnm.nml`). Not checked: that the band holds no fifth root of the discrete problem (a
completeness check needs a closed contour, section 5).

### 3.4 Krylov with a spherical or a frozen preconditioner (M5) [M]

`qnm_struct potential_qnm_rotating.nml gmres il <axis> 8 2 <omega_0>` (201x8, 9.2 s, peak 1.67 GB): right-
preconditioned GMRES on the first right-hand side of the rotating operator, to 1e-10, preconditioner applied by
the block LU of section 2.3.

| preconditioner | axis 0.96 (0.257 Omega_K), omega_0 = 1.1434 | axis 0.84 (0.539 Omega_K), omega_0 = 0.5158 |
|---|---|---|
| nonrotating operator, same omega | 8 iterations | 11 |
| same operator at omega_0 (1 + 1e-3) | 3 | 3 |
| same operator at omega_0 (1 + 1e-2) | 5 | 5 |
| same operator at omega_0 (1 + 5e-2) | 8 | 7 |
| same operator at omega_0 (1 + 0.2) | 16 | 12 |

The spherical operator is a strong preconditioner up to at least 0.54 Omega_K, and a factorisation frozen at a
nearby frequency is a strong one out to 20 % in omega. Neither wins here, by count [P]: every evaluation needs
nt = 18..45 solutions, each iteration costs a block solve plus a band product per right-hand side (about
2 x 0.0045 s at 401x8 from section 2.3), so 45 right-hand sides x 4..10 iterations = 1.6..4 s, against 0.63 s to
refactorise exactly. The many right-hand sides, not the factorisation, set the price once the sweep is used.
Not measured beyond 0.54 Omega_K, nor at omega on a root of S (A is regular there, section 3.2).

## 4. Architectures

Baseline (owner's profile, 401x8 displacement closure): 13 s per evaluation, 6-8 evaluations per root, 2.87 GiB;
LAPACK band work 70.5 % of the wall (LU 45, condition 14, solves 6.5, residual 5).

### A. Radial block sweep — class 1 (exact), measured

Insight: the tensor structure is "dense in angle, reach 3 in radius, ten fields per node". The band layout pays
for reach 6 everywhere because of six boundary nodes, and for a real embedding of a complex operator. Ordering by
radial node and grouping three nodes per block makes A block tridiagonal with no entry left over (section 2.3).
- Cost: (n_s/3) blocks, each one `zgetrf` of size 30 n_mu, one multi-rhs `zgetrs` and one `zgemm`: time
  ~ n_s n_mu^3, memory 3 (30 n_mu)^2 16 B (n_s/3). For F fields and reach p: time ~ n_s p^2 F^3 n_mu^3.
- Measured: factor + condition + solve 6.98 -> 0.71 s at 401x8 (9.8x); memory 2.87 -> about 0.4 GB [P].
- Whole-wall gain [P, profile shares x measured ratio]: 70.5 % x (1 - 1/9.8) = 63 % of the wall removed, 2.7x per
  root, if the residual product gains like the solve (not measured) and nothing else changes.
- Near a root: unchanged from production; A is regular at physical roots (section 3.2). Pivoting is confined to
  diagonal blocks; the measured residual equals production's. A fall-back to the band LU on a residual or rcond
  bar keeps the refusal behaviour of `solve_band_system`.
- Angular resolution: at n_mu = 30 the blocks are 900: memory 131 x 3 x 900^2 x 16 B = 5.1 GB, about 1.4e12 real
  flops per sweep [P]. The stage-5 ruling ("n_mu > 30 needs > 40 GB real, > 20 GB complex", HANDOFF 2026-11-19)
  was made for the band layout; under the sweep the same resolution fits the 10 GiB cap. This does not by itself
  reopen the shedding regime (convergence there was x0.61 per +2 in n_mu), but the memory ground of that ruling
  no longer holds.
- What it does not exploit: angular sparsity. In a harmonic basis the nonrotating blocks would decouple by l
  (8 blocks of 30 instead of one of 240, 64x fewer flops) and rotation would couple neighbours. Not measured,
  and not worth it at n_mu = 8, where the sweep is already 7 % of the wall.

### A2. Coefficient form of A — class 1 (to rounding), measured for A

A(lambda) = A0 + lambda A1 + lambda^2 A2 exactly for the displacement closure (reconstruction error 1.3e-16);
for IL the same plus a node-local matter block with known poles. Three assemblies per background and m replace
one assembly per omega (6.6 % of the wall), and dA/dlambda is exact. Needed by B2 and C; small on its own.

### B. Matrix-valued model of S(omega) — class 2 (approximates S; each root confirmed by one exact evaluation)

Insight: the QNM condition is det S(omega) = 0 for an nt x nt matrix function that is analytic far beyond the
distance between a predictor and its root; its nearest singularities are the damped metric resonances at
Im omega ~ 0.58 (m = 0) and the refused band. The present driver reduces S to one scalar, mu(omega), which is not
analytic at eigenvalue crossings, and spends 6-16 factorisations finding one zero of it.
- B1, sampled: K+1 evaluations on a real band, interpolate S entrywise, solve the small nonlinear eigenproblem
  on the model, confirm each root by one production evaluation (reduced residual). Measured: 5 samples give a
  root to 2-4e-9, 9 to the Muller tolerance, with and without rotation; 25 samples over [1.2, 5.2] give all four
  roots to 3e-10 without seeds. Error control: nested subsets (held-out error) at no extra cost.
- B2, moments from one factorisation [P, not built]: with A in coefficient form, the Taylor coefficients of
  U(lambda) about a point sigma follow from K U_k = R_k - A1' U_(k-1) - A2 U_(k-2) (K = A(sigma), A1' = A1 + 2
  sigma A2; extra node-local terms for IL), i.e. nt block solves and two band products per order, 0.2-0.4 s at
  401x8 with nt = 45. S follows to the same order. With the measured decay (1e-3 per two orders over +-6 %), a
  predictor good to 1e-3 and four orders give the root to rounding: one factorisation per root.
  Needs the lambda-Taylor coefficients of the closures (polynomial for displacement; rational node-local for IL)
  and of chi (explicit). Radius limited by the nearest pole: 0.35 |omega| measured for m = 0; the admission
  margin for IL with rotation.
- Gain per root [P]: B1 replaces 6-16 evaluations by 5-6 (1-2.7x), with no seed and no branch-crossing failure;
  B2 replaces them by one factorisation plus a few cheap orders. In a band with several modes B1 costs
  25 evaluations for four modes against 29 plus seed scans.
- Near a root: nothing in the large solve degenerates. The small problem is solved by QZ on the pencil (S, G);
  G^-1 S must not be formed (cond(G) 1.2e14, section 3.1).
- Rotation surveys [P, not measured]: S is also smooth in the background parameter, so a tensor model in
  (omega, Omega_e) would give whole branches from K_omega x K_Omega evaluations. Unverified.

### C. Coupled linearised eigenproblem, shift-invert Arnoldi — class 1 for the polynomial part

Insight: for the displacement closure the bordered operator T = [A, -X^-1 B; C X, D] is a quadratic polynomial in
lambda except for X = diag(chi) on fluid nodes. One factorisation of T(sigma) (block sweep plus an nt border) and
an Arnoldi run then return every eigenvalue near sigma with its eigenvector, physical and gauge alike, to be
sorted by the existing diagnostics (`classify_qnm_root`). M6 shows the machinery on A itself: 17 eigenvalues to
1e-8 from one factorisation and 120 solves.
- The obstacle is X. Three ways: (i) class 2: replace exp(-(lambda - sigma) phi_i) on the 2 nt border columns by
  its Taylor polynomial (entire, |lambda - sigma| phi < 1 in the star), giving a polynomial problem with low-rank
  high-order terms; (ii) class 3: a phase phi that is constant inside the star, so X is lambda-independent and T
  is exactly quadratic; (iii) keep X and use a nonlinear Arnoldi. None built.
- For IL the node poles must be cleared (degree 5) or handled as rational terms; denominator clearing adds
  roots in the refused band (`fullgr_design.md:98`), which the admission rule already filters.
- Best for dense spectra (many p, g or inertial modes near one frequency) and for eigenvectors; more machinery
  than B for one f-mode.

### D. Not recommended, with the measurement that decides

- Krylov for the metric solve (spherical or frozen preconditioner): iteration counts are good (3-16), but nt
  right-hand sides make it 2.5-6x dearer than refactorising with the sweep (section 3.4). Reopen only if the
  angular block exceeds memory (n_mu >~ 40).
- Exterior elimination / Dirichlet-to-Neumann: half the radial nodes are vacuum (fluid fraction 0.47-0.50,
  section 2.1). In the sweep the exterior Schur complement at the first all-vacuum block is exactly a discrete
  DtN map, and it is independent of the closure and trials; but it depends on lambda, m and the background, so
  nothing is reusable across a root search, and it saves at most half of a sweep that is already 7 % of the wall.
  A class-3 variant (a short spectral exterior in place of 200 uniform nodes to s = 1 - 1e-9, the fallback named
  in `fullgr_solver_plan.md:197`) would cut N by about 45 %; not measured, needs revalidation of the outgoing rows.
- Contour integration of T: with the sweep a 32-point contour is affordable, but B1 extracts the same roots from
  fewer real-axis samples. A closed contour on S is kept as the completeness check for B1 (count of roots inside
  = winding number of det of the scaled pencil).
- Blocked or complex band LAPACK alone: `zgbtrf` measured 2.3x over `dgbtrf`; the sweep is 3.2x beyond that.

## 5. Recommendation, falsifiers, limits

### 5.1 Recommended long-term algorithm: radial sweep + matrix-valued response model (A, A2, B)

1. Factorise A by the radial block sweep (A). Exact, measured 7-10x on the LAPACK share, 7x less memory.
2. Hold A as A0, A1, A2 (plus node-local IL terms) per background and m (A2).
3. Treat S(omega) as the object: sample it (B1) or expand it from one factorisation (B2), find all roots of the
   small pencil model, confirm each by one exact evaluation carrying the existing diagnostics.
Why it should beat the alternatives: the measurements say the large problem is easy and the small one is where the
physics is. A is regular at the modes, block tridiagonal in radius, exactly polynomial in lambda; S is 18-45
square and so smooth that five samples fix a root. Every alternative that works on the large operator (Krylov,
contour on T, linearised Arnoldi) pays for nt right-hand sides or for machinery to recover what S already
contains. C remains the route to dense spectra and eigenvectors and shares steps 1-2.
Expected gain at 401x8 [P unless stated]: step 1 alone 2.7x per root (kernel ratio [M]); steps 1 + B1 about 3-7x
per isolated root and seed-free multi-mode bands; steps 1-2 + B2 one factorisation per root, where the
remaining cost is the node-local closure and quadrature work (29.5 % of today's wall per evaluation), i.e.
order 10x, not established.
What was not found: no exact reduction below "one sweep of n_s/3 dense blocks of 30 n_mu per frequency sample".
The exterior, the gauge sector and the angular coupling offer no further exact elimination that survives the
count at n_mu = 8.

### 5.2 Falsifiers (minimal, in order of value)

- F1 (top; decides A): put the block sweep behind the interface of `solve_band_system` (callers
  `stationary_f_mode_mod.f90:726`, `potential_qnm_mod.f90:239`, `displacement_qnm_mod.f90:281`) in a lane and run,
  once each, `test_potential_qnm`, `test_potential_qnm_rotating`, `test_displacement_qnm`, `test_m0_rotating_qnm`.
  Pass: every pinned root within its present bar and within 1e-9 relative of today's root; band residual
  <= 2x today's; a deliberately wrong partition (two-node middle blocks) reports entries outside the pattern;
  an evaluation at the metric resonance omega = 1.679 + 0.589 i (m = 0) returns the same status and an rcond
  within 10x on both paths (corrected 2026-11-19: no rcond gate refuses it; the only gate is rcond < 64 eps,
  `perturbation_grid_mod.f90:250`, and neither closure passes `min_rcond`).
  Fail: any root outside 1e-9, or a residual growth. Cost: four CI rows, about 6 min, 0.85 GB; one extra 401x8
  rotating root, about 1 min. Not bitwise by construction (pivot order), so the byte-identity rows must be
  re-pinned or kept on the band path: owner decision, shared body.
- F2 (decides B1 where it is most likely to break): the m = 0 displacement root at axis 0.80 on the near-neutral
  path (inertial-mode crossing of the F branch) and the IL prograde m = -2 root at axis 0.88 (admission margin
  0.445, last admitted step). Five- and nine-sample models against the production roots. Pass: 1e-9 relative
  and held-out error <= 1e-10. Fail: a model root that the confirming evaluation rejects, or held-out error
  growing as the band nears the refused window. Cost: about 40 evaluations at 201x6 per case, 2 min each.
- F3 (completeness of B1): closed contour (16 points off the real axis) round the wide band; the winding number
  of the determinant of the scaled pencil must equal the number of model roots (four). Cost: 16 evaluations.
- F4 (decides B2): moment recurrence to order 4 at a predictor 1e-3 off the root against the sampled model of
  section 3.1; pass 1e-10. Cost: a lane (closure Taylor coefficients), runs negligible.

### 5.3 Unverified or out of scope

- The 45-trial displacement case at 401x8 (the owner's profile) was not run; the kernel ratios are from nt = 18
  (IL) and nt = 28 (displacement, axis 0.80, 201x8: 2.91 s -> 0.39 s, 7.5x, zero entries outside the pattern,
  solutions equal to 1.3e-13 [M]).
- Whole-wall gains are predictions from one profile sample and the kernel ratios; no end-to-end timing exists.
- Block pivoting was tested at four operators only (rcond 6e-7..2e-6); no case with a nearly singular diagonal block.
- B1 was tested for the IL closure at two backgrounds and 201x6; not for the displacement closure, not near the
  refused band, not beyond 0.54 Omega_K, not at 401.
- The nature of the metric resonances of section 3.2 (gauge, w-type or grid) and the pole positions for m = 2.
- Rotation-parameter models, B2 and C are designs with operation counts, not measurements.
- Smoothness of B, C, D in lambda is read from code, not differenced.

### 5.4 Adjacent observations (not acted on)

- cond(G) = 1.2e14 for the (8, 1) trial set: the Gram matrix of the trials is at the edge of double precision.
  Production is safe only because it uses QZ on the pencil.
- Muller needed 12 iterations (16 evaluations) at axis 0.84 from a start 1e-3 wide round a seed 1e-4 (relative) from the root,
  against 2 iterations nonrotating: with |Im omega| ~ 2e-6 the 1e-10 relative stop is below the stagnation floor
  of the imaginary part.

### 5.5 Resources [M]

| job class | size | wall | peak RSS |
|---|---|---|---|
| scratch build (library + driver), `-j 2` | — | not recorded | not recorded |
| struct (M1, M2), four runs | 201x6 | 6.1-6.4 s each | 1.80-1.81 GB |
| lu (M3) | 201x8; 401x8 (x2) | 6.5 s; 13.3 s | 1.75 GB; 3.49 GB |
| lu (M3), displacement axis 0.80 | 201x8 | 6.3 s | 1.76 GB |
| scan (M4), three runs + three verifications | 201x6 | 69-96 s; 19-28 s | 0.83 GB |
| qep (M6) | 201x6 | 9.6 s | 1.16 GB |
| gmres (M5), two runs | 201x8 | 9.2 s each | 1.67 GB |

One job at a time, no swap growth (1482 MB used before and after). Scratch tree, build and dumps deleted at the end.
