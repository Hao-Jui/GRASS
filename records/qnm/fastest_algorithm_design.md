# Fastest algorithm for the QNM pole problem: first-principles study — 2026-11-24

Brief `~/.celephais/briefs/brief_fastest_algorithm_fable_20261124.md`. Read-only on dev `05cc87c` (HANDOFF head;
QNM sources as at `735a73c`). Nothing was built or run; no number below was measured here.
Labels: [C] read from code; [M: record] measured by the cited record; [derived] follows from [C] by counting or
by an identity; [conjectured] not established; [P] wall prediction (count times a measured rate).
Identities for the dispatcher: `wolfram/fastest_algorithm_{1,2,3}.wl` (not run).

## 0. Result

No exact rearrangement that removes an order of magnitude was found. The survey is a product of three factors and
each is within a small factor of a structural floor:

1. factorisations per band = samples for completeness (9) + one per returned root; the second term is a standing
   acceptance contract and the first is close to what the accuracy of a rational fit allows (section 4);
2. cost of one factorisation = block-banded LU over the radial separator, 12.7 b^3 complex operations per radial
   node, b = 10 n_mu; no cheaper elimination order exists for this stencil (section 2);
3. work per factorisation outside the LU. This is the only factor with redundancy of a whole class left: the
   operator is "node coefficients times fixed stencils", and both closures still pay for forms that ignore it.

Ranked proposals (section 3): (1) one sum-factorised operator for assembly and for the frequency-derivative
products of both closures; (2) a graded exterior radial grid, which needs an owner ruling; (3) the unfilled
far blocks inside the LU. Together [P] about 1.3x on an IL survey, more on the m = 0 displacement survey where three
dense products equal the LU in operations, and 1.6x further only with (2). Six deeper candidates were counted and
rejected (section 5); two of them fail because one right-hand side costs half of eighteen (the factor is streamed
whole), which is the fact that blocks every "certify without a factorisation" route.

## 1. The discrete problem [C]

Unknowns. u = h/chi, ten helicity coefficients on the nodes (i, j), i = 2..n_s, j = 1..n_mu, plus n_c centre
values: N = n_c + 10 (n_s - 1) n_mu (`qnm_tensor_grid_mod.f90:242-251`). chi = (1 - s) exp(-lambda phi(s)),
phi = r_e s/(1 - s) - 2M log(1 - s), lambda = i omega (`:162-173`). Fluid: nt global trial coefficients c;
nt = (j_max+1)(k_max+1) = 18 for IL (8,1) and (j_max+1)(2 k_max+1) + k_max = 45 for displacement (5,3)
(`trial_functions_mod.f90:50,127`).

| | 401 x 8 | 801 x 8 |
|---|---:|---:|
| N (without n_c) | 32 000 | 64 000 |
| radial blocks, size b = 80, each row spans blocks b-3..b+3 (`qnm_tensor_grid_mod.f90:264-282,427-431`) | 400 | 800 |
| stored factor, N x 7b complex | 287 MB | 573 MB |
| LU, 12.7 b^3 per node (zgetrf 2/3, zgetrs 3, zgemm 9; `perturbation_grid_mod.f90:1065-1086`) | 2.6e9 | 5.2e9 |
| one solve set, 7 b^2 nt per node (`:1105-1130`), nt = 18 / 45 | 3.2e8 / 8.1e8 | 6.5e8 / 1.6e9 |

Operator. For an interior node (i, j) and field row kk (`qnm_tensor_grid_mod.f90:499-519`):

    (A u)(kk; i, j) = sum_k sum_t N_t(kk, k; i, j; lambda) (J_t u_k)(i, j),      t = 1..6
    J = (1, Dr, Dt_k, Drr, Dr Dt_k, Dtt_k)

Dr, Drr: radial sixth-order differences, reach 3 away from the ends (`perturbation_grid_mod.f90:777-802`, reach
scan `:744-748`); Dt_k, Dtt_k: dense n_mu x n_mu collocation matrices, one pair per field from its axis powers
(`:806-843`). Centre rows: angular mean of d_r(chi u) (`qnm_tensor_grid_mod.f90:456-467`); outer rows: sixth
difference (`:469-481`). Hence, off the rows that carry the mixed jet (surface support only, `:502`,
`potential_qnm_mod.f90:1938`):

    A_(i,ii) = Dr(i,ii) N_2(i) + Drr(i,ii) N_4(i)                    ii /= i: ray-diagonal, 10 x 10 per ray
    A_(i,i)  = N_1 + Dr(i,i) N_2 + Drr(i,i) N_4 + N_3 o Dt + N_6 o Dtt        dense 80 x 80              (K)

Frequency dependence.
- Vacuum node blocks N_t: exactly quadratic in lambda (`quadratic_block_terms`, `qnm_tensor_grid_mod.f90:603-652`;
  [M: `qnm_algorithm_research.md` 2.2]). Assembled: A = A0 + lambda A1 + lambda^2 A2 with A2 diagonal (10 entries
  per node) and A1 at 9.4 entries per row; A0 is 4-11 % filled [M: `il_algorithm_research.md:108-116`].
- Displacement closure (m = 0): matter block frequency-independent, so A is that quadratic plus the surface rows
  (`displacement_qnm_mod.f90:308,998-1001,1022-1023`). B = (B0 + lambda B1)/chi(s_i) (`:769-800`); C = (C0 +
  lambda C1) chi(x_q) through nine-point radial stencils (`:802-832`); S = D0 + lambda^2 G + C U (`:1087-1093`).
- IL closure (m /= 0): N_(1..3) += M_0 + sum_k f_k M_k, f_k = 1/(s - sigma_k), s = -i u^t (lambda + i m Omega),
  up to three poles per fluid node (`potential_qnm_mod.f90:1695-1701`); sources of the same form over chi
  (`:1698-1718`); weak maps (3 x 33 per quadrature point) = W_0 + lambda W_1 + sum_k f_k W_(2+k), metric part
  times chi(x_q) (`:1814-1817,1849-1850`); accumulation `:1860-1862`.
- Surface rows of both closures carry chi(y)/chi(s_i) and are formed per frequency (`:1913-2005`).

Reduction. A(lambda) U = B(lambda) (N x nt), S(lambda) = D(lambda) + C(lambda) U (nt x nt), poles = zeros of
the smallest eigenvalue mu of (S, G) (`qnm_mode_mod.f90:264-299`). A Hermite sample is S, S', S'' from one LU and
three solve sets: A U' = B' - A'U, A U'' = B'' - 2A'U' - A''U (`potential_qnm_mod.f90:1739-1786`;
`displacement_qnm_mod.f90:1035-1065`).

Survey (`qnm_mode_mod.f90:1333-1465`). Nine Chebyshev-Lobatto samples (`:41,1353-1359`); common-weight confluent
rational fit of S minus its exact Cowling part (`:1526-1528,1589`); a multiplicity-2 fit as guard, held-out bar
1e-5 (`:40,1544-1575`); every proposal certified by a true evaluation at the root with a Taylor-2 pencil step,
bar 1e-10 (`:1174-1301,566`). Contract [M: `il_taylor_cert.md:14`]: a true factorisation within 1e-6 |omega| of
every returned root.

Measured cost [M: `weak_rule_cost.md:13-31`, MPA1 sphere, 401, IL m = 2]: 24.6 s for 7 poles = setup 3.3 s + 16
LUs at 1.33 s; shares: LU, solves, residual and condition estimate 46 %, assembly, sources and jets 18 %, weak
projection 13 %, setup 13 %. Per call [M: `il_math_study.md:42-57`]: LU 0.61, assembly 0.34 (0.17 after the
mixed-jet skip), three solve sets 0.26, derivative right-hand sides 0.13, condition estimate 0.30-0.40 (seven
one-vector solves at 0.043 s), one 18-vector solve set 0.087 s.

## 2. Three floors [derived]

F1, elimination. The graph of A is a strip n_s x n_mu with dense angular coupling and radial reach 3; its minimal
separator is three radial nodes of 10 n_mu unknowns, which is the present block band. Reordering (rays as
separators, nested dissection, three-node blocks) only raises the count (three-node blocks: 24 b^3 per node).
Angular decoupling by l is exact only at Omega = 0 and only in a harmonic basis, not for collocation on eight rays.

F2, one factor per frequency. A(lambda') - A(lambda) = (lambda' - lambda)(A1 + (lambda' + lambda) A2) has full
rank generically (A2 has an entry in every field row), so no low-rank update relates two factors. Iterating on an old factor needs one-vector solves; each streams
the whole 287 MB factor: 0.043 s [M] against 0.61 s for a new LU, i.e. 14 solves buy a factorisation, while the
measured stationary iteration needs 22 corrections at a 20 % offset [M: `il_algorithm_research_2.md:78-80`].

F3, frequency count. A fit through K Hermite-2 samples reaches 1e-5 .. 1e-7 on the full band at K = 9 and
1.2e-10 only at K = 17 [M: `il_surrogate_repro.md` tables]. Roots at 1e-10 therefore cost about 9 + n_roots or
about 17 factorisations either way; the present 16 for 7 poles is on that line.

Floor for the measured IL survey [P]: 16 x (LU 0.45 .. 0.61 + solves 0.26) = 11 .. 14 s plus setup, against
24.6 s. Everything in sections 3.1 and 3.3 attacks the 7 .. 10 s that is not sweep work.

## 3. Proposals, ranked

### 3.1 One sum-factorised operator for assembly and derivative products (exact to rounding)

Identity (K) above [derived from `qnm_tensor_grid_mod.f90:499-519`]: every block of A is a short sum of node
coefficient blocks times scalars of fixed stencils. Three bodies ignore it today.

| Work per evaluation | Now [C] | With (K) [derived] |
|---|---|---|
| IL assembly (`potential_qnm_mod.f90:1733`) | 14 column pairs x 100 entries per node through `add_entry` with block lookup and an index function per column (`qnm_tensor_grid_mod.f90:505,554-567`): 4.5e6 calls | 6 ray-diagonal blocks x 2 scaled copies + one 80 x 80 fill per node: about 1e8 multiply-adds, contiguous, no lookups |
| Displacement operator value (`displacement_qnm_mod.f90:1022`) | Horner over three dense block sets: 3 reads + 1 write of N x 7b (1.15 GB of traffic at 401, 2.3 GB at 801) | node terms (3 x 600 per node, 92 MB at 401) + the same fill |
| Displacement A'U, A'U', A''U (`:1044-1058`) | three dense `zgemm` over N x 7b x nt: 3 x 8.1e8 = 2.4e9 at nt = 45, equal to 93 % of the LU count | node products on jets, 10 x 60 x nt per node (the IL body, `potential_qnm_mod.f90:1874-1911`): 3 x 8.7e7 |
| Stored displacement terms (`:308-316`) | three sets of N x 7b: 0.86 GB at 401, 1.7 GB at 801 | none |

- Rests on: (K); A1 and A2 sparsity [M] (the dense products multiply a matrix with 9.4 nonzeros per row stored as
  560 per row).
- Eliminates as a class: every per-frequency pass over the dense operator other than the fill the LU needs, and
  the second representation of the operator (IL holds node terms, displacement holds assembled sets).
- Count to wall [P]: IL survey: assembly 0.17 -> about 0.05 s per LU, 16 LUs: 1.9 of 24.6 s (8 %). Displacement
  Hermite-2 evaluation at nt = 45: linear algebra 2.6e9 (LU) + 2.4e9 (solves) + 2.4e9 (products) -> 5.1e9, i.e.
  32 % of its operations, plus two streaming passes. The wall share of those products is not in any record.
- Reuse: the IL derivative body `subtract_metric_derivative` (`potential_qnm_mod.f90:1874`) and
  `helicity_field_jets` (`qnm_tensor_grid_mod.f90:694`) serve displacement as they are, with frequency-independent
  matter; the fill is a rewrite inside `assemble_qnm_field_band` (all callers by `grep`: IL
  `potential_qnm_mod.f90:955,1733`, displacement `displacement_qnm_mod.f90:337,1029,1219`, Dirac
  `dirac_qnm_mod.f90:352,356`, wrapper `qnm_tensor_grid_mod.f90:318`). No new procedure is required.
- Conditioning: unchanged operator; sums are reordered, so pencils move at 1e-13 .. 1e-14 and the m = 0 parity row
  with no margin (9.4e-11 of 1e-10 [M: `il_math_study_2.md:45`]) may need a re-pin.
- Completeness: untouched (same samples, same fits, same certificates).
- Must be true: the displacement dense products are a visible share of an evaluation; (K) holds on every row
  outside the mixed-jet set (it does by `:502-517`; the projected-row route `:520-533` keeps its loop).
- Falsifier (existing binaries): 5 ms `sample` of one m = 0 survey on the stock test harness, as in
  `weak_rule_cost.md:33`; fail if `subtract_block_product` plus `quadratic_block_value` is below 10 % of the wall.
- Standing verdict touched: "precomputed sparse assembled terms" was rejected in `il_math_study_2.md:124` because
  the surface rows are not polynomial and assembly was 0.17 s. This differs: nothing is precomputed, the surface
  rows stay per frequency, and the displacement side (dense terms, dense products) was not part of that count. Its
  reopening condition (assembly above 15 % of an evaluation) is met at 17.7 % in `weak_rule_cost.md:27`, marginally.

### 3.2 Graded exterior radial grid (changes the discrete operator; needs an owner ruling)

- Observation: the fluid occupies 47-50 % of the radial nodes [M: `qnm_algorithm_research.md:324`]; the other half
  resolves a source-free field u from which the outgoing phase has been divided out, at the spacing chosen for
  the stellar surface. LU, solves, assembly, jets and memory are all proportional to N.
- Proposal: keep every interior and surface row; use every second or fourth node beyond the last surface-support
  node, with interface rows on the non-uniform stencil. N -> 0.75 N or 0.63 N: [P] 1.33x or 1.6x on all sweep work
  and on the factor memory, for both closures.
- Rests on [conjectured]: the root error is set at the surface (the perturbation ladder is irregular and tracks the
  cut cell [M: memory note of 2026-11-23]), so a sixth-order exterior at 2h or 4h is as accurate as now. Not a
  theorem; it is an accuracy statement to be measured.
- Failure modes: the outer extrapolation row and the outgoing rows were validated on the uniform grid only;
  weakly damped modes (Im about 1e-7) expose any complex near-zone error [M: IL surface package lesson]; a new
  interface stencil is a new discrete object.
- Completeness: survey machinery unchanged; the pole set must be re-established on the new grid.
- Falsifier (scratch, one build): the seven poles of case S of `weak_rule_cost.md` with exterior stride 2; pass if
  every Re and Im moves by less than a tenth of its own 401 -> 801 change.
- Standing rulings touched: "perturbation grid = s_gp(:n_s), no radial decoupling yet" and "no surface-fitted
  map" (owner). This proposal decouples only the exterior. Without that ruling it is not admissible.

### 3.3 Unfilled far blocks inside the LU (exact)

- Identity [derived; `wolfram/egal_fastest_algorithm.wl (section 3)`]: with half bandwidth three, block (b+3, b) is still its
  assembled value when pivot b uses it, because earlier pivots p < b update row b+3 only if p >= b. By (K) it is
  ray-diagonal: 10 nonzeros per row of 80 outside the mixed-jet rows. Column pivoting inside D_b does not move its
  columns.
- Count: the update `zgemm` of `perturbation_grid_mod.f90:1084` for j = b+3 is 3 b^3 of the 12.7 b^3 per node and
  becomes (3/8) b^3: 21 % of the LU operations; the same block saves one third of the lower products of the
  forward sweep (`:1108-1114`).
- Wall [P]: at most 21 % of 0.45 .. 0.61 s per LU, about 6 % of an evaluation; less if eight small products run at
  a lower rate than one large one.
- Standing verdict touched: "sparsity of the off-diagonal blocks inside the LU" (`il_math_study_2.md:123`) was
  rejected for D^-1 U. This uses the multiplier block, never D^-1 U, which is the stated reopening condition.
- Falsifier: `block_kernel_bench` of `il_math_study_evidence` with the j = b+3 product split per ray; fail below
  10 % on the factor.

## 4. Why the frequency count does not fall [derived from measured tables]

- Samples are information-bound. Data per LU is 3 nt^2 numbers; derivative orders beyond two cost a solve set
  plus a right-hand side each (0.087 + 0.13 s [M]) against 0.5 s per datum for a new node. At equal data,
  multiplicity 5 on 5-6 nodes is [P] 1.3x cheaper on the sampling half only, and the measured value of derivative
  data is mixed (Hermite-1 -> Hermite-2 at K = 9: 2x to 27x [M: `il_surrogate_repro.md`]). The untested item of
  `il_jet_order.md:5` (a higher-multiplicity global fit) is therefore worth at most about 15 % of a survey.
- The adjoint "2n+1" rule gives no gain here: S^(0..p) from p+1 forward sets, or S^(0..2p+1) from p+1 forward and
  p+1 adjoint sets; both are one set of nt solves per derivative order.
- Certificates are contract-bound: one true factorisation per returned root.

## 5. Counted and rejected (do not re-propose without the changed fact)

1. Certificate from interpolated sample solutions, no LU at the root. Identity [derived;
   `wolfram/egal_fastest_algorithm.wl (section 1)`]: with U = A^-1 B, Y = C A^-1 and any approximations,
   D + C Uh + Yh (B - A Uh) - S = -(Y - Yh) A (U - Uh): a second-order accurate pencil from two residuals and no
   solve. It fails on numbers: sample-interpolated states are 1e-5 .. 1e-8 accurate at the roots (model root gaps
   8e-9 .. 1.6e-5 [M: `il_surrogate_repro.md`]), the two-sided projection gained only 1.4e-4 -> 1.0e-6 instead of
   the square [M: same record, K = 6], and the damping bar needs about 1e-13 absolute in Im. It would also replace
   the contract of section 1. Reopen if interpolated residuals below 1e-9 are measured at every root of a survey.
2. The same with corrections on the nearest sample's factor. By F2 each two-sided correction is two one-vector
   solves (0.086 s) plus two products; ten corrections cost a factorisation, and nine retained factors are 2.6 GB
   at 401 and 5.2 GB at 801. Differs from the refuted factor reuse only in the bar (functional remainder instead
   of a 1e-13 residual); the operation count kills it independently of the bar.
3. Certification from two vectors on a new factor (U c and the adjoint, instead of 3 nt columns). Exact, but it
   keeps the LU and the assembly and removes about 0.3 s of 1.9 s per certificate while adding an adjoint
   projection body for IL. Below 10 % of a survey; not worth a second route.
4. Exterior-first elimination. With the exterior eliminated first, value solves touch interior blocks only, but
   the derivative right-hand sides act on the whole grid, and the exterior enters S' only through the derivative
   of its Schur complement [derived; `wolfram/egal_fastest_algorithm.wl (section 2)`], which costs a 3b-column exterior solve,
   more than the nt columns it would save. Confirms `il_math_study_2.md:122` (under 3 %; 5-6 % at nt = 45).
5. Exterior Dirichlet-to-Neumann model in frequency. The 3b x 3b map is analytic in lambda but a certificate
   needs it to 1e-13 at the root, which only its own elimination gives. Standing verdict kept.
6. Mixed precision, Krylov with nt right-hand sides, one-sided reduced spaces, pole deflation, black-box fits:
   standing verdicts; no changed fact found.

## 6. Attack on the two leading proposals

3.1. The strongest objection is size. On the IL survey it is worth 8 %, inside the 24-37 s run-to-run spread that
`weak_rule_cost.md:62` reports for the same job, so its IL gain may never be demonstrable; the displacement gain
rests on an operation count (2.4e9 dense operations) whose wall share nobody has measured, and large `zgemm` calls
run several times faster per operation than the small loops of the LU, so 32 % of the operations may be 10 % of
the wall. It also reorders sums on the certifying route of both closures, which has cost re-pins before, and the
shared assembly body has a caller (Dirac) that gains nothing and must stay bitwise or be re-verified.

3.2. The strongest objection is that it is not the same discrete problem, and the evidence that the exterior is
over-resolved is indirect. The quantity most sensitive to the exterior is exactly the one the owner ranks first:
damping read off the pole, 1e-7 for weak modes, produced entirely by the outgoing rows. A 4h exterior raises the
sixth-order truncation there by 4096; if the present exterior error in Im is above 1e-11 the proposal fails its own
bar. It also adds an interface stencil and a second grid spacing to a code whose owner has declined radial
decoupling twice.

## 7. Ranking

| Rank | Proposal | Class removed | Status | Predicted saving [P] |
|---:|---|---|---|---|
| 1 | 3.1 sum-factorised operator, both closures | dense operator passes and the duplicate representation | [derived] counts, wall unmeasured | IL survey 8 %; m = 0 evaluation up to 32 % of operations; -1.7 GB at 801 |
| 2 | 3.2 graded exterior | 25-37 % of N | [conjectured] accuracy; ruling needed | 1.33x .. 1.6x on sweep work |
| 3 | 3.3 unfilled far blocks | 21 % of LU operations | [derived] | about 6 % of an evaluation |
| - | higher-multiplicity fit (section 4) | 2-3 sample LUs | [conjectured] | at most 15 % of a survey |

## 8. Not determined by reading

- The wall share of `subtract_block_product` and `quadratic_block_value` in an m = 0 survey (decides 3.1).
- The present split of `factor_block_banded` between `zgetrf`, `zgetrs` and `zgemm` with one-node blocks; the
  only measured split is for three-node blocks, where `zgetrs` ran at about a fifth of the `zgemm` rate
  [M: `il_math_study.md:44-47`]. If that persists, an explicit block inverse is a rate change, not an algorithm.
- Whether the nine initial samples are needed for the guard or only for the proposals (K = 5 gave no silent miss
  on three bands in `il_surrogate_repro.md`); the panel knob `hermite_samples` can answer it on existing binaries.
- The exterior discretisation error in Im (decides 3.2).
- Current line numbers in `potential_closure_mod.f90`; the pole structure is cited from the records.
- All three Wolfram scripts are unrun.
