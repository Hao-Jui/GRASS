# P1 harmonic preconditioning of the production metric solve

## Decision and scope

**ACCURACY-FAILS.** At 401×8 the harmonic solver lost three of 27 displacement poles and added one. Substituting its nine initial Hermite jets into the direct survey reproduced the change. The IL case recovered all 11 poles. P1 took 7.16× the production wall on displacement and 3.53× on IL. Retain the direct block solve for both workloads.

[M] Detached GRASS `815a076325d3ce05b1623a6be9d7ade85d52a01c`. Both executables link the worktree's release `grass_ci_lib` and Accelerate. The donor is MPA1_SR, central density 10¹⁵ g/cm³, 401×41, axis ratio 0.8. Each process builds its own equilibrium. The perturbation grid is 401×8. W1 uses displacement (5,3), m=0, 45 columns. W2 uses IL (8,1), m=+2, 18 columns. Both use the production band, ω∈[0.3,11.536535939662851]. The stock two-branch IL entry supplied the positive-branch oracle. Timings cover the requested branch. All end-to-end runs use production’s full-column certificate. The older two-solve experiment supplied the archived GMRES and adjoint code. [Neon proposal](fastest_qnm_neon.md) · [Earlier experiment](two_solve_certification.md)

## Part A. Pre-run model and measured checks

The derivation and predictions were written before the first successful solver run. The quantitative checks below were added after measurement. [Pre-run analysis](../../build-test/p1_precond/part_a.md)

[D] Let M be the assembled metric operator, D its row maxima over absolute real and imaginary parts and A=D⁻¹M. The production residual and condition estimate refer to A. R uses one maximum per radial slab, with R=D on the surviving centre rows. T=diag(I_c,Q,…,Q). In transformed coordinates B=T⁻¹R⁻¹MT=H+E, with H the diagonal groups of B. Centre unknowns belong to the first group. The harmonic factors invert H, including its radial couplings, to working precision. The right preconditioner is P⁻¹=T H⁻¹ T⁻¹R⁻¹D.

[D] At fixed m the discrete test concerns the Casimir sectors. General rotations mix different m. H commutes with its sector projectors by construction. In a Casimir eigenbasis the commutator entry is (j²ₐ−j²ᵦ)Hₐᵦ. Exact commutation with the Casimir therefore requires equality of eigenvalues wherever retained entries couple them. W1 uses the symmetrised Casimir and parity surrogate. W2 diagonalises the original Casimir. Its cutoff eigenvalues include noninteger values and a numerical group need not represent a continuum multiplet. The spherical continuum allows helicity mixing within a common total angular momentum. Finite collocation, especially multiplication by angular coefficients followed by differentiation at eight rays, need not preserve those sectors. The rotating exterior has angular coefficients even in vacuum. In matter the source coupling and product-support surface rows add angular structure, including IL mixed derivatives. A radial outgoing carrier preserves any sectors its coefficient already preserves. The outer scalar sixth-difference row commutes exactly. Centre closure couples a weighted angular average to fewer surviving unknowns, so its rectangular coupling needs a separate test.

[M] The transformed off-group Frobenius fractions below accumulate all radial offsets by row class. The centre category includes neighbour rows that touch the centre. A support bin contains the whole radial slab if any ray is in product support. It includes the bulk terms on those rows. The outer roundoff agrees with the exact scalar closure. W1 has 21 groups and W2 23, both with maximum size seven. W2 uses the unsymmetrised Casimir eigenvectors, with archived κ₂(Q)=144.

| Workload | Centre coupling | Other matter | Other vacuum | Product support | Outer |
|---|---:|---:|---:|---:|---:|
| W1 | 0.562 | 0.00722 | 0.00289 | 0.0146 | 1.36e−15 |
| W2 | 5.64e−9 | 0.0136 | 0.00686 | 0.0244 | 3.51e−15 |

[D] With L=D⁻¹RT, K=AP⁻¹=L(I+EH⁻¹)L⁻¹. Every eigenvalue satisfies |z−1|≤‖EH⁻¹‖₂. If this last norm is q<1, exact GMRES has ‖rₖ‖₂/‖r₀‖₂≤κ₂(L)qᵏ. A small local off-group fraction alone does not give q. For unit v, |‖Kv‖₂²−‖K* v‖₂²| lower-bounds the full commutator norm.

[M] Near the first poles, the W1 15-vector Arnoldi compression gave |z|∈[0.406,1.594] and max|z−1|=0.594. W2 at dimension 12 gave [0.943,1.071] and 0.0764. The commutator lower bounds were 13.64 and 0.220. The corresponding lower bounds on ‖K−I‖₂ were 1.044 and 0.662. These are Ritz data and deterministic witnesses. Neither is a global upper estimate of non-normality.

[C] The pre-run expectation was roughly 10–25 iterations at axis 0.8, dependent on RHS. Greater oblateness or proximity to a local fluid pole can widen coupling. m changes the representation, while m≠0 on a spherical background still admits angular separation in the continuum. At a Schur zero M can remain regular. Radial refinement can increase residual cancellation in the second derivative. Angular refinement changes mode count, aliasing and Q conditioning. A uniform count in N_s, N_μ or frequency cannot be inferred from one grid.

### Residual and pole accuracy

[D] Write the pencil as S=S₀+CX with C the signed projection and MX=B. For r=D⁻¹B−AX̂, ΔX=X̂−X=−A⁻¹r and ΔS=−CA⁻¹r. For the jet residual r₁=D⁻¹(B′−M′X̂−MX̂′), ΔX′=−A⁻¹(r₁+D⁻¹M′ΔX) and ΔS′=C′ΔX+CΔX′. This uses the row scales at the evaluation point. For a simple pole the first-order shift is −l*ΔS v/(l*S_ω v). Isolation and |Im Δω|/|Im ω| must therefore be checked separately. For assembled row dots the componentwise rounding scale is γₛ(|A||x|+|b|). For the factored nodal action, A=D⁻¹(G₀+G₁Dᵣ+G₂Dᵣᵣ), absolute values must be taken before cancellation between terms, giving a scale γₛ[D⁻¹(|G₀|+|G₁||Dᵣ|+|G₂||Dᵣᵣ|)|x|+|b|] plus coefficient formation and boundary errors. Neither scale is a verified floor.

[M] The archived IL RHS at ω≈6.1943 discriminates among three sources of discrepancy. The Arnoldi residual was 6.76e−15 and ‖b−(AZ)y‖/‖b‖ was 6.81e−15. The archive applies P⁻¹ to the rounded sum Vy at `falsifier_f1_f3.f90:1000`. That produced 3.51036e−11. Combining the retained Zⱼ=P⁻¹Vⱼ gave 2.90708e−13. Re-evaluating the two rounded solutions and matrix coefficients in quadruple precision gave 3.51011e−11 and 2.45049e−13. The action on the difference of the two solutions was 3.51012e−11. The higher-frequency control gave 3.18e−11 and 2.91e−13 in double precision. Reapplying the preconditioner explains the old gap on these RHS. A universal 1e−13 true-residual target remains unsupported.

### Wall and memory break-even

[D] Count leading complex multiply-adds per radial slice. Set b=10N_μ, r=3, c=dN_d+h, with d=1–3 value/derivative batches and h the number of `dlacn2` forward/adjoint inverse calls. For production F=(⅓+r+r²)b³ and L_d=(1+2r)b². Let H_b include projecting the blocks and factoring them. One P1 step costs a_j=A_s+Q_s+(1+2r)Σ_g b_g²+orthogonalisation/data movement. P1 wins if H_b+Σⱼ kⱼaⱼ<F+cL_d. For common k,a with ka>L_d the threshold is c<(F−H_b)/(ka−L_d). Both leading totals scale with N_s at fixed b and k. Wall requires measured batch costs and scalar estimator costs. A no-condition training sample has d=3,h=0. Certification uses the jets requested at each call plus the actual estimator inverses.

[D] At b=80, F≈6.315e6 and L_d=44,800. The square/cube sums are 416/2528 on W1 and 412/2516 on W2. At k=14, using Neon’s 4160 sparse MACs, 2560 transform MACs and 2912 harmonic-solve MACs, even with H_b=0 and free orthogonalisation the W1 threshold is 70.1 columns. Dense 80×80 transforms give 27.1. W1 trains on 135 columns and W2 on 54. Forming Q⁻¹MᵢⱼQ by two dense products for each of seven offsets costs up to 2(2r+1)b³≈7.17e6 MACs per bulk slice before factorisation. The measured build includes these products. Packed pivot fill, irregular edge support and memory traffic also enter wall time. W2 justified the measurement.

[D] For complex doubles the leading direct band occupies 16N_s(2r+1)b² bytes. The implementation’s pivoted harmonic bands occupy 16Σ_g(3k_g+1)n_g bytes, where k_g=7b_g+c₀ and n_g≈N_s b_g. Panel width p and restart depth k add about 32N_s bkp bytes for V and Z, plus the sparse local coefficients, transforms and full RHS panels. At each frequency compare the maximum simultaneous allocation including closure, RHS, jets and survey cache. For half-RSS every live allocation peak must satisfy common + P1-specific ≤½ peak_direct. The jet and model caches present during training can change which call sets this peak. Single-vector factor storage alone cannot predict end-to-end RSS.

[C] The plausible candidate combined batched applications and recycling across value/jet columns. Frequency-to-frequency reuse saves setup only if convergence survives, and a projected factor alone omits measured couplings. An exact direct factor in this basis needs the remaining off-group elimination or an exact structured correction. The rotating graph already joined all 80 components at 1e−6 in `records/qnm/structural_floors.md`. There is no all-variants arithmetic exclusion.

## Part B and the production contract

[M] A scratch solve dispatch reuses production assembly in windows of 16 radial slabs. It packs exact nonzero angular coefficients acting on x, D_r x and D_rr x, including the mixed term, and copies the centre and outer rows. Windows supply row scales, projected factors, adjoint parity and independent residual replay. The action never stores a full inter-slab matrix. Each frequency learns a Ritz polynomial from a right-preconditioned solve, applies it to the remaining RHS and jets in a batch, and repairs each column using checked GMRES panels of width six. Forward and adjoint solves retain Z. The second repair following recycling or the third GMRES cycle may terminate with scaled normwise residual ≤8ε when repeated true-residual checks exceed 1e−13. The stopping score uses complex magnitudes with the realified matrix norm. The same norm appears in the adjoint stopping score. It is a heuristic. In the conventional complex one-norm both ‖A‖₁ and ‖A*‖₁ are ≥1 by production row scaling, so max(1,‖realify(A)‖₁) times the score bounds the corresponding computed residual ratio for either action. In the tagged surveys the maximum such scales were 1.536e−16 for W1 and 1.555e−16 for W2. The independent window check also probes floating-point evaluation error.

[M] T0 compared every interior band entry with independent production windows on both closures. Boundary rows are taken directly from production and included in the forward/adjoint action checks. W1/W2 Frobenius gaps were 8.675e−17/9.028e−17, worst row 2.220e−16/3.298e−16, forward 3.952e−16/4.712e−16 and adjoint 3.343e−16/3.685e−16. The bar was 1e−13. The scratch direct entry reproduced all 27 archived displacement roots, the production incomplete window, and all 11 positive-IL roots of a fresh stock two-branch run on this revision.

[M] At relative distance 5e−7 from the first direct pole, the production windowed solved-RHS residual was 1.266e−12/4.368e−13 on W1/W2. The P1 residual using the same independent windows was 5.233e−13/1.318e−13, with worst value columns 2.436e−12/4.159e−13. Relative S/S′ Frobenius gaps were 1.043e−14/1.515e−13 on W1 and 9.598e−16/1.500e−15 on W2. The prime denotes λ differentiation with λ=iω.

[M] The condition estimator received the production realified one-norm and iterative A⁻¹ and A⁻ᴴ actions on every requested call. At the same probes the direct/P1 estimates were 4.1930480491983e−7/4.1930480491948e−7 and 6.6568427539450e−7/6.6568427539474e−7. The production survey skips the solved-RHS residual when its closure requests that shortcut. It retains the full value and derivative columns, smallest generalized eigenvalue, isolation, admission, Newton/Taylor decisions and local floor. `dlacn2` is a numerical estimator even with LU. A rigorous factor-free lower bound would be (1−q)/(p‖A‖₁) for proved q≥‖I−AP⁻¹‖₁<1 and p≥‖P⁻¹‖₁. Neither enclosure was proved here. Some W1 poles exceeded their measured floor and the complete direct candidate set was lost. At a fixed frequency a direct fallback restores production arithmetic. Restoring a missed candidate requires a direct survey or a verified enclosure for every model input as well.

### T1. Roots, jets and origin of the failure

[M] The nine initial Hermite frequencies are shared. W1 then uses two adaptive samples per backend at different frequencies. Replaying the opposite backend there gives 13 distinct W1 inputs, and the standalone direct evaluator reproduces the shared control jet bit for bit. W2 has nine common inputs. Across those sets the maximum relative Frobenius gaps in S and S′ were 5.862e−13 and 1.017e−11 on W1, and 3.545e−13 and 6.999e−12 on W2. The largest initial W1 S″ gap was 2.318e−10.

| Workload | Production / P1 roots | Matched / lost / extra | Max relative frequency error | Max relative damping error |
|---|---:|---:|---:|---:|
| W1 | 27 / 25 | 24 / 3 / 1 | 2.3701e−10 | 1.9725e−2 |
| W2 | 11 / 11 | 11 / 0 / 0 | 3.2774e−13 | 2.0974e−7 |

[M] Lowest-band W1 losses were at Re ω=0.81300408, 0.86546608 and 1.00845245. The extra pole was at 0.76153593. Both W1 surveys returned status 5 and one incomplete window. W2 returned status 0. Every matched pole retained its damping sign and its two node counts. W1 root 13 had |Im ω|=2.4222e−9 and |ΔIm|=4.7778e−11. Its 1.97% damping difference is measured against the physical imaginary part.

[M] Among the 24 W1 matches, 11 met 1e−12, four more fell within a measured direct floor, and nine exceeded both. Direct had already measured 7.345e−11 at root 1 and 6.234e−11 at root 3. Their frequency errors were 6.213e−11 and 2.370e−10 respectively. For the other raw misses the isolated direct control called production’s five-point floor routine at the returned pole. This comparison uses the measured floor itself. The production acceptance tolerance may use four times it. Roots 20 and 24 missed their measured floors by only 2% and 5%.

[M] Before the first Newton call the W1 model returned 27 direct candidates or 25 P1 candidates. The three missing candidates and the additional one were identifiable at that point. In a controlled run the first nine S, S′, S″ triples alone were substituted by their stored P1 values. All other operations, including every subsequent metric solve, used direct production arithmetic. The 25 initial candidates agreed with P1 to all printed digits, and the final set matched all 25 P1 pole identities, with precisely the same three direct poles absent. This places the root-set change in the sensitivity of the Hermite candidate calculation to the training jets. A local Newton floor can explain an endpoint shift but cannot repair a missing candidate. Production locations are `qnm_mode_mod.f90:1358,1490,1598`.

[M] Independent evaluations at the three missing direct poles gave P1 eigenvalue isolations of 2.88e9, 1.99e10 and 2.28e9, with relative Newton corrections 2.16e−11, 2.95e−12 and 5.76e−11. The local pencils still contain those isolated near-zeros. At W1 root 3 the same-frequency S gap was only 1.11e−14, yet the direct and P1 Newton corrections differed by 1.09e−10 in absolute frequency. The linearised projection predicted −3.73e−11−3.39e−12i there. It gives a sensitivity scale, with additional scatter from the generalized eigensolve and search trajectory.

[M] Two model-only controls separated the value and slope from the curvature. Supplying P1 S and S′ with direct S″ gave 27 initial proposals. Supplying direct S and S′ with P1 S″ also gave 27. In both cases the direct proposal near 0.812972 disappeared and the proposal near 0.761526 appeared. Both retained the proposals near 0.865451 and 1.008428. Supplying all three P1 matrices together additionally removed those last two. Thus either partial substitution changes at least one candidate identity even when the proposal count stays fixed. The extra two losses occurred only in the full substitution among these controls.

### T2 and T3. End-to-end wall and peak RSS

[M] Single-thread native processes alternated by backend with the same input per pair. Hermite samples and certification calls were allowed to follow their unchanged decisions. W1 made 11 training and 42/35 direct/P1 certification evaluations. W2 made 9 and 16/17. The full W1 runs used 7605/6435 direct/P1 columns and 390/333 scalar estimator inverses. W2 used 1350/1404 columns and 164/175 estimator inverses. The assembly timer covers the metric band or nodal action preparation and its window reads. Closure coefficients, model construction, projection and eigensolves remain in the rest column. The stage totals exclude the common background startup. The wall and RSS ratios include it.

| Workload | Solver | Wall (s) | CPU (s) | Peak RSS (GiB) | Assembly (s) | Build (s) | Value + jets (s) | Condition (s) | Rest (s) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| W1 | Direct | 115.09 | 114.72 | 2.575 | 3.97 | 24.52 | 21.25 | 13.28 | 51.42 |
| W1 | P1 | 823.58 | 822.53 | 1.620 | 1.85 | 14.06 | 668.94 | 94.11 | 44.57 |
| W2 | Direct | 60.89 | 60.82 | 1.184 | 1.62 | 9.66 | 5.62 | 5.63 | 38.42 |
| W2 | P1 | 215.17 | 214.92 | 0.955 | 0.99 | 7.17 | 124.88 | 42.93 | 38.78 |

[M] Medians of the first three runs, computed independently per column. P1/direct wall was 7.156× on W1 and 3.534× on W2. Median peak RSS was 0.629× and 0.807×. One-minute system load at paired launches ranged from 2.54 to 5.75. W1 wall spread 2.46% direct, 3.23% P1 and 2.74% for their paired ratio. W2 wall spread 3.01% direct, 1.33% P1 and 1.66% for their paired ratio.

[M] The same 135 W1 or 54 W2 columns were requested at every measured uncached Hermite sample and certification call. Training skipped the condition estimator. The following are per-call means from the instrumented second pair. A fixed-overhead break-even leaves the production call time minus all P1 time outside its value, jet and condition solves. The last column scales the observed cost per effective RHS iteration linearly, including scalar estimator calls. It is a measured implementation budget, conditional on that scaling.

| Call | Direct wall (s) | P1 wall (s) | P1 solves + condition (s) | Affordable solve time (s) | Actual / affordable mean iterations |
|---|---:|---:|---:|---:|---:|
| W1 survey | 1.227 | 15.018 | 14.342 | 0.551 | 20.98 / 0.81 |
| W1 certification | 1.555 | 17.348 | 16.679 | 0.886 | 20.77 / 1.10 |
| W2 survey | 0.951 | 5.329 | 4.761 | 0.383 | 17.49 / 1.41 |
| W2 certification | 1.304 | 7.906 | 7.341 | 0.739 | 18.12 / 1.82 |

[M] At 401×8 the allocated W1/W2 harmonic band arrays comprise 58.2/54.8 MiB, excluding pivots. The bulk direct band model gives 274.1 MiB. Eliminating the P1 factor build altogether would save about 0.27 s per call here. The trial-wide Ritz polynomial cut the near-pole value-batch wall from 5.33 to 4.01 s on W1 and 1.50 to 1.16 s on W2 relative to independently iterated panels. On the first complete P1 surveys the instrumented iteration matvecs alone took 299.0/67.4 s and the preconditioner applications 385.1/83.4 s. The unchanged certificate charges those applications across all RHS. The lower W1 RSS also reflects the changed survey history.

### T4, T5 and limits

[M] With the deliberately symmetrised basis at m=+2 the true residual was 2.776e−2 after 80 steps. The corrected near-root probes at axis 0.8 used at most 23/16 iterations for W1/W2. At axis 1.0 the maxima were 18/14 at the same frequencies. Counts include recycling, repairs and the condition-estimator RHS. The Ritz compressions above come from its first forward RHS. Full axis-0.8 surveys reached 31/26. The largest per-RHS scaled residuals seen in the surveys were 5.19e−11/2.45e−11, across values, jets and condition solves.

[M] At axis 0.6 the cold equilibrium stopped at iteration three, ρ(2,1)=−666.609, before either metric solve (`spin_relaxation_mod.f90:380–381`). Starting from the converged sphere and stepping the axis ratio by at most 0.04 at the same central density reached 0.600 with Ωₑ=1.04365760. The W1/W2 probes then completed in at most 25/20 iterations at the same respective frequencies. The 0.6 and 1.0 checks used one frequency per workload.

[C] Abandon P1 for these two eight-ray workloads under the production contract. Reopen if a candidate can evaluate all 135 columns per W1 Hermite sample within the 1.23 s mean direct budget and preserve the complete direct low-band candidate set, followed by confirmation on W2. Grid 801 was conditional on a surviving 401 variant. Larger angular grids, across-frequency recycling, a genuine block Arnoldi basis and an exact compressed direct factor were not timed. The data establish a result for the measured implementation and contract.

## Scratch sources and reproduction

The source search was `rg -n 'subroutine (assemble_qnm_field_band|subtract_metric_derivative|solve_block_system|subtract_block_product|apply_block_inverse|build_o3_precond|apply_o3_inv|gmres_o3|gmres_true|apply_scaled_matvec)' src build-test/p1_precond/archive`. Inspection included the F2, F2-IL and F4 bodies. The archived F1/F3 basis, nonsymmetric eigensystem, Givens rotations, sorting, background and survey reporter are called or reused. The production closures and root search retain their implementations.

| Added or adapted scratch procedure | Nearest existing body and reason for the difference |
|---|---|
| `prepare_action`, `apply_metric`, internal `boundary`, `check_slice` | `qnm_tensor_grid_mod.f90:327,841`, archive `apply_scaled_matvec:1139` and production `subtract_block_product:1019`. New representation factors the zeroth-order stencil, batches RHS and applies its adjoint. Independent coefficient reconstruction tests its index map. |
| `build_harmonics`, `precondition` | Archive `build_o3_precond:801`, `apply_o3_inv:1008`, F4 band packing/`zgbtrf`. New storage consumes production windows one at a time, includes the D/R conversion and solves grouped RHS with `zgbtrs`. |
| `solve_columns`, `gmres_panel`, `ritz_report`, `estimate_condition` | Archive `gmres_o3:923`, `gmres_true:1595` and production `solve_block_system:872`. Retained Z, RHS panels, recycled Ritz polynomial, restart tests and the Krylov inverse callbacks to `dlacn2`. The stall control modifies the archived update in place. |
| `harmonic_sample`, `iterative_derivatives` | Production `assemble_qnm_field_band:327`, its `replay_rows` callback and `solve_block_system:872`. These dispatch the two existing closure paths and keep a frequency's harmonic factors for its jets. |
| `single_frequency`, `replay_frequencies`, `potential_floor_value`, `read_samples`, `seconds` | Archived `production_eval` and survey driver, production closure callbacks, `measure_survey_floor:2152` and `survey_potential_band:146`. These add matched-frequency file I/O, the IL type adapter and elapsed counters. The Fortran comparison reads variable-size complex matrices. Perl reduces printed roots with their one-to-one indices, errors, physical damping and local floors. Production's private `match_hermite_roots:1468` returns logical matches only. |

The TSV includes roots, identical-frequency samples, estimator and isolation outputs, individual pairs, per-frequency split and iteration counts, controls and resource measurements. Rebuild instructions and actual stdout/stderr are in scratch. [Test TSV](p1_harmonic_preconditioner.tsv) · [Reproduction](../../build-test/p1_precond/reproduction.txt) · [Logs](../../build-test/p1_precond/logs)

## Resources per job

Native process wall, user plus system CPU, peak resident bytes converted to GiB, and system swapout changes. All measured solver processes reported zero swaps. The first three build attempts used a sandbox timer that returned wall and CPU only. Compiler jobs have no system swapout sample. The early `known-W1` harness lacked its output directory. The final stock and pencil checks ran with isolated output directories.

| Job | Wall (s) | CPU (s) | Peak RSS (GiB) | Swapouts (pages) |
|---|---:|---:|---:|---:|
| T0-W1 | 16.15 | 16.04 | 0.957 | 0 |
| T0-W2 | 10.57 | 10.55 | 0.739 | 0 |
| archived-stall | 12.04 | 11.91 | 1.261 | 0 |
| baseline-W1 | 113.18 | 112.88 | 2.587 | 0 |
| baseline-W2 | 60.96 | 60.82 | 1.175 | 0 |
| build-base | 29.95 | 48.67 | unavailable | unobserved |
| build-candidate | 13.86 | 13.61 | unavailable | unobserved |
| build-compare | 0.16 | 0.15 | 0.040 | unobserved |
| build-final | 2.46 | 2.40 | 0.123 | unobserved |
| build-plane | 6.63 | 6.41 | 0.459 | unobserved |
| build-replay | 0.53 | 0.49 | 0.072 | unobserved |
| build-stall | 6.61 | 6.63 | 0.424 | unobserved |
| build-tags | 9.48 | 9.48 | 0.460 | unobserved |
| build-tags-first | 12.95 | 2.90 | 0.288 | unobserved |
| build-warm | 0.35 | 0.35 | 0.071 | unobserved |
| build2 | 1.96 | 1.92 | unavailable | unobserved |
| hybrid-W1 | 95.07 | 94.98 | 1.833 | 0 |
| known-W1 | 0.22 | 0.12 | 0.009 | 0 |
| pair1-direct-W1 | 112.36 | 112.34 | 2.588 | 0 |
| pair1-direct-W2 | 62.25 | 62.06 | 1.184 | 0 |
| pair1-p1-W1 | 819.93 | 818.80 | 1.620 | 0 |
| pair1-p1-W2 | 217.30 | 217.04 | 0.953 | 0 |
| pair2-direct-W1 | 115.09 | 114.72 | 2.572 | 0 |
| pair2-direct-W2 | 60.89 | 60.82 | 1.207 | 0 |
| pair2-p1-W1 | 823.58 | 822.53 | 1.701 | 0 |
| pair2-p1-W2 | 215.17 | 214.92 | 0.960 | 0 |
| pair3-direct-W1 | 115.12 | 115.05 | 2.575 | 0 |
| pair3-direct-W2 | 60.43 | 60.37 | 1.168 | 0 |
| pair3-p1-W1 | 846.40 | 845.41 | 1.596 | 0 |
| pair3-p1-W2 | 214.45 | 214.14 | 0.955 | 0 |
| plane-curvature-W1 | 14.99 | 14.98 | 1.488 | 0 |
| plane-value-slope-W1 | 15.28 | 14.97 | 1.486 | 0 |
| probe-direct-W1 | 3.59 | 3.58 | 0.993 | 0 |
| probe-direct-W2 | 5.73 | 5.71 | 0.786 | 0 |
| production-W2 | 83.14 | 82.96 | 1.208 | 0 |
| recycled-W1 | 12.58 | 12.45 | 1.203 | 0 |
| recycled-W2 | 9.06 | 9.03 | 0.789 | 0 |
| replay-direct-W1 | 45.45 | 45.22 | 1.254 | 0 |
| replay-p1-W1 | 87.98 | 87.91 | 1.270 | 0 |
| robust-W1-0.6 | 0.19 | 0.15 | 0.017 | 0 |
| robust-W1-1.0 | 11.60 | 11.57 | 1.193 | 0 |
| robust-W2-0.6 | 0.16 | 0.15 | 0.017 | 0 |
| robust-W2-1.0 | 7.08 | 7.07 | 0.776 | 0 |
| robust-warm-W1-0.6 | 14.97 | 14.87 | 1.163 | 0 |
| robust-warm-W2-0.6 | 10.26 | 10.25 | 0.788 | 0 |
| wrong-W2 | 6.07 | 6.05 | 0.596 | 0 |
