# Design: rotating m = 0 modes in maximal slicing + Dirac gauge (Opus, design only, 2026-11-21)

Brief `~/.celephais/briefs/brief_rotating_dirac_design_opus_20261121.md`, accepted with three added requirements (stage-I error, root-list owner decision, in-place reuse). Worktree `GRASS.wt/rot_dirac` at `4c20c7f`. Nothing is implemented. Labels: [M] measured here (one probe), [P] read from code, [A] assumption or estimate, [V] checked in the published source. The Wolfram identities (section 6) are unrun.

## Summary
- Gauge: linearised maximal slicing and Dirac gauge on the perturbation only. The GRASS equilibrium is not remapped.
- Stage I is the linearised system with the conformal spatial perturbation frozen (δγ̃ = 0, so h_ij = c γ_ij): five fields, five rows. Parity predicts the operator is λ-independent, giving one real factorisation and one DGGEV per star. It is `dirac_qnm_mod` generalised in place and reduces to it at Ω = 0.
- Stage II takes one complex Newton step of the full system (stage I plus trace-free δγ̃ with outgoing TT) from each stage-I root. It supplies Im ω and bounds the stage-I error. Stage III iterates that step where it is not small.
- Open owner decision: report F + H only (est. 15-20 s at axis 0.80 / 401) or all band roots (est. 110-140 s). Trial set (8,2) contains (8,0) exactly; its Gram condition is at most 9.2e8 on every probed background [M].

## 1. Gauge (decision 1)
Impose δK = 0 and the linearised Dirac condition δH^i ≡ 𝒟_j δγ̃^{ij} = 0 on the perturbation, where 𝒟 is the flat derivative of f = diag(1, r², r² sin²θ) in the GRASS chart and γ̃^{ij} = (γ/f)^{1/3} γ^{ij}. The quasi-isotropic equilibrium is kept. Reasons [P]: (i) the frequencies are gauge invariant, and the gauge of a perturbation is independent of the background chart; (ii) `evaluate_qnm_metric_rows` returns the exact raw δR_ab on the existing chart (qnm_metric_rows_mod.f90:44-82), so the background's departure from Dirac gauge needs no residual terms, and the only background residual is the discrete equilibrium residual Q0, entering through δP·Q0 as in the landed rows (dirac_qnm_mod.f90:329-336); (iii) the equilibrium is maximal (stationary, circular, K0 = 0), so δK = 0 is consistent with it; (iv) a remap would move the surface, the fluid maps and the jets the surface moments rely on; (v) at Ω = 0 the background is conformally flat, so continuity is automatic.

Split: stage I has four elliptic fields (c, a, δω, b_θ) and one field transported radially from the centre (b_r, by δK = 0, as landed). Stage II adds five trace-free fields with a wave principal part. Falsifiers: W10 (the Dirac gauge is attainable on the background) and T1.

## 2. Stage I: what it solves (decision 2)
Freezing the two TT fields leaves the trace part of δγ̃ under a homogeneous system (Dirac plus the linearised determinant condition). That system is an O(h0) = O(Ω²) perturbation of the identity, so δγ̃ = 0 and h_ij = c γ0_ij [P, derived]. The spatial perturbation is conformal to the actual, non-conformally-flat background, so **stage I is the CFC-like system, applied to the perturbation only**.

Unknowns, with their (t,φ)-reversal class:
- c, a, w = δω [even], through the circular potentials δγ = (a+c)/2, δρ = (a−c)/2, δα = c/2, δω = w (`potential_variation_metric`, axisymmetric_fluid_rows_mod.f90:102). The landed map (dirac_qnm_mod.f90:349-356) is the case w = 0.
- b_ϖ, b_z [odd], with h_tϖ = λ b_ϖ and h_tz = λ b_z: cylindrical frame coefficients (`helicity_frame_jets` unit 2 and the half-sum of units 5 and 6) with exponents (q,p) = (1,0) and (0,1). The existing angular matrices and dropped centre values (qnm_tensor_grid_mod.f90:232-241) therefore supply centre and axis regularity. At l = 0 they carry the landed b = h_tr/λ.

Rows at every node i ≥ 2 on all rays. Q = R − 8πS, and the projector is varied with δn^a = −g^{ac} h_cd n^d − ½ h_nn n^a (the landed dn at Ω = 0):
- R_H = ½ δ[Q_ab (n^a n^b + γ^{ab})] (Hamiltonian; landed row 1).
- R_L = δ[Q_ab n^a n^b] − λ k/N, with k = δK = λ (D_i b^i − (3/2) c)/N (lapse; landed row 3).
- R_K = k/λ (maximal slicing, first order; landed row 2).
- R_θ = (δ[n^a Q_aθ] − κ ∂_θ k)/λ, with κ fixed by W3 so that R_θ contains no second derivatives of b_r.
- R_φ = δ[n^a Q_aφ] (frame-dragging perturbation).

**Not imposed:** the radial momentum row δ[n^a Q_ar] and the five trace-free evolution rows, whose TT projection is the frozen wave equation. Both hold exactly for l = 0 data at Ω = 0, where there is no TT sector. Both are reported as residuals.

Boundaries. Centre: c, a and w share one value and take the angular-mean derivative row (the existing centre rule without the outgoing phase factor); b has no centre value, so it vanishes there. Outer node (r ≈ 1e9 r_e): r u' + u = 0 for c and a (landed), r u' + 3u = 0 for w, R_K for b (landed), and the tangential b component = 0 in place of R_θ. Matter: the surface enters through the production surface moments; metric stencils cross s*, as in the landed route, because the metric is C¹ there.

λ-independence [P, derivation; W1]. Under the background's (t,φ) → (−t,−φ) symmetry, odd rows carry odd powers of λ on even fields and even powers on odd fields. The constraint rows are first order in time, and R_L has the ∂_t K term removed. b enters δK_ij only in the rr, rθ, θθ and φφ components; the even rows see δK_ij only through K0^{ij}, which is nonzero only in rφ and θφ, so b does not reach them. Every block is therefore λ-independent. The metric profiles of all trials come from one real factorisation, and the weak form gives the affine real pencil K u = ω² (G + M_β) u: even fields reach the stiffness through the projection columns at λ = 0, odd fields reach M_β at λ = 1 (as dirac_qnm_mod.f90:269-295). One DGGEV solves it. Code assertion: the odd-row blocks at λ = 0 and the λ¹ parts of the even-field columns vanish to rounding.

Trials: (8,2), 47 trials. The k = 0 family (j ≤ 8) is the landed (8,0); k = 1 and 2 are the l = 2 and l = 4 families. Fallback (8,1), 28 trials. Probe [M]: the (8,2) Gram condition is 2.59e7 (N1, Ω = 0), 2.69e7 (axis 0.99), 9.23e8 (axis 0.80) and 2.18e7 (SLy, Ω = 0); (8,3) reaches 1.86e10 at axis 0.80. The cutoff is 1e15 (qnm_mode_mod.f90:28).

### Stage-I error and its bound (requirement 1)
The stage-I solution is the full solution without the TT feedback. Its eigenvalue error is the stage-II step δω₁ (section 3), up to O(|δω₁|²/gap) [P].

Scaling [A]: on a quasi-radial branch the l = 2 content is O(Ω²), and so are the TT amplitude and the residual of the unimposed rows. The eigenvalue error is bilinear in that residual and the dual TT response, hence O(Ω⁴). On an l ≥ 2-dominated root the TT amplitude is O(1): stage I is then a CFC-type nonradial mode with an O(1)-coupling error, expected around 1e-2 relative [A].

Pre-registered bound: the measured Re δω₁/|ω| for every band root on the N1 ladder (axis 0.998, 0.995, 0.99) and at axis 0.80 (N1 at e_c 2e15 and the BU star).

Branch: a root may be reported from stage I alone only if |Re δω₁|/|ω| < ε_L and |δω₁| < 1e-2·gap. ε_L is the Lorenz route's own perturbation error on the same star at 401 (N1 F 7.3e-6, H1 2.0e-6; SLy F 4.73e-4, H1 2.13e-4; HANDOFF.md:262-263), and gap is the distance to the nearest other stage-I root. Otherwise stage II is applied, followed by stage III when |δω₁| ≥ 1e-2·gap. Prediction [A]: the ladder passes (δω₁ ≲ 1e-7); N1 at axis 0.80 fails against ε_L = 7.3e-6; l ≥ 2 roots fail everywhere. **Production therefore applies stage II to every reported root and has no "conservative" label.** Stage I alone stays a diagnostic.

## 3. Stage II / III: damping and the full correction (decision 3) — SUPERSEDED, see end of record
Full system at λ = iω0:
- Unknowns: the stage-I fields plus five trace-free δγ̃ components, as helicity spatial coefficients carrying the outgoing factor χ of `outgoing_phase` (qnm_tensor_grid_mod.f90:135). The elliptic fields are unphased.
- Rows: the stage-I rows, now including the δγ̃ terms, plus the Dirac-reduced trace-free rows E'_ij = [δR_ij − 8π δS_ij − G_ij(δH)]^TF, where G is a gauge-gradient subtraction analogous to the Lorenz one (qnm_metric_rows_mod.f90:56-72).
- On each radial node, the l = 0 polar and l = 1 axial angular projections of E' are replaced by the same projections of the Dirac rows, which force those sectors to zero (W7). For l ≥ 2 the Dirac condition propagates (W5); this is measured (T3).
- The operator is held as A0 + λA1 + λ²A2 (`quadratic_block_terms`, qnm_tensor_grid_mod.f90:513).

Step: (ω0, x, y) is a stage-I root with its right and left trial vectors from DGGEV, and μ(ω) is the eigenvalue of the reduced full S(ω) nearest 0 (`smallest_qnm_eigenvalue`, qnm_mode_mod.f90:235, which also returns the left vector). Then δω₁ = −μ(ω0)/μ'(ω0) = −yᵀS(ω0)x / yᵀS'(ω0)x, using S_c(ω0)x = 0; each root costs one factorisation plus nt solves. Error [P]: O(|δω₁|²/gap). There is no separate O(Im/Re) term because μ' is the derivative of the full operator. For quasi-radial roots |δω₁|/|ω| ~ Ω⁴, which is negligible.

Stage III runs `newton_qnm_root` (qnm_mode_mod.f90:374) to |step| ≤ 1e-12|ω|, at most 6 steps. Two roots within 4|δω₁| are solved as a 2×2 cluster; failure gives "unresolved". The one-step correction fails at avoided crossings (F with l = 2 or inertial roots at high spin) and where F enters the inertial band near the turning point. m = 0 has no CFS crossing. Unstable roots keep their stage-I growth, labelled "dynamical growth", since a growing mode has no periodic energy balance.

Independent check: Im ω = P∞/(2E_c) (W9). P∞ comes from the TT amplitudes at the outer node, using the extraction in `classify_qnm_root` (qnm_mode_mod.f90:2474) extended to return angular amplitudes; E_c comes from the stage-I pencil. At the smallest spins the flux is quadratic in the O(Ω²) amplitude and involves no cancellation, so it becomes the primary Im if the feedback shows a precision floor there (T3).

## 4. Discretisation and cost (decision 4); owner decision on the root list (requirement 2)
Grid: `quasiradial_grid_nodes()` = [perturbation_radial_nodes(), 8] (displacement_qnm_mod.f90:127), so the refinement knob applies unchanged. Stage I is 5 fields × 8 rays, real, in the block-tridiagonal partition with field count 5. Stage II is 10 fields × 8 rays, complex, the same size as today's 10-helicity system.

Cost inputs [M, earlier records]: a 401×8 ten-field block factorisation takes 0.63-0.67 s and assembly 1.10 s per evaluation (HANDOFF.md:1899-1901, 3646-3651); the Loewner survey at axis 0.80 takes 84.52 s and finds 32 roots in band with trials (5,2) (HANDOFF.md:597-598); the landed Ω = 0 Dirac call takes 0.418 s (records/qnm/qnm_dirac_monopole.md:324). Estimates [A]: stage I 1.5-3 s (half an assembly, a real factorisation about 1/32 of the complex one, 47 RHS, projection); stage II coefficient form 3.3 s once, then about 1 s per Newton step (factorisation, 47 RHS, projection).

| Option (axis 0.80, 401, N1 e_c 2e15) | Roots reported | Estimated wall [A] |
|---|---|---|
| A: F + H only. Quasi-radial roots (Gram fraction of the l = 0 trial family ≥ 1/2), stage II on each, stage III on promotion | ~6 | 15-20 s |
| B: all band roots. Stage II on each, stage III (~3-4 steps) on the l ≥ 2 roots | up to 47 (today 32) | 110-140 s |

Option A removes today's l ≥ 2 and inertial m = 0 roots from `solution_properties` and prints how many were removed. Option B keeps the full list but misses the 60 s target, unless stage III is driven by the existing Hermite/Loewner survey on the Dirac S(ω), which is survey-class (~85 s). **OPEN OWNER DECISION: A or B.** The design and the tests below hold for both.

## 5. Reuse (decision 5; requirement 3)
One body: `dirac_qnm_mod` is generalised in place. With Ω = 0 and monopole-only trials it takes today's single-ray path (radial_block assembly, 3 fields, ray-1 profiles), so the Ω = 0 pins stay bitwise. Otherwise the same routines run on all rays with 5 fields. Rotation terms enter only as added summands that are exact zeros at Ω = 0 (g_tφ, n^φ, K0, w, b_θ), never as rewrites of existing expressions; for example N = sqrt(−g_tt + g_tφ²/g_φφ).

| Function | Change | Current body / nearest |
|---|---|---|
| `solve_dirac_qnm`, `dirac_background_modes` | lift the Omega /= 0 refusal; trial list (8,2), (8,1); left vectors; root classes | dirac_qnm_mod.f90:44-152 |
| `dirac_radial_profiles` | per-ray profiles; rows R_θ, R_φ; field count 5 | :158-236 |
| `project_dirac_rows` | rotating n, δn, δγ^{ab}; projections n^a Q_aθ, n^a Q_aφ | :301-337 |
| `dirac_metric_jets` | potential 4 (w), all six jets, h_tϖ and h_tz units | :341-363; `potential_variation_metric`, `helicity_frame_jets` |
| `trace_variation` | b_θ terms; also returns the θ-derivative used by R_θ | :366-377 |
| `dirac_pencil` | parts h_tθ (at λ = 1) and w; drag terms of c | :240-297; `displacement_projection_column` |
| `assemble_qnm_metric_band`, `qnm_unknown_index`, `qnm_radial_blocks` | 2D multi-field option with per-field exponents (generalises `radial_block` to all rays) | qnm_tensor_grid_mod.f90:232-376 |
| `real_generalized_eigenpairs` | optional left vectors (DGGEV 'V','V') | f_mode_continuation_mod.f90:148 |
| `evaluate_qnm_metric_rows` | gauge-vector parameter: Lorenz C_b or Dirac δH (stage II) | qnm_metric_rows_mod.f90:54-72 |
| `classify_qnm_root` | return the TT angular amplitudes needed for P∞ | qnm_mode_mod.f90:2474 |

Called unchanged: `solve_block_system`, `angular_derivative_matrices`, `quadratic_block_terms`, `outgoing_phase`, `smallest_qnm_eigenvalue`, `newton_qnm_root`, `select_qnm_trial_set`, `prepare_displacement_qnm`, `prepare_displacement_projection`, `displacement_grid_stress`, `displacement_point`, `sign_changes`.

New bodies that cannot be avoided (search: `rg -n -i 'canonical|luminosity|radiated|power|tt_ratio|plgndr' src` and the subroutine searches above):
- **N1, angular-projection row recombination for stage II (l = 0 polar, l = 1 axial).** Nearest: the centre angular-mean rows (qnm_tensor_grid_mod.f90:378-389), which average one scalar coefficient. The new rows project trace-free tensor rows onto spherical tensor harmonics, a different functional (tensor weights per helicity and ray).
- **N2, flux and canonical-energy evaluation (P∞, E_c).** Nearest: `classify_qnm_root`, a max-ratio diagnostic with no angular integral, and the kinetic Gram (displacement_qnm_mod.f90:286-292), which is only the λ² part of E_c.
- **N3, the stage-II evaluate adapter for `newton_qnm_root`.** An adapter like `evaluate_survey_trial`; it adds no new operation.

## 6. Wolfram identities (for the Codex lane; extensions of the astra list, nos. 1-12)
Setting: metric g = −e^{γ+ρ} dt² + e^{2α}(dr² + r² dθ²) + e^{γ−ρ} r² sin²θ (dφ − ω dt)², with γ, ρ, α, ω arbitrary functions of (r,θ) and no field equations assumed unless stated. N = e^{(γ+ρ)/2}, n^a = (1,0,0,ω)/N, K_ij = (L_β γ − ∂_t γ)/(2N). Fields ∝ e^{λt}, m = 0. Stage-I perturbation and rows R_H … R_φ as in section 2. Perfect fluid T = (e+p) u u + p g with u ∝ (1,0,0,Ω), Lagrangian displacement (ξ^r, ξ^θ), Δ(h u_φ) = 0, adiabatic Δp.
- W1 (extends 8): each of R_H, R_L, R_K, R_θ and R_φ, curvature and matter parts alike, is independent of λ for arbitrary jets (to second order) of c, a, w, b_ϖ, b_z and ξ. R_H, R_L and R_φ contain no b; R_K and R_θ contain no w.
- W2 (replaces 10): take ω ≡ 0, with γ, ρ, α functions of r, c, a, b_r functions of r, and w = b_θ = 0. Then R_H, R_L and R_K equal the landed expressions (dirac_qnm_mod.f90:301-337, 366-377) identically, and R_θ ≡ R_φ ≡ 0. For arbitrary (r,θ) dependence at ω ≡ 0, the w columns of R_H, R_L, R_K, R_θ and the (c, a, b) columns of R_φ vanish.
- W3 (extends 5): find the κ that makes R_θ free of second derivatives of b. Expected κ = −1/2 when the row is normalised as D_j δK^j_θ − D_θ δK [A]; the prototype's 2/3 removed only the explicit trace gradient. Then the principal symbols are block triangular: Laplacian-type on c (R_H), a (R_L), w (R_φ) and b_θ (R_θ), with R_K first order and a nonzero k_r coefficient on b_r.
- W4 (extends 4): E' − E^TF is linear in δH and ∂δH. On {k = 0, δH = 0}, the ten linearised Einstein-matter equations are equivalent to {stage-I rows, E'} together with δ[n^a Q_ar] = 0, and λ δ[n^a Q_ar] is a combination of the imposed rows and their first derivatives (contracted Bianchi identity).
- W5 (new): on any solution of the imposed stage-II rows, (δH^i, δ[n^a Q_ar]) satisfy a homogeneous linear system. Derive it and show its frozen principal symbol is invertible for real k ≠ 0 and λ = iω.
- W6 (= 6): with δH = 0, the stage-II trace-free block has exactly two null polarisations.
- W7 (new; zero correction at Ω = 0): at ω ≡ 0, with spherical background and spherical stage-I fields, the δγ̃ sources have zero l ≥ 2 content. The linearised Dirac condition on the l = 0 polar tensor A(r)(n^i n^j − f^{ij}/3), and on the l = 1 axial tensor δγ̃^{rφ} = F(r)·(l = 1 axial factor), is a first-order ODE whose only solution regular at r = 0 is zero. Hence δS x = 0 and δω₁ = 0 for l = 0 trials.
- W8 (= 9): the l = 0 / l = 1 projections annihilate no other sector. The radiative projection is zero for the spherical tensor and nonzero for the wrong variant (helicities 9 and 10 treated as TT, giving a(1−μ²)/4).
- W9 (extends 12): a far field δγ^TT_ij = Re[A_ij(θ) e^{iω(t−r*)}]/r in the GRASS exterior carries P∞ = (ω²/32π) ∮ A^TT_ij Ā_TT^ij dΩ; express it through the helicity ++ and -- coefficients and χ. Determine the normalisation C in 2E_c = C ω0² xᵀ(G + M_β)x, and show Im δω₁ = P∞/(2E_c) at first order with λ = iω, so Im ω > 0 decays.
- W10 (extends 5): the gauge operator ξ ↦ 𝒟_j δ_ξ γ̃^{ij} has an invertible principal symbol on the background at the probed axis ratios (h0 = γ̃0 − f is O(Ω²)).

Kept: no. 1 (K[g_QI] = 0), no. 7 (frozen boundary symbol), no. 11 (Ω² quadrupole drive). Dropped: no. 2 (no remap) and no. 3 (stage I is defined by δγ̃ = 0, and stage II uses the determinant condition inside W4).

## 7. Decisive tests (pre-registered; each run once unless stated; 401×8, MDIV 41, trials (8,2))
- **T1, Ω = 0 limit.** SLy_SRq and N1 at e_c 2e15 through the 5-field path. The l = 0-family roots (SLy F-H3, N1 F and H1) equal the `dirac_qnm_mod` roots to ≤ 1e-12 relative, and their stage-II |δω₁| ≤ 1e-14|ω|. The existing Ω = 0 pins stay bitwise on the single-ray path. Continuity: a quadratic δ → 0 fit of Re ω_F² through axis 0.998, 0.995 and 0.99 (N1) lands within 1e-6 of the Ω = 0 root (Lorenz today: 1.1e-5, records/qnm/m0_rotating_qnm.md:43).
- **T2, Ω⁴ scaling (N1 ladder).** Im ω_F > 0. The log-slope of Im/Re against Ω_e lies in [3.5, 4.5] on both intervals. Against the Lorenz route on the same trial set, |Re_D − Re_L|/Re changes across the ladder by ≤ max(ε_L, 1e-5).
- **T3, consistency.** |Im δω₁ − P∞/(2E_c)| ≤ 0.1·Im at each ladder point and at axis 0.80. The incoming TT phase flips the sign of both estimates. The stage-II δH and radial-momentum residuals (term-relative RMS, landed mask) converge with order ≥ 1.8 on 201/401/801 at axis 0.99. The log-slope of the stage-I radial-momentum residual against Ω_e on the ladder lies in [1.8, 2.2].
- **T4, known answers.** OscillationTub's complex l = 2 f-mode (N1, e_c 2e15, Ω = 0) against stage III started from the stage-I l = 2 root: Re within 5e-4, Im within 2 % relative. BU star (N1_K100, e_c 0.89164e15, tests/qnm/test_quasiradial_block.f90:38): F at axis 0.95, 0.85 and 0.775 against Font et al. 2002, Table IV (1.411, 1.350, 1.287 kHz), within their stated 2 %.
- **T5, branch numbers.** Re δω₁/|ω| and |δω₁|/gap for every band root on the ladder and at axis 0.80 (the section 2 branch).
- **T6, cost.** One timed `solution_properties` call at axis 0.80 and 401 under the owner's option; option A ≤ 60 s.

## 8. Staged plan, lanes and gates
- **L0, Wolfram** (Codex sol xhigh writes the scripts, the dispatcher runs them): W1-W3 and W10 before L1 lands; W4-W9 before L2 lands.
- **L1, stage I** (Codex sol high; in-place edits to the first eight rows of the section 5 table). Gates: T1, the W1 code assertion, stage-I N1-ladder and axis-0.80 roots with the radial-momentum residual report, stage-I wall. Sentinels: `test_quasiradial_block_rotating` and `test_m0_rotating_qnm` stay bitwise (their routes are untouched).
- **L2, stage II/III and flux** (Opus: new TT sector, angular-projection rows, flux). Gates: T2-T5, T1 (δω₁ = 0), and the cost of options A and B, measured once each at axis 0.80.
- **L3, production** (Codex sol high): `analysis_mod.f90:362-369` routes Omega_e > 0 to the Dirac body under the owner's option; output labels; CTests (N1 ladder pins, Ω = 0 five-field identity). Full label set at the merge wave.

## 9. Risks and falsifiers
- **R1, the (R_K, R_θ) pair.** Taking b_r by radial integration may leave poorly conditioned l ≥ 2 shift tails at axis 0.80. Falsifier: a T3 stage-I residual slope other than 2, or a block residual > 1e-10. Fallback: impose R_K on the l = 0 angular projection only and the radial momentum row on l ≥ 2 (the same recombination as N1).
- **R2, W5 fails or δH does not converge.** Gauge-violating l ≥ 2 waves would appear. Fallback: per-l tensor-harmonic TT potentials with explicit Dirac rows (this needs a curl-type axial row and is heavier).
- **R3, unresolved far-zone sources.** In stage II the elliptic fields are driven by outgoing TT sources that oscillate unresolved as s → 1. Falsifiers: T3 flux/feedback agreement and the T4 Im. Fallback: put the outgoing factor on all fields in stage II.
- **R4, Im precision floor at the smallest spin.** Expected Im/Re is 1e-10 to 1e-7, an order-of-magnitude estimate from Hartle-Thorne [A]. Falsifiers: the T1 exact zero and the T3 sign flip. The flux estimate is primary there.
- **R5, classification near avoided crossings** (Gram fraction 0.3-0.7): promote to the cluster step or report unresolved.

## Evidence
**Probe [M].** `scratch/gram_probe.f90` (disposable, not committed), linked against a Release `grass_ci_lib` built in `scratch/build` (28.6 s). Run under `/tmp/GRASS-suite.lock.d` with `/usr/bin/time -l`: 11.59 s wall, 83.8 MB peak RSS, zero swaps. Backgrounds were continued 1 → 0.998 → 0.995 → 0.99 → 0.80 without restoring the axis-1 state, giving Ω_e 0.07713, 0.12182, 0.17198 and 0.73830 (the recorded ladder is 0.07674, 0.12157, 0.17180; the gap was not investigated, and the Gram decision does not depend on it).

| Trial set (nt) | N1, axis 1 | N1, axis 0.80 | SLy_SRq, axis 1 |
|---|---:|---:|---:|
| (8,0) (9) | 1.79e3 | 1.80e4 | 6.07e2 |
| (8,1) (28) | 1.08e5 | 1.23e7 | 1.00e5 |
| (8,2) (47) | 2.59e7 | 9.23e8 | 2.18e7 |
| (8,3) (66) | 2.05e9 | 1.86e10 | 1.59e9 |
| (5,2) (32) | 1.93e6 | 1.09e7 | 1.59e6 |

**Benchmark [V].**
- Font et al., PRD 65, 084024 (2002), arXiv gr-qc/0110047, Table IV: coupled spacetime evolution of a sequence at fixed central rest-mass density ρ_c = 1.28e-3. F: 1.450 (axis 1), 1.411 (0.95), 1.350 (0.85), 1.329 (0.825), 1.287 (0.775) and 1.265 kHz (0.75). The nonrotating value is 1.450 against 1.442 kHz from linear theory, and the authors state F "agrees to within 2%". Read from the ar5iv text, not the journal PDF.
- Dimmelmeier, Stergioulas & Font, MNRAS 368, 1609 (2006), astro-ph/0511394, Table 5: CFC values for the same sequence (BU0 1.458 kHz, BU4 at axis 0.80 1.304 kHz), nominal FFT resolution 0.05 kHz. These are CFC, so they are not used as a bar.
- The current Lorenz CI pin at axis 0.95 is 1411.79 Hz (tests/reference/test_quasiradial_block_rotating.ref).

## Owner ruling on the root list (2026-11-21)
- Option B: all band roots are kept for rotating stars (est. 110-140 s at axis 0.80 / 401). The 60 s target stands:
  the implementation must reach it by optimisation (survey-driven selection that still returns every root, factor
  reuse, cheaper assembly), never by dropping roots. Option A is not adopted.

## Errata from the Wolfram lane's acceptance (2026-11-21, dispatcher)
- W2 holds only in the spherical, nonrotating limit (omega = 0 and gamma - rho = 2 alpha); with radial potentials alone
  R_theta keeps a term proportional to b^r cot(theta) d_r(gamma - rho - 2 alpha). The column statements at omega = 0 for
  arbitrary (r, theta) are kept as written.
- W9: for delta gamma^TT = Re[A e^{i omega (t - r*)}]/r the cycle-averaged flux is P_inf = (omega^2/64 pi) oint A^TT A-bar^TT
  dOmega (Isaacson), not omega^2/32 pi; T3's flux check uses the corrected factor.
- W5 has a candidate counterexample (flat-space h_r-theta wave with k_r = 0, omega = |k_theta| satisfying the imposed
  principal rows with delta H^r and the radial momentum nonzero); it is tested explicitly; a failure triggers the
  fallback of section 9.

## Superseded: section 3 and stage-II rows of sections 7-8 (2026-11-21, dispatcher)
- W5 failed with a realised counterexample (HANDOFF 2026-11-21): the section-3 stage II admits gauge-violating l >= 2
  waves. Stage II is replaced by `records/qnm/qnm_rotating_dirac_stage2_r2.md` (Codex astra design; TT potentials,
  explicit Dirac rows, both transverse momenta, auxiliary residual fields u and W, coupled vacuum matching), which
  also restates T1-T5. Stage I (sections 2, 4, 5 rows 1-8) and its identities W1-W3, W10 stand.
- Line 54 also errs independently of W5: the eigenvalue step and the frozen-pair step are not equal at the order of the
  step on quasi-radial roots (L2 acceptance, 2026-11-22; corrections at the end of the R2 record).
