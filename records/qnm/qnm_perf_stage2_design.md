# QNM performance, stage 2: design of the next reductions (no implementation)

2026-11-30. Brief `~/.celephais/briefs/brief_qnm_perf2_opus_20261130.md` with the dispatcher's rulings 1-5 of the same day. Read-only on dev `fffa709`; the owner's uncommitted edits were ignored. Nothing was built or run; the only shell work was `tar -xOf` and `awk` on tracked records.

Labels: [M] measured (record cited); [A] arithmetic on measured inputs or a stated assumption; [D] derived from code or by an identity; [C] read from code.

Paths: D = `src/qnm/quasiradial/displacement_qnm_mod.f90`, S = `src/qnm/qnm_mode_mod.f90`, P = `src/perturbation/perturbation_grid_mod.f90`, T = `src/qnm/qnm_tensor_grid_mod.f90`.

## 0. Result

- **Directions 1-3 are one route, targeted refinement.** A seeded pole pays two LUs (seed and root) instead of today's k + 1 = 3-5 plus one for TT. The iterates between them cost one or two single-column solves on the seed's factor, which is already retained, and TT at Re ω reuses the root's factor. Rows −5 … −26 % [A]; the ends of the bracket come from the unmeasured one-vector solve time t₁. It is accuracy-neutral by construction, because the root, rcond, residual and diagnostics still come from a fresh checked LU. Survey: TT only, −2 … −10 % [A].
- **Direction 4 splits in two.** (4a) is a parameter-free necessary condition: 14 rays represent the LMAX-10 background times the (8,3)/(10,3) trials exactly, against 16 today. That is −16 % on every row and survey [A], if it also holds for the fluid terms. (4b) is a spin-dependent rule worth −8 … −22 % of v4 [A], but it trades up to an owner bar β in Im.
- **Direction 5 is closed as a speed lever.** On v4 the 8-ray seeds beat any χ predictor at Δχ ≥ .05 [A]. For the survey it stays closed under fastest §5.6.
- **The decisive unknown is t₁** at 801×16, bracketed at [0.03, 0.27] s [A]. Falsifier F0 measures it in about 45 s.

## 1. Measured inputs (MPA1_SR, 801×16, v4 donors and seeds, one thread)

| Quantity | Value | Source |
|---|---|---|
| .55 F, (8,3), t = 66: value / + full slope / + rcond and residual / warm-up incl. projection | 1.941 / 2.757 / 3.635 / 2.362 s | [M] seeded_newton_deferral.md:16; evidence `rows/timing-550.log` |
| Landed rows .55 F / .025 F / .750 H1: evaluations; solve; row; peak | 4; 17.631; 30.630 s; 5.949 GiB / 3; 15.152; 27.899; 5.942 / 5; 22.183; 35.988; 6.372 | [M] same record :24-32 |
| Today's Newton-against-Muller spread \|ΔIm\| | 5.1e-14 / 7.9e-14 / 6.5e-15 | [A] from :34 × Im |
| .55 F: setup / 3 Newton evaluations / final evaluation + projection + classification / TT + output | 10.43 / 8.27 / 9.36 / 2.57 s | [A] timing job 21.124 s − its 4 calls; 17.631 − 3×2.757; remainder |
| of which root diagnostics and classification (outside this design) | ≈ 5.31 s = 17 % of the row | [A] 9.36 − 0.42 (projection) − 3.635 |
| LUs per row today: k Newton + 1 final + 1 TT | 5 / 4 / 6 | [C] D:1554-1572, D:1633-1635 |
| Factor planes; bytes touched by one one-column sweep | 2.95 GB; 2.62 GB | [M] qnm_workflow_audit.md:57,61 |
| One-vector solve at 401×8 | 0.0341 s (13.28 s / 390 estimator solves) | [A] from [M] p1_harmonic_preconditioner.md:77,81 |
| IL stale-factor corrections at relative offset 1e-4 / 1e-3 / 1e-2 / 5e-2 / 0.2 | 2 / 3 / 4 / 7 / 22 | [M] il_algorithm_research_2.md:77-80 |
| .55 F at 8 → 16 rays: row wall; peak | 15.163 → 37.898 s; 3.213 → 5.850 GiB | [M] audit:15; trial_ladder_high_spin.md:25; trial_grid_high_spin.md:22 |

**Brackets [A].**
- t₁ ∈ [0.03, 0.27] s. Upper end: the 401×8 rate scaled by bytes, 0.0341 × 2.62/0.369 GB, where 144 b² n_s B is the 401×8 factor. Lower end: 2.62 GB at an assumed 100 GB/s.
- t_E ≤ 0.012 s per column, from the slope increment 0.816 s / 66.
- t_fix ∈ [0.05, 0.3] s per targeted call. This is an assumption covering the 123 MB surface buffers (audit:121), the phased RHS and the projection at a new λ.

**Operation counts per evaluation [D]** (fastest_algorithm_design.md:41-42; b = 160, n_s = 800, N = 128,003):
- LU: 12.7 b³ n_s = 4.2e10.
- t-column solve: 7 b² t n_s = 9.5e9 (t = 66) and 1.15e10 (t = 80).
- One column: 1.4e8, bound by memory.
- Defect action: about 600 n_s n_μ = 7.7e6 per column (T:850-938).

## 2. Targeted refinement: directions 1, 2 and 3 as stages B, C and A

**(a) Mechanism.** A(λ)U = B(λ), S(λ) = D₀ + λ²G + C(λ)U (D:1171-1178), λ = iω. μ is the smallest eigenvalue of (S, G), with right and left vectors x and y (S:264-331).

**Stage A (direction 3), directional exact slope.**
- u = Ux combines columns already solved (as at D:1227). w = A⁻¹(B_λx − A_λu) is one column on the live factor, through the calls of D:1124-1129.
- Then S_λx = 2λGx + C_λu + Cw, and μ_ω = i yᴴS_λx/(yᴴGx), which is S:321-326 restricted to one direction.
- The adjoint form zᴴ(B_λx − A_λu), with z = A⁻ᴴCᴴy, would use the adjoint sweep P:1045-1072 at the same cost of one solve. The forward form is chosen because it calls only existing bodies.
- TT needs the same two directions: Ux at ω_r, and N_R = Re(xᴴ i S_λ x) (D:1633-1639).

**Stage B (direction 1), bordered Newton on (x, λ) with an exact one-column residual.**
- F(x,λ) = [S(λ)x; ℓᴴx − 1], with ℓ the peak unit vector (S:319). The residual r = D₀x + λ²Gx + C(λ)A(λ)⁻¹B(λ)x is one column, so an iterate needs no t-column solve and no QZ.
- **B2** takes the Jacobian from the seed's Hermite jet through the existing order-2 path (D:1132-1150, :1187-1192): J_T(λ) = [S_T(λ), S_T′(λ)x; ℓᴴ, 0], with S_T = S + ΔS′ + Δ²S″/2 (`polynomial_matrix_value`, S:2198, used as at S:1219-1221). Its first iterate is the Taylor-model root, found by `newton_qnm_root` on the t×t pencil. Its local rate is O(|λ−σ|³), because J_T − J = O(|λ−σ|³).
- **B1** is the chord: J₀ from S(σ) and the single column S′(σ)x₀, with rate O(|σ−λ*|) (residual inverse iteration, Neumaier 1985).
- Either λ-update is −value/slope, so the closure feeds `newton_qnm_root` unchanged (S:420-495, update :479), keeping its step history, stagnation and fallback. x is held as closure state, like `cached` (D:1527).

**Stage C (direction 2), the single column on the seed's factor.**
- The factor stays in `setup%factor` until the next assembly (P:54-62, :749-750, :796-829), and the derivative solves already use it this way (D:1128-1129).
- Solve A(λ′)v = b by v ← F₀⁻¹(b − Ev), with E = A(λ′) − A(σ).
- The coefficient-form vacuum is quadratic, the matter is λ-free, the centre-row slope is constant and the outer rows do not depend on λ [C] (fastest_algorithm_design.md:59-63; T:844-848). Therefore Ev = Δλ·A′(λ_mid)v **exactly**, with λ_mid = (σ+λ′)/2.
- That is one call of `subtract_metric_derivative` at order 1 and λ_mid (T:850-938; vacuum :900-909), with a surface closure that returns the exact quotient [C(λ′)−C(σ)]/Δλ. No new operator body is needed.
- Stop when the correction norm fails to halve; there is no absolute residual bar.

**Row algorithm.**
1. Seed: value plus directional slope on LU₁. If |μ/μ′| > √tol·|ω|, add the full S′ and S″ on the still-live LU₁ (B2); otherwise use B1.
2. Take targeted steps until the step is ≤ 1e-10. A non-finite column, a step outside the 1e-3 locality, or stagnation falls back to today's Newton from the current iterate.
3. Final evaluation unchanged (D:1569-1572) on LU₂, plus one fresh directional step. If |μ/μ′| > tol·|ω|, take one fresh Newton step.
4. TT at Re ω by stage C on LU₂, at offset |Im ω|/|ω|.

**Identities for the Codex Wolfram lane.**
- W1: the directional slope, and forward = adjoint.
- W2: the secant of a quadratic is its midpoint derivative, so with the closure difference quotient E is exact.
- W3: the defect-correction fixed point is (A(λ′)+δA)⁻¹b, which has a fresh LU's backward error; it contracts at ‖F₀⁻¹E‖.
- W4: the bordered Jacobian is nonsingular iff ℓᴴx* ≠ 0 and y*ᴴS′x* ≠ 0. The B2 rate is O(|λ−σ|³), the B1 rate O(|σ−λ*|), and the λ-update maps onto value/slope.
- W5: quadratic Newton with e_{k+1} = e_k² stops at tol 1e-10 after 2 evaluations if e₀ ≤ 1e-5, 3 if ≤ 3.2e-3, 4 if ≤ 5.6e-2.

**(b) Where the work is today.**
- A Newton evaluation is one assembly and LU, two t-column solve sets, t jets, two projections and one QZ (D:1099-1193, S:299): 4.2e10 + 2 × 9.5e9 at .55 F [D].
- The final evaluation adds rcond, residual and diagnostics. TT is another LU plus two t-column sets (D:1633-1635).
- After the change a row has 2 LUs and 2 t-column sets. Each step costs (1+n_c)(t₁+t_E) + t_fix. Seed S″ adds one t-column set, only when the seed is far off.

**(c) Expected gain [A].** n_c = 2 at offsets ≤ 1e-4 and 4 at 1e-2, from IL [M]. One H1 evaluation is taken as 2.86 s.

| Row | Replaced today | Targeted cost | TT: today → stale | Net per row |
|---|---|---|---|---|
| .55 F (seed off 3.6e-5) | 3 Newton evaluations, 8.27 s | B2 3.73-6.73 s; B1 2.88-8.25 s | 2.4-2.57 → 0.29-1.99 s | −1.7 … −6.8 s = −5 … −22 % |
| .025 F (seed off 3.6e-9) | 2 evaluations, 5.51 s | B1 2.16-3.38 s | 2.4 → 0.21-1.43 s | −2.8 … −5.5 s = −10 … −20 % |
| .750 H1 (seed off 1.1e-2) | 4 evaluations, 11.4 s | B2 4.35-8.06 s | 2.6 → 0.21-1.99 s | −3.7 … −9.4 s = −10 … −26 % |

- Both ends include the fresh check at the root, +0.04-0.3 s.
- B2 beats B1 once a step costs more than about 0.5 s, i.e. t₁ ≳ 0.13 s; F0 decides this as a pre-registered branch.
- All v4 rows ran with k ≥ 2 (Muller iterations, flags TSV), so the sequence should save about the same, −5 … −26 %.
- **Survey.** The contract keeps a true LU within 1e-6|ω| of each root (S:24, :1244-1248), so stages B and C cannot cut certification LUs. TT is 11.65 % of an 8-ray survey [M] (audit:13). Running each TT on its root's live certification factor saves 17-89 % of a TT, i.e. −2 … −10 % of the survey. Stage A alone gives about −5.8 % (audit finding 2).
- **Memory.** No factor is added; it is already retained (P:54-62). Seed S″ adds 0.27 GB of jets, a 0.135 GB solution set and a 0.123 GB surface order, transiently, so peak ≤ 6.9 GiB. Targeted vectors are 2.05 MB each.

**(d) Risk to pole Im and roots.**
- The root's numbers stay fresh, and the added fresh step keeps the returned root within one fresh Newton step of today's.
- The Im bar is 1e-13 absolute. At .025 F today's spread is 7.9e-14 on a pole Im limited by the floor (−8.0e-9 against TT 6.7e-10), so that row is reported, not barred, as in the landed record (:35).
- Branch risk at .75 H1 (seed 1.1 % off, overlap 0.878): identity is checked as today (nodes, overlap), and locality or stagnation falls back.
- Survey training and certification are unchanged, so completeness is untouched.

**(e) Standing verdicts and changed facts.**
- **fastest §5.2.** It used the nearest sample's factor with 2.6/5.2 GB retained. Here the factor is this row's own seed factor, already held (+0 GB); offsets are 1e-9 to 1e-2 against 0.05-0.2; corrections are one column, not two-sided; iterates are not certified.
- **qnm_cert_projection.md:3-6** (owner dropped reuse; every attempt fell back). Those fallbacks met an absolute 1e-13 bar below a fresh solve's own 5.5e-13 [M] (il_algorithm_research_2.md:81), with stalls at 4.1e-13 to 1.4e-12 (qnm_cert_projection.md:88-89). Here the stop is by stagnation, and nothing stale is certified.
- **il_algorithm_research_2 §7** ("≤ 1 factorization per root, ranked last"). Newton has since landed with 1-3 intermediate LUs per row plus the TT LU, and a correction now costs 1/t of the old t-column one.
- **Stage C on t columns** is §5.2 and §5.6 ("Krylov with nt RHS"). No changed fact: **closed**.
- **Stage B alone** (a fresh LU per step) loses Newton's quadratic rate and still pays one LU per step, so it needs at least as many LUs [D]: **closed**.
- **Stage A alone**: HANDOFF:116's ceiling of 0.82 s per step stands. It gives 0.24-0.73 s per evaluation, −2 … −9 % per row [A].
- **F2 Woodbury, P1 harmonic preconditioning, mixed precision, deflation and fits** are not used. The preconditioner is the exact LU at a nearby frequency.

**(f) Shared infrastructure.**
- `newton_qnm_root` serves IL too (`potential_qnm_mod.f90:2229`). IL takes 3-4 LUs per root [M] (il_algorithm_research_2.md:14-21), which would become 2 [A].
- IL's defect needs only a difference-quotient closure for its rational matter, through the same `subtract_metric_derivative`.
- Stored-factor solves use `solve_block_system` with skip_rcond and skip_residual (P:796). The Taylor model uses `polynomial_matrix_value` + `smallest_qnm_eigenvalue(value_domega)` (S:1219-1221). TT is displacement-only (D:1619).
- New: one defect-correction procedure (nearest body: the stored-factor path of `solve_block_system`; the unlanded `refine_block_system` stays dead), a targeted mode of `evaluate_displacement_qnm`, and closure state.

**(g) Falsifiers for the sol lane** (serial, suite lock, one thread).
- **F0, the shared first step.** Once, on one instrumented .55 F row (v4 donor and seed, (8,3), landed Newton), with scratch timers only.
  - It times assembly windows, `factor_block_banded`, `apply_block_inverse` on t columns and on one column (5 forward and 5 adjoint repeats), `subtract_metric_derivative` on one column, t_fix at a new λ, root diagnostics, and TT.
  - Budget: about 45 s, ≤ 6.5 GiB.
  - Decision: t₁ < 0.13 s → B1; 0.13-0.32 s → B2. Above 0.32 s, close stage C for Newton steps and keep TT only if 6t₁ + t_fix < 2.4 s.
- **F1, the stage C and A kernels, same donor.**
  - From the seed factor, count corrections to stagnation at relative offsets 1e-9, 3.6e-5, 7e-5, 1e-3 and 1e-2. Compare S(λ′)x₀ with a fresh LU at each offset (5 fresh evaluations), and the directional slope with the full slope.
  - Bars: S gap ≤ 1e-12 relative, against a fresh-to-fresh rounding scatter of 1.4-2.1e-14 [M] (plane_lu_landing.md:22); n_c ≤ 3 at ≤ 1e-4, with 1e-3 and 1e-2 reported only; slope gap ≤ 1e-12.
  - Budget: about 60 s, ≤ 6.5 GiB. A failure closes stage C over that offset range.
- **F2, end to end.** The three landed rows, baseline and candidate on one build: 6 jobs, about 3.5 min, ≤ 7 GiB.
  - Bars: |ΔRe|/Re ≤ 1e-12; |ΔIm| ≤ 1e-13 (.025 reported only); status, equatorial and ray nodes and overlap equal to printed digits; rcond within 1e-10 relative; |ΔTT|/TT ≤ 1e-10; 2 LUs per row with fallbacks charged; lower wall on all three rows.
  - Refusal paths: .75 H1, .55 F with its seed ×(1+1e-2), and a forced non-finite column must each reach the same root or fall back with byte-identical results.

## 3. Direction 4: angular resolution from the trial space and the background

**(a) Mechanism [D].**
- The rays are the n_μ upper-half nodes of a 2n_μ-point Gauss-Legendre rule (P:533-535), with per-field collocation on the axis powers (T:440). This is exact for even Legendre content ℓ ≤ 2n_μ − 2, and the weak quadrature is exact to degree 4n_μ − 1.
- The background enters through Green potentials with ℓ = 2n, n ≤ LMAX = 10 (`src/theory/green_evaluation_mod.f90:414`; qnm_f_spin_mpa1_v4.tsv:3). m = 0 trials have ℓ ≤ 2k_max (`src/perturbation/trial_functions_mod.f90:19-23`).
- Gaunt products reach ℓ_bg + 2k_max. Alias-free representation needs n_μ ≥ ℓ_bg,eff/2 + k_max + 1, and the quadrature needs 4k_max + ℓ_bg + ℓ_resp ≤ 4n_μ − 1.
- **(4a)** ℓ_bg,eff = 20 at every spin gives n_μ* = 14 for (8,3) and (10,3), and 13 for the survey's (12,2).
- **(4b)** ℓ_bg,eff(τ) is the largest ℓ with c_ℓ/c₀ > τ, where τ = β|Im ω|/(|ω|κ_pole) from first-order pole perturbation.
- The condition is necessary, not sufficient. Fluid fields are EOS functions of the potentials, and each ray's surface cut has unbounded angular content. The 8-ray mechanism is unattributed (HANDOFF:475-476).
- Identities: W6 (representability, Gaunt degree, quadrature exactness 4n_μ − 1) and W7 (δω = −yᴴδS x/(yᴴS_ω x)).

**(b) Where the work is.** `qnm_n_mu` = 16 (`src/para_panel.f90:66`) is shared with IL (`potential_qnm_mod.f90:208`) and the survey (D:137-142). With b = 10 n_μ, LU ∝ b³ and the factor ∝ b².

**(c) Gain [A].** Row wall scales as (n_μ/16)^1.32, from the measured 8/16 ratio of 0.400.
- (4a): −16 % on every row and survey.
- (4b): 8 rays on rows where 8 → 16 rays changed |ΔIm|/|Im| by ≤ β and the pole Im is resolved (d ≤ 5 % at 16 rays) [A from flags TSV]. At β = 1 %: 9 F rows (χ .083-.45, maximum 1.74e-3) and 5 H1 rows (χ .15, .2, .3, .35, .4), −330 s = −13.0 % of v4. At β = 0.2 %: −8.4 %. Adding the 10 rows limited by the floor, where Re moves ≤ 8.3e-10: −22.3 %.
- Low-spin surveys at 8 rays cost about 0.4 of 16 rays.
- Memory: 3.2 GiB at 8 rays [M]. At 20 rays about 8.2 GiB for F and 9.4 GiB for H1 [A], so the H1 20-ray row is not run.

**(d) Risk.** It trades up to β in Im. Fewer rays can change the root set: P1 lost 3 roots from 1e-10 jet changes [M] (p1_harmonic_preconditioner.md:62-69). 16 rays has no reference of its own: F d is still > 5 % at χ ≥ .725.

**(e) Verdicts.** This is the owner's open item (HANDOFF:480-481). MDIV ≥ 41 is the equilibrium floor and stays separate. The structural_floors angular split concerns decoupling, not ray count. "No truncation for speed" makes root-set equality a pass condition.

**(f) Shared.** IL trials have ℓ = m + 2k (`trial_functions_mod.f90:16-17`), so the rule shifts by ⌈m/2⌉. τ needs κ_pole from the neighbouring row.

**(g) Falsifiers.**
- **G1:** .55 F at 14 and 20 rays, and .75 H1 at 14 rays; about 2 min, ≤ 8.5 GiB.
  - Bars: |Im(14) − Im(16)| ≤ β|Im(16)|, with β proposed at 1 %; |ΔRe|/Re ≤ 1e-6; equal nodes; overlap ≥ .9.
  - |Im(20) − Im(16)| is reported. If it exceeds β, 16 rays is under-resolved, and that goes to the owner.
- **G0 (only if 4b is wanted):** potential Legendre spectra on the 31 v4 donors, with no QNM solve; about 1 min, < 1 GiB. Pass if the τ from W7 predicts n_μ* ≤ 8 on the 14 rows where 8 rays passed, and > 8 at F .50/.55 and H1 .45/.50.
- **G2:** one production survey at χ .30, (12,2), at the rule's n_μ against 16; ≤ 6 min, ≤ 6 GiB. Matched/lost/extra must be 0/0/0.

## 4. Direction 5: spin continuation

- **Predictor [A from the v4 TSV].** Quadratic extrapolation in χ from the three previous rows misses Re by 2.9-3.6e-6 at Δχ ≈ .017; by 4.7e-5 to 4.0e-4 (F) and 1.5-7.9e-4 (H1) at Δχ = .05; and by 6e-2 to 0.9 at the branch exchanges F .725-.80.
- **Effect on v4.** The v4 seeds (8-ray roots) miss by ≤ 1.7e-7 (F) and ≤ 6.4e-7 (H1) for χ ≤ .45, so by W5 the predictor costs one **extra** evaluation there. It saves 1-2 evaluations only on F .692-.712, where the predictor misses by 1.2e-6 to 1.3e-3 and the seeds by 1.4-2.7e-2. The net on v4 is a loss, and after §2 an extra evaluation costs only 0.17-1.15 s.
- **Eigenvectors.** x does not transfer across donors, because each donor has its own Gram/SVD basis (audit:77). Identity through avoided crossings already rests on the driver's overlap tests (v4 adjacent and branch overlap), and the predictor jumps exactly at the exchanges.
- **Verdict: closed** for seeded sequences and for the survey, since "continuation alone" cannot account for a new mode (fastest §5.6; trial_grid_high_spin.md:19). Reopen for a sequence with no lower-resolution seeds and Δχ ≤ .02 (predictor ≤ 1e-5). No `src` change; no falsifier is needed, since the arithmetic uses archived values.

## 5. Verdict per owner direction

1. **Mode-targeted matrix-free refinement** becomes stage B in §2 (B2 or B1, chosen by F0). Standalone with a fresh LU per step: closed.
2. **Cross-frequency LU reuse** becomes stage C in §2: 1-2 columns at offsets ≤ 1e-2. The t-column form stays closed.
3. **Adjoint exact slope** becomes stage A. The forward directional form costs the same single solve. Alone it gives −2 … −9 %; §2 needs it at the seed, the root check and TT.
4. **Adaptive angular resolution**: 4a is a 14-ray test (G1); 4b is a spin-dependent rule that needs an owner β (G0, G2).
5. **Spin continuation**: closed as a speed lever on v4 and for the survey; the reopening condition is in §4.

## 6. Ranking (all [A]; gains overlap, and §2 and direction 4 multiply)

| Rank | Proposal | v4 rows | Survey | Risk to Im and roots | Architectural effect | Cost to falsify |
|---|---|---|---|---|---|---|
| 1 | §2 targeted refinement, TT on the stale factor | −5 … −26 % per row | −2 … −10 % | none by construction; branch risk falls back | 1 new procedure + targeted mode; existing iteration, defect and solve bodies | F0-F2 about 6 min, ≤ 7 GiB |
| 2 | 4a: 14 rays | −16 % | −16 % | Im within β must be shown; 16 rays may be under-resolved | a default value | G1 about 2 min, ≤ 8.5 GiB |
| 3 | 4b: spin-dependent rays | −8 … −22 % | about −60 % at low spin | trades up to β | rule + τ, β | G0 + G2 about 7 min |
| 4 | Stage A alone | −2 … −9 % | about −5.8 % | none | slope interface | inside F1 |
| — | Direction 5; stage B alone; stage C on t columns | ≤ 0 | closed | — | — | none |

## 7. Attack on the top two, and answers

**§2, attack.**
1. At t₁ ≈ 0.27 s (an effective 10.8 GB/s at 401×8), the Newton part gains about nothing.
2. Every m = 0 stale-factor reuse fell back, and the owner dropped it.
3. At .75 H1 the Taylor step may jump the avoided crossing.
4. Hidden state and a new procedure go against "one solver route".
5. .025 has no Im margin.

**§2, answer.**
1. F0 measures t₁ first, against pre-registered thresholds, and TT has its own break-even at t₁ < 0.35 s.
2. Those fallbacks came from a bar below the fresh floor, and nothing stale is certified here.
3. The fresh final evaluation, nodes, overlap and locality decide, and the fallback is today's route. F2 includes .75 H1 and a perturbed seed.
4. The iteration stays `newton_qnm_root`; only its closure changes.
5. .025 is reported, not barred, as the landed record did.

**4a, attack.**
1. Representability covers only the metric coefficients. The fluid terms and the surface cut, the likely 8-ray culprit, are not polynomial, so 14 rays can fail as 8 did.
2. 16 rays has no reference.
3. A new default re-pins shared IL tests.
4. Reduced grids can lose roots.

**4a, answer.**
1. G1 at the hardest F row settles this in about 2 min. If it fails, 4a closes and 4b becomes doubtful.
2. The 20-ray F row (8.2 GiB) tests the reference.
3. IL pins move only if 4a lands.
4. G2 requires root-set equality.

## 8. Owner decisions

1. Fund F0 → F1 → F2. Approve the new names (a defect-correction procedure beside `solve_block_system`; targeted optional arguments of `evaluate_displacement_qnm`; closure state in `solve_displacement_qnm`), the derived constants (stagnation ratio ½, S″ switch at √tol), and fallback to today's Newton.
2. Survey TT: move the readout into the shared survey's accept path (S:1314) so it runs on the live certification factor, or keep it fresh and take only stage A's −5.8 %.
3. The bar β, proposed at 1 % of |Im| against 16 rays on rows with resolved pole Im, and whether rows limited by the floor may use fewer rays.
4. Fund G1 (≤ 8.5 GiB) beside F0. Fund G0 and G2 only if 4b is wanted.
5. Direction 5: no change; record the reopening condition.
6. Outside the five directions: the root's diagnostics and classification take about 5.31 s, 17 % of the .55 F row [A]. That is now the largest block not addressed here (audit finding 3).

**Not determined:** t₁, t_fix and the LU/solve split at 801×16 (F0); the chord and Taylor rates on the real pencil (F1-F2); the background multipole spectrum by spin (G0); whether 16 rays is converged (G1). W1-W7 are unrun. Functions added: none.

**Reuse search:** `rg` over `src` for `newton_qnm_root`, `subtract_metric_derivative`, `solve_block_system`, `polynomial_matrix_value`, `bordered|chord|inverse iteration`, `tt_width` and `qnm_n_mu`. No bordered or chord body exists; the nearest bodies are in §2f.
