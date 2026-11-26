# Background values and analytic jets from the one Green representation

_2026-11-26 · base 5178af0 (src identical to 47b8a02 and bd992e58) · brief `brief_green_jets_opus_20261126.md`.
[D] derived (Wolfram where beyond a paragraph), [M] measured, [C] conjectured. Part A was written before any code._

## Part A. First principles

**A1 The representation.** [D]
- What is kept: for route ρ (1), γ (2), ω (3), ψ (4) and multipole n, the prefix P and suffix Q of D_n at every node
  and the projection weights w_n(ray). Per ray it also keeps the nodal non-matter source as T/r² ("reduced") and T
  ("bounded"), the matter prefactors A, B (over r²), and the cell cubics of the unclamped first integral with their
  roots (`green_evaluation_mod.f90:22-34`, `spin_integration_mod.f90:601-643`, `cell_green_mod.f90:42-49`).
- What it defines on cell c, with r = s/(1-s), at every r:

  D_n(r) = (r_c/r)^p P_c + ∫_{r_c}^{r} (r'/r)^p S̃_n r'dr' + (r/r_{c+1})^q Q_{c+1} + ∫_{r}^{r_{c+1}} (r/r')^q S̃_n r'dr',
  S̃_n(r) = Σ_ray w_n [cubic_c(T/r²) or cubic_c(T)/r²] + Σ_wet rays w_n [A_c (e+p) + B_c p](H_min + cubic_c(H_raw)),

  with (p, q) = (2n+1, 2n), (2n, 2n-2), (2n+1, 2n-2), (2n, 2n) (`cell_green_mod.f90:212-225`). The first bracket is
  cubic_c(T/r²) on rays whose fluid run holds the cell, cubic_c(T)/r² beyond it.
- The fields: from G_route = Σ_n D_n B_n(μ) through γ e^{γ/2} = G_γ, ρ = -G_ρ e^{-γ/2}, ω = G_ω e^{ρ-γ/2}/r_e and
  α = γ(s,1) - (γ+ρ)/2 + ψ ((γ-ρ)/2 on a sphere) (`:253-310`). At the nodes this is P + Q, the solved fields to
  ≤ 1.05e-12.
- Smoothness: S̃_n is C⁰ (cubics interpolate their nodes; reduced = bounded/r² there), with O(h³) slope jumps at
  nodes. Inside a cell it is smooth except at each ray's H_raw root (e+p ∝ d^κ, κ = 1/(Γ_tail-1) = 1.25), the tail
  join, EOS knots and phase transitions (refused, `displacement_qnm_mod.f90:126`). So D_n ∈ C², C^{2+κ} at the
  surfaces; in vacuum C^∞ inside cells and C² across nodes, up to SMAX.
- Centre: D_n'' is finite at r → 0 iff S̃_n(0) = 0 on the q = 2 rows, else ∝ log r (W1 (6, 7)). Angle: the bases
  are even polynomials in μ of degree ≤ 2 LMAX (W3 (1, 5)), so G is C^∞ in θ and regular on axis and equator. [C] The
  angular limit is the fidelity of the LMAX = 10, MDIV ≥ 41 projection, not differentiability.

**A2 Derivatives.** [D] (W1, W2 and W3; every section PASS.)
- r: D' = (-pI + qO)/r. The source terms cancel (W1 (1)); this is today's `d_ds`.
- rr: D'' = [p(p+1)I + q(q-1)O]/r² - (p+q) S̃_n(r) (W1 (2)), the kernel differentiated twice.
  - The ODE r²D'' + (1+p-q) r D' - pq D = -(p+q) r² S̃ (W1 (3)) gives the same function only with the rule's own S̃.
  - With matter or non-matter sources recomputed from the evaluated fields it differs by (p+q)ΔS̃: [C] O(h⁴) in the
    bulk, larger near the surface (P1 measures it). By ruling 3, D'' uses the rule's own S̃.
- Variables: d/ds = D_r/(1-s)², d²/ds² = D_rr/(1-s)⁴ + 2D_r/(1-s)³; then to R = r_e s/(1-s) as in
  `radial_derivative_matrices` (W1 (4, 5)).
- θ, θθ, rθ: B_θ = -sinθ B', B_θθ = sin²θ B'' - cosθ B' (W3 (4)).
  - B', B'' come from the three-term recurrences of P_l, U_k, T_k (W3 (3)); the bases are P_2n, U_{2n-2}/(2n-1),
    P'_{2n-1}/(2n(2n-1)) and -(T_2n - 1)/(πn), with the coded axis values 1, 1/2, 0 (W3 (1, 2)).
  - No 1/sinθ limit is ever taken.
- Fields: γ_a = G_a/φ₁, γ_ab = (G_ab - φ₂ γ_a γ_b)/φ₁, with φ₁ = e^{γ/2}(1+γ/2) and φ₂ = e^{γ/2}(1+γ/4). ρ, ω and α
  follow by the product rule (W2).
- α is not first order in the code. Since 2026-11-22 it is the ψ Poisson route plus the elementary-flatness axis trace
  (`alpha_psi.md:3-12`), so its jets are of the same class as the others. Its θ equation is not imposed, so the rθ
  and rr-θθ components hold only to truncation.
- d/ds of the evaluated field is the evaluated d/ds for the continuous representation. Numerically it holds to the
  kernel-moment tolerance (1e-14) and the partial-piece matter rule (`green_evaluation_audit.md:61`); P0 measures it.

**Identities the perturbation solvers rely on.**
- (i) Lapse integration by parts (`im_mechanism.md:67-75`), with (JN)' = qJN:
  Q_h{JN[T̄f' + (T̄'+qT̄)f]} = Q_h{(JN T̄ f)'} + Q_h{JN T̄ f [q - (ln JN)']}.
  - With values and jets from one function, J' and ν' are exact [D]. (ln N)' = (1+1/c_s²)(ln h)' holds to the EOS
    table's consistency (+0.527 of the record).
  - What is left: the panel quadrature of an exact derivative, the unknowns' flux jumps at stencil switches, and that
    EOS term.
- (ii) Hydrostatic balance ∂_A H = ∂_A ln u^t at fixed Ω (H = ln h). This holds identically for evaluated values and
  their jets [D], and ∂p = (e+p)∂H to the EOS consistency. The draft wrote -∂_A ln u^t; the P1 check caught the sign.
- (iii) Field equations: exact per multipole with the rule's source. With sources recomputed from the evaluated fields
  they hold only to truncation [D]: nodal-source cubics, the LMAX/MDIV projection, C^{2+κ} at the surface.

**A3 Matter.** [D]
- H(s,μ) = H_c + ½[(γ+ρ)_c - (γ+ρ) - ln(1-v²)] at the evaluated values (`green_matter_mod.f90:70`). H - H_min has a
  simple root s_*(μ).
- On the tail: p ∝ d^{κ+1}, e+p ∝ d^κ, c_s² ∝ d. ∇p = (e+p)∇ln u^t holds to the EOS consistency.
- Two matter fields coexist. The rule's matter (EOS at the cell cubic of the nodal first integral) enters only D''.
  The consistent matter (EOS at the first integral of the evaluated fields) is what the solvers use.

**A4 What a perturbation solver needs.** [D] Values and six jets wherever the background is read: the nodes
i = 2..n_s-1 (metric rows `qnm_tensor_grid_mod.f90:512-522`, fluid nodes `displacement_qnm_mod.f90:234-247`), the
fitted points and s_* (`:255-292`), the product points (`perturbation_grid_mod.f90:345-385`) and the root s_*
(`:147-176`). Variant (b) adds the product rule's enthalpy model (`:284-324`, a PCHIP of nodal H).

The unknowns stay interpolated: `interp_stencil` takes values and derivatives from one polynomial. The native form
differentiates the test, not f. So with exact background pairs the derivative-of-interpolant issue survives only as
the unknowns' flux jumps. No consumer needs s = 0 jets.

**A5 Cost.** [D]
- Radial work is per distinct s (on a sphere the nodes plus one ray's points; rotating, × n_μ = 8): partial-cell
  kernel moments plus wet-ray matter pieces, 42-61 µs at 401. rr adds a dot product per form and one EOS call per wet
  ray; angular work is O(LMAX) per (s, μ). No new state; the build is per setup and independent of frequency. A
  Hermite interpolant from the evaluator's value and slope is costed only (P4).

**A6 Limits and risks.**
- Angular truncation [C]: measured in P1.
- Centre: no s = 0 jets [D]. Near the centre rr needs S̃_n(0) = 0 on the q = 2 rows; [C] this holds to rounding.
- rr terms [D] are each O(|D|/r²), with no cancellation beyond D'' ≪ D/r² itself.
- Lambert map valid for G_γ > -2/e; scalar-tensor has no cell route (status 1); differential rotation needs dΩ/dx,
  which is not provided, and the solver refuses it (`:124`). On a sphere the θ jets are identically zero.

## Part B. Prototype and tests

**Label: NO-GAIN.** The jets are exact (P0) and at least as accurate as today's nodal jets in every channel; at the
solution's own error floor they are marginally (≤ 3.1 %) worse in places (P1). The P2 pole on the evaluator background
with the native weak form is +1958.5e-9, against +114.5 native. The term that dominates is the metric constraint work,
set by the exact node jets on the seven nodes around the surface. Scratch only (build-test/green_jets, archived
im_mechanism harness, base 5178af0); "native" means the form before dev landed the consistent lapse term (6d588e2).
Sphere runs: MPA1_SR, central density 8.6622797e14, cell 801 = QNM 801 x 8, strict 1e-12 stop.

**P0 known answer.** [M]
- Evaluator at all 801 x 41 nodes against the solved fields: 1.5e-13 (sphere) and 7.5e-13 (axis 0.8) of each
  field's maximum. The jets' value channel equals `fields` bit for bit.
- test_green_rule (ctest, suite lock) on HEAD and on the scratch tree: 20 passed, 0 failed on each, with every printed
  number identical (node gap 2.23e-12).
- Basis μ-derivatives against Richardson differences: 7.9e-7 and 1.8e-7, the differencing error at degree 20 (the
  recurrences are exact by W3). No consumer read the NaN jets at s = 0 in any run.
- Panel identities (composite 8 x 16 Gauss per cell; defect over field scale x h, or x Δθ):

| identity | sphere: interior / surface in, out / exterior | axis 0.8: same classes |
|---|---|---|
| ∫f_s ds = Δf | 1.3e-13 / 9.0e-14, 6.8e-14 / 6.4e-14 | 3.8e-13 / 2.1e-13, 6.5e-13 / 7.1e-13 |
| ∫f_ss ds = Δf_s | 9.7e-12 / 1.4e-10, 9.9e-14 / 8.7e-14 | 1.4e-9 / 1.0e-8, 7.3e-8 / 4.1e-8 |
| ∫f_θ, ∫f_θθ, ∫f_sθ dθ = Δ | — | 1.2e-13, 2.8e-15, 2.8e-14 (all classes) |

The f_ss row is bounded by the check's own Gauss rule on the C^κ kinks of the integrand at each ray's matter root,
which the angular projection spreads through the oblate band.

**P1 jets, sphere, against TOV (W4 reference).** [M] Max error over the class maximum of the TOV channel, evaluator /
nodal, at nodes; off-node:

| class | γ r | γ rr | ρ rr | α rr |
|---|---|---|---|---|
| interior | 2.6e-8 / 2.6e-8; same | 7.5e-8 / 9.7e-8; 7.1e-8 / 9.2e-8 | 5.9e-8 / 7.1e-8; 5.9e-8 / 6.9e-8 | 8.0e-8 / 1.3e-7; 7.4e-8 / 1.1e-7 |
| inside 8h of s_* | 2.4e-8 / 3.8e-6; 2.4e-8 / 5.5e-6 | 4.9e-8 / 2.3e-3; 2.1e-7 / 1.5e-3 | 5.4e-8 / 4.3e-6; 6.3e-8 / 1.1e-5 | 4.8e-8 / 2.6e-3; 2.5e-7 / 1.7e-3 |
| outside 8h | 2.4e-8 / 7.7e-7; 2.4e-8 / 7.9e-6 | 2.4e-8 / 2.1e-4; 2.4e-8 / 2.4e-3 | 5.0e-8 / 1.7e-6; 5.0e-8 / 1.2e-5 | 2.1e-8 / 2.4e-4; 2.1e-8 / 2.7e-3 |
| exterior | 2.4e-8 / 2.4e-8; same | 2.4e-8 / 2.6e-8; 2.4e-8 / 2.5e-8 | 5.0e-8 / 5.0e-8; same | 2.1e-8 / 2.3e-8; 2.1e-8 / 2.1e-8 |

- Every evaluator channel sits at the value error, 2.5e-8, which is the solution's own TOV gap (ΔM/M = 2.5e-8).
- At that floor the evaluator is within +3.1 % of nodal, a marginal result. The worst case is ρ r at the
  outside-surface nodes, 4.95e-8 against 4.80e-8.
- The rule's matter against the consistent matter (ruling 3): |ΔH| is 1.2e-9 in the interior and 8.7e-9 at the
  surface; Δ(e+p)/max is 1.3e-8 and 8.4e-8.

**P1 residuals.** [M] Einstein R_ab - 8π[(e+p)u_a u_b + (e-p)g_ab/2] (`linearized_ricci` background_only), frame
components over 8π(e+p)_max; the first integral is dH/dr - ∂_r ln u^t from central differences of the values;
evaluator / nodal:

| case, class | Einstein, nodes | Einstein, off-node | first integral, off-node |
|---|---|---|---|
| sphere interior; surface ±8h | 5.6e-10 / 3.1e-8; 3.6e-9 / 4.2e-4 | 7.5e-9 / 2.8e-8; 4.8e-8 / 4.4e-4 | 2.9e-10 / 1.9e-7; 6.6e-10 / 1.9e-4 |
| axis 0.8 core; far exterior | 1.1e-7 / 8.0e-6; 2.1e-7 / 1.7e-6 | 1.5e-7 / 7.4e-6; 2.2e-7 / 1.8e-6 | 4.8e-10 / 9.0e-8; — |
| axis 0.8 oblate band ±8h | 4.9e-3 / 5.0e-3 | 5.0e-3 / 5.2e-3 | 1.5e-10 / 2.5e-4 |

- The θ first integral (evaluator only) is 3.4e-9.
- The band residual is the same for both paths. It sits in tt just outside each ray's surface. [C] It is the
  LMAX = 10 truncation of the matter's angular kink: the representation's angular limit, not a differentiation error.

**P2 and P3: the pole, sphere, trials (8,3), Im x 1e9.** [M] Budget columns come from the archived instrument
(real_work, panel split) on the radial normaliser.

| background supply (sites) | Re | Im | lapse IBP | tr | rr | gauge |
|---|---|---|---|---|---|---|
| R0 nodal (B3 replay; archived +114.493) | 2.4385114993 | +114.49 | -61.80 | +28.35 | -15.33 | +19.44 |
| P2a evaluator everywhere, native form | 2.4385097200 | +1958.49 | +1.14 | -1353.6 | +2939.2 | +352.3 |
| P2a with the strong lapse term | 2.4385097289 | +1958.54 | | | | |
| P2b = P2a + evaluated first integral in the product rule | 2.4385096635 | +2019.01 | | | | |
| P3 wrong pairing: values evaluator, jets interpolated nodal | 2.4385114630 | +130.58 | | | | |
| L4 evaluator at fitted points, product points and s_*; nodal node jets | 2.4385119424 | -77.42 | +1.14 | -78.31 | +16.16 | -11.68 |
| L5 evaluator at the nodes; nodal interpolation at the points | 2.4385092768 | +2150.41 | | | | |
| L6 = P2a with nodal jets on the 7 nodes around each surface | 2.4385118394 | +11.37 | +1.14 | -140.5 | +150.2 | +4.19 |
| L8 = L6 + evaluated first integral in the product rule | 2.4385117830 | +71.89 | | | | |

- The evaluator removes the lapse integration-by-parts defect by construction: -61.80 → +1.14 (panel geometry term 0
  to 8e-19; jumps -8.41 → +0.43; EOS +0.57 and rule +0.15 unchanged). -I[X,ℓ_A] goes from +80.64 to -2.70.
- The metric constraint work then dominates: tr + rr is +13.0 nodal, +1585.6 P2a, -62.2 L4 and +9.7 L6. The
  independent sums match the instrument's real-axis contraction within 0.3e-9 and the complex pole within 3 %.
- The strong lapse term adds nothing on the evaluator background, as identity (i) predicts. P3 restores the defect
  (+130.6, against L4's -77.4 at the same sites). L4, L5 and L6 localise the P2a excess to exact node jets inside
  the 7-node surface band.
- [C] Mechanism: the metric rows there take matter through the corrected surface moments (five hats = Peano kernel of
  the seven-point second difference, `perturbation_grid_mod.f90:26-36`). Finite-difference node jets satisfy the same
  Peano identity; pointwise exact jets do not. Falsifier, not run: exact band jets with the hat-smeared background
  curvature on the support rows should return L6.
- [C] The sphere's s_* lies on node 401 (offset 1.9e-14), while at χ = 0.10 the same switch moves Im by only -42
  (rotating budget below). The size of the sphere excess may need a surface on a node. Falsifier, not run: SDIV = 802.

**P4 (report only).** [M]
- Setup: nodal 0.35 s, evaluator 0.48 s (nodes alone 0.029 s); peak RSS 1.57-2.43 GB, varying with no trend by supply.
  The Hermite option was not built: direct evaluation is neither too slow (+0.13 s on a 25 s pole) nor too large.
- P2b took 18.1 s because `eos_cell_products` calls the evaluator at every model evaluation. It also needed a scratch
  re-entrancy fix: the root-search context there (`toolkit_mod.f90:1026-1032`) is module state, and the evaluator's
  matter pieces re-enter it.
- H1 (10,0) sphere, Im x 1e9: nodal -19.96 (archived C1-801); P2a -179.18 (Re 5.6306749929); L4 -9.40 (Re
  5.6306748911). The archived strong-lapse nodal value is -9.68.

**Rotating budget (owner scope 2026-11-26; replaces P4's rotating row).** [M]
MPA1_SR at 2 M☉ baryon mass (strict-spin adapter, 1e-12 stop), cell 801 = QNM 801 x 8, F (8,3), native form. The
quantity is the first-order pole shift when the nodal supply is replaced by the evaluator's, dω = -yᴴΔS x/(yᴴS'x),
with ΔS a central difference (amplitude 1e-2) under field x channel x region masks (switch 7). Units: dRe / dIm in
1e-9 code units; channel v includes H (the first integral at the points) and the s_* geometry.

| | χ = 0.10 (axis 0.9911) | χ = 0.50 (axis 0.8033) |
|---|---|---|
| nodal pole ω0 | 2.4313284842 + 281.15i | 2.3179008677 + 106953.8i |
| whole, first order; polished evaluator pole - ω0 (ratio) | +303.69/-42.42; +303.68/-42.40 (0.99994) | +13043.2/-3656.4; +13086.0/-3699.9 (1.0039) |
| Σ parts - whole | -0.063 / +0.019 | -0.074 / +0.080 |
| γ; ρ; α; ω (frame dragging) | +0.16/-0.29; +409.5/-108.6; -11.6/+12.4; -3.35/+1.87 | -186.7/+29.7; +17610/-7379; +137.4/-8.2; -2113/+913 |
| H; s_* geometry | -54.6/+24.9; -36.5/+27.3 | +1404/+216; -3809/+2572 |
| channel v; r; rr | -90.9/+52.3; +546.1/-236.8; -151.6/+142.1 | -1969/+2547; +4728/-2409; -369.9/+214.7 |
| channel θ; rθ; θθ | -0.019/+0.023; +0.018/-0.005; +0.004/-0.002 | +10680/-4019; -2.09/+2.41; -24.7/+7.8 |
| surface ±8h; axis ray; equator ray; rest | +288.8/-34.3; +0.08/-0.06; +0.23/-0.04; +14.5/-8.0 | +6644/+219; +83.9/-27.6; +453.9/-371.2; +5861/-3476 |
| largest part; its \|dIm\|/\|Im ω0\| | ρ r surface +545.3/-236.2; 0.84 | ρ θ surface +16795/-6334; 0.059 |

- The first-order whole agrees with the polished pole within 0.01 % (χ = 0.10) and 0.4 % (χ = 0.50); bar 10 %.
- The closure misses its 1e-12 bar: |Σ - whole| is 6.3e-11 and 8.0e-11 (2e-4 and 6e-6 of the whole). Not investigated.
- χ = 0.10: the ρ radial jets in the surface band dominate. Frame dragging is 1.9e-9 in Im (0.7 % of Im ω0); all
  angular channels together are 0.03e-9.
- χ = 0.50: θ dominates; ρ θ at the surface alone is 5.9 % of Im ω0, and frame dragging is +913e-9 (0.85 %). Today's
  θ jets are a quadratic regrid of 41 rays onto 8 Gauss rays followed by 8-node differentiation.
- The two jobs ran 1130 s and 1143 s, peak RSS 2.47 and 2.44 GB, zero swapouts.

## Proposed production design

- **Interface.** In-place extensions, no new module; names need the owner's approval: `green_evaluate(..., jets)`
  (`green_evaluation_mod.f90:203`; jets(k, field, 1:6) = value, ∂s, ∂θ, ∂ss, ∂sθ, ∂θθ),
  `green_radial_modes(..., curvatures)` (`:81`), `reconstruction_basis_at(..., *_d)` (`spin_workspace_mod.f90:153`),
  plus one adapter, `green_point_potentials`, in field_jets' convention.
- **Sites (HEAD lines) and callers.**
  - Fitted points and s_* (`perturbation_grid_mod.f90:126,170`): `displacement_qnm_mod.f90:255`,
    `potential_qnm_mod.f90:684`, `axisymmetric_neutral_mod.f90:160`, `stationary_f_mode_mod.f90:165`.
  - Product points (`:372`): `displacement_qnm_mod.f90:431`, `potential_qnm_mod.f90:750`, `stationary_f_mode_mod.f90:295`.
  - Nodes (`:534-545`): `qnm_tensor_grid_mod.f90:44`, `axisymmetric_neutral_mod.f90:158`,
    `stationary_f_mode_mod.f90:126,524`.
- **Supported.** The jets extension, with test_green_rule rows for the node and panel identities: the one shared
  evaluator, for every caller in the audit.
- **Not an Im remedy.** L4 (points and s_* only) is general and removes the lapse defect, but it gives |Im| 77.4 on
  the sphere F, against 43.4 for the consistent-lapse form (pre-landing, CELL background).
- **Not proposed.**
  - Exact node jets: they fail in the surface band, and L6 is a surface special case the constraints exclude.
  - The evaluated first integral in the product rule: +60 in both P2b and L8.
- **Migration order.** (1) jets plus tests. (2) The L4 sites, which delete the 24-channel interp and the interp root in
  the cell route, if wanted for consistency. (3) Nodes, only after the metric rows take the background curvature on
  the support rows through the matter's hat moments (the P2 falsifier).
- **Cost.** +0.13 s per setup.

## Functions added (scratch), search and nearest body

| function | search | nearest existing body; why it cannot serve |
|---|---|---|
| `reconstruction_basis_at` + μ-derivatives | `rg -n -i 'legendre.*deriv\|dlegendre\|chebyshev_u'` | `spectral_hub_mod.f90:36`, `grid_mod.f90:70` divide by 1-μ² (0/0 on the axis, which is in the domain); no U_k or P''' |
| `green_radial_modes` + curvatures (`rule_source_at`, `radial_curvatures`) | `rg -n 'cell_sources\|matter_piece_moments'` | its own partial sums; `cell_sources` (`spin_integration_mod.f90:605`) gives nodal, not point, sources |
| `green_evaluate` + jets (`point_jets`, `jet_product`, `jet_exp`) | `rg -n 'interp_dual\|type(dual)'` | `point_fields` (`:256`) and ad_mod duals are first order only |
| `green_point_potentials` (adapter) | `rg -n 'field_jets\|regrid_fields'` | `prepare_stationary_grid:534-545`: nodes only, then interpolation |
| scratch-only | — | switch modes 1-8 with `mix_point`, `mix_region_of`, `mix_node_potentials`, `green_surface_model`, `evaluated_enthalpy`, `green_rule_enthalpy` and the `eos_cell_products` re-entrancy fix; probe `tov_reference` (copy of archived `tov_map.f90` plus W4) and residuals reusing `linearized_ricci`, `circular_velocity`, `prepare_point_geometry`; `rotating_budget` adapted from archived `diagnose_real_work`/`sample_pencil` |

Wolfram (`wolfram/green_jets/`, `wolfram_run.sh -m 4`, 2-4 s, ≤ 209 MB), all sections PASS: green_second_derivative
(7), field_map_jets (5; the v1 log, failing only on a ProductLog simplification, is kept), angular_basis_jets (5),
tov_isotropic_jets (3). Evidence `green_jets_evidence.tar.zst` (md5 `green_jets_evidence.md5`): harness, scratch
diffs, namelists, raw logs; `make-green-tsv.sh` writes `green_jets.tsv`.
