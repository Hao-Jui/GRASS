# Background curvature in the perturbation metric rows at the stellar surface

_2026-11-26 · base e1b2807 · brief `brief_surface_metric_rows_opus_20261126.md`, rulings 1-7 of the acceptance.
[D] derived (Wolfram where beyond a paragraph), [M] measured, [C] conjectured. Part A was written before any code.
Builds on T6, F3 and P2 of `surface_rows_design.md` (not re-derived) and on `../core/green_jets.md`._

## Part A. First principles

**A1 Where the background second derivatives enter.** [D]
- The second jets `potentials(:,4:6)` (rr, rθ, θθ of γ, ρ, α, ω) reach every row only through `point%ddg`
  (`stationary_metric_mod.f90:145-181`). Production forms them at the nodes with the rows' own seven-point `Dr`,
  `Drr` (`perturbation_grid_mod.f90:539-544`) and interpolates them to the fitted and product points (`:126, 372`).
- QNM metric rows (displacement, IL, Dirac all assemble `qnm_node_block`): δR carries δg⁻¹·∂∂g
  (`stationary_metric_mod.f90:521-524`) and ∇_(aC_b) carries the same term through `connection_change_gradient`
  (`qnm_metric_rows_mod.f90:55-69`). Both multiply the value of h. In `qnm_node_block` h has a value only for the unit
  value jet t = 1 (`outgoing_phase` is the identity in its first row, `qnm_tensor_grid_mod.f90:153-159, 215-219`). So
  the second background derivatives sit in one object: the value-jet vacuum block C = block(:,:,1), the row
  coefficient of the undifferentiated unknown. Covariantly the rows are −½□h_ab + R_d(a h_b)^d − R_adbc h^dc, and the
  ∂∂g are in the curvature terms and in the ∂Γ part of □.
- Other consumers: the neutral and tide basis products (`stationary_metric_mod.f90:266-341`, also value
  coefficients), the neutral velocity gradient (`:83-89`), `potential_variation_metric` (IL,
  `axisymmetric_fluid_rows_mod.f90:146-172`), `pure_gauge_metric` (`qnm_metric_rows_mod.f90:115`, root
  classification), Dirac (`dirac_qnm_mod.f90:824-825`). The m = 0 displacement fluid rows use first jets only.
- Sphere, `sphere_curvature_coefficient.wls` (5 sections PASS): ν'' and α'' enter the reduced rows linearly and only
  through H_tt, H_tr, H_rr, K (1). The field equations give ν'' = 4πe^{2α}(e+2p) + first-jet terms and
  α'' = −4πe^{2α}e + first-jet terms (2-4). Every second background derivative is therefore affine in (e, p), with
  coefficients from the first jets, which are C^{q+1}: **C = C_reg + e K_vac + p K'_vac, C_reg ∈ C^{q+1}.** The
  curvature kink is a matter term. Per unit e, K_vac in rows (tt, tr, rr, θθ) is
  (−4πe^{2ν−2α}H_rr, −4πH_tr, −4πe^{2α−2ν}H_tt − 8πK, −4πr²H_rr). The matter block's own kink is
  (2πe^{−2α}(e^{2ν}H_rr + 2e^{2α}H_tt + 2e^{2ν}K), 4πH_tr, −2π(H_rr − 2K), 2πr²H_rr). The sum vanishes only in tr. The
  two kinks are of the same size and do not cancel pointwise, so each must go through the same functional.
- Smoothness class: e, e+p ∝ d^q and p ∝ d^{q+1}, with q = 1/(Γ_tail−1) ≥ 1 (Γ_tail > 2 is refused,
  `toolkit_mod.f90:957`). For MPA1_SR q = 1.25, so C is C¹ with C' ∝ d^{0.25}: a kink, not a jump. A jump needs q = 0
  (finite surface density, outside the admitted class). The exterior side is C^∞; the tail join and the EOS knots
  inside the support are weaker breaks with their own offsets.
- Rotating star: each potential solves an equation with a flat principal part, Δφ = S_φ(e, p, φ, ∂φ). Across the
  surface curve s*(μ), only the normal-normal second derivative takes the source kink: D²φ = (C^{q+1}) +
  n nᵀ S_φ,kink/|n|², with n ∥ ∇H. Along ray j the radial jets kink at s*(μ_j), and the θ jets carry n_s n_θ and n_θ²
  parts of the same kink. Elimination by the field equations fixes only the Laplacian; the rest needs n.

**A2 The discrete identity and the defect.** [D] unless marked
- (I) Peano (`surface_rows_design.md` F1; `kink_defect_phase.wls` (1)): D7ss[φ]_i = Σ_{d=−2}^{2} m₂(d)⟨φ_ss⟩_{i+d}
  for every φ with absolutely continuous φ_s, where ⟨f⟩_k = h⁻¹∫hat_k f. The nodal supply's second s-jets **are** the
  five-hat moments of the exact ones. The r-jets add −2(1−s)³/r_e²·D7s, whose kernel is one class smoother.
- (II) Let Z^C_i = Σ m₂⟨C χ/χ_i⟩_{i+d} and F^C_i = Σ m₂⟨C (x−s_i) χ/χ_i⟩_{i+d}, the zeroth and first moments the
  matter already gets (`surface_moment_rows`, `perturbation_grid_mod.f90:397-466`). Nodal supply:
  C^FD_i = Z^C_i + O(h^{q+1}) (a commutator with the first-jet coefficients, plus first-jet differences). Exact supply:
  C^ex_i − Z^C_i = c₀h^q K_i(θ) + O(h^{q+1}), with K_i(θ) = d_i^q − Σ m₂⟨d^q⟩_{i+d} (T6 per row).
- (III) Per-row defect on the support rows: δ_i = (C^supply_i − Z^C_i)u_i − F^C_i ∂_r u_i. First-order pole shift
  δω = −yᴴδS x/(yᴴS'x), δS the change of the eliminated pencil S = D + C A⁻¹B under that row change. The S2
  prediction of Im(exact) − Im(nodal) is δω_ex − δω_FD, both against the P2 rows. δω_FD contains the O(h^{q+1}) rows
  and the point-supply change (L4 of green_jets).
- Constraint channel [C]: in the reduced system the gauge vector obeys □C_b + R_b^a C_a = (Euler defect) + δΓ ×
  (background residual in the rows' sense). A support-row defect acts as a residual localised on about seven rows, so
  it appears as constraint violation and in the tr+rr work. Δ(tr+rr)/ΔIm is reported, not derived.
- Offset (`kink_defect_phase.wls`, 3 sections PASS): Σ_i K_i(θ) = ζ(−q, θ) (Hurwitz), as an Euler-Maclaurin defect,
  since Σ_i Σ_d m₂⟨f⟩_{i+d} = ∫f. Per row, θ = 1 (surface on a node): the surface row −0.064, inward neighbours
  +0.0121 and −0.0015, outward +0.0061, −0.0015; sum −0.0489. At θ = ½ the first dry node gives +0.0252 and the last
  wet node +0.0073; sum +0.0283.
- S1 prediction: on the sphere s* = 0.5 exactly, so odd SDIV puts the surface on a node (θ = 1) and SDIV = 802 at
  mid-cell. The exact-supply excess should change by 2^{−q} − 1 = **−0.580** and the nodal supply should not move.
  This holds asymptotically for one kink; the tail is about 4 cells thick at 801 and the join has its own offset.

**A3 Treatments.** [D] statements, [C] effects
- (a) P2, chosen for S4. On each ray's support rows lo..hi (the matter's `surface_first..surface_last`,
  `perturbation_grid_mod.f90:301-311`), C(s_i) in the value jet is replaced by Z^C_i, and F^C_i·dr/ds goes into the
  d_r jet. This uses the matter's channel of `surface_moment_rows` minus the nodal block, as `displacement_surface_matter`
  does. Kernel, rows, carrier ratio and cells are the matter's. The cells are lo−3..hi+2, dry parts included, since C
  does not vanish outside the star. The rule must be exact for polynomials and d^q × polynomials on the wet part: in
  scratch, Gauss in t with x = s* − (s*−a)t⁴, plain Gauss on the dry part. In production it would be one more kind of
  `eos_cell_products` plus a dry part.
  - Valid for any supply. With the nodal supply it changes O(h^{q+1}) rows only. Formal class h^{q+2} (T2, T3 remain).
  - Cost: per λ, one `qnm_node_block(max_jet = 1)` per hat point (about 2 × 18 cells × n_g per ray), or the coefficient
    form at three λ.
- (b) Elimination by the field equations. On the sphere this is exact: move e K_vac + p K'_vac into the matter
  block (the kind-2 and p weights exist) and sample C_reg ∈ C^{q+1} at the node. It agrees with (a) to O(h^{q+2}).
  Rotating, it needs n per point for the non-Laplacian parts. Not tested, because (a) needs no decomposition.
- (c) A background that satisfies the discrete equations of the stencil: that is the nodal supply (identity I, P0
  of `surface_rows_design.md`). An exact supply satisfies the continuum equations pointwise, which is not what
  hat-moment rows need. It is admissible only through (a) or (b).
- Reach of (a): displacement m = 0 (both assembly paths); IL (`potential_qnm_mod.f90` surface rows, all m); neutral
  m ≥ 2 and static tide (`stationary_f_mode_mod.f90` surface rows, value coefficient from `stationary_response`);
  Dirac carries its own ∂∂g (`dirac_qnm_mod.f90:824`) and needs the same moments. The unknowns, band and partition do
  not change.
- Rotating star and general rays: the hats are radial and per ray. Each ray has its own support, s*(μ_j) and cut
  offset θ_j, and the moments follow it with no node-dependent switch. Rays whose surfaces cross different nodes get
  different K_i(θ_j), all removed. The receiver rays are Gauss nodes, so no ray lies on the axis or the equator. Like
  the matter, the angular jets of the unknowns and the angular kink of C (n_s n_θ, n_θ² parts) stay collocated, which
  (a) does not treat (the Gibbs class of the LMAX/MDIV projection).
- The +16.6 areal-gauge lapse product and the +15.9 interior tr (`im_remainder.md`) [C]: neither is a support-row
  coefficient. The lapse product is weak-return background first jets at the fitted points and s*, and the interior
  tr is a volume EOS residual. (a) does not change them by construction. The exact supply at the points changes the
  lapse terms; the budget on the S4 state measures that.
