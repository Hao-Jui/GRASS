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
    **[M] 2026-11-26, refuted for the nodal supply:** there the hat points carry interpolated FD jets, not the true C,
    so P2 smooths twice (+26.2, Part B). P2 needs a pointwise supply. For the nodal supply, identity I already gives
    the moments.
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

## Part B. Decisive tests

**Label: MECHANISM-ONLY.** S2 passes: the per-row defect predicts the change of Im from nodal to exact jets to
6e-6. With P2 the rows accept exact jets at parity: exact rows with P2 against nodal FD rows differ by +0.32e-9 at a
fixed point supply. S4 with exact jets everywhere ends at Im −77.05, so |Im| is above the nodal 43.36 and outside the
10 % of PARITY. That remainder is not a row term. It is the exact supply at the fitted points, product points and s*:
−120.73 against interpolated nodal points, which shows as interior tr constraint work. No treatment of it was tested,
because it is outside the rows this brief covers.

Scratch harness in `build-test/surface_rows`, archived as `surface_metric_rows_evidence.tar.zst`. It uses the
archived green_jets prototype (supply switch `green_background`), the strict-spin adapter, the regenerated
im_remainder work instrument and the P2 hook. MPA1_SR, central density 8.6622797e14, cell rule, receiver SDIV × 8,
strict 1e-12 stop, trials (8,3) unless stated. Im is in 1e-9 code units. Supplies: nodal (production), exact
(evaluator at nodes, fitted points, s* and product points), gb4 (evaluator at the points, nodal FD jets at the nodes).

| case | supply, rows | SDIV | Re | Im | reduced residual | pole wall s | peak RSS GB |
|---|---|---|---|---|---|---|---|
| S0 | nodal | 801 | 2.4385115728418 | +43.358 | 1.8e-16 | 26.5 | 2.26 |
| S0 | exact, pointwise rows | 801 | 2.4385097288635 | +1958.544 | 7.8e-16 | 26.9 | 2.42 |
| S1 | nodal | 802 | 2.4385114505641 | +52.323 | 4.5e-16 | 27.3 | 2.36 |
| S1 | exact, pointwise rows | 802 | 2.4385131499117 | −1237.703 | 3.5e-16 | 25.7 | 2.19 |
| S4 | exact, P2 | 801 | 2.4385119511341 | −77.054 | 5.0e-16 | 27.6 (setup 0.91) | 2.19 |
| S4 | nodal, P2 | 801 | 2.4385115457620 | +69.536 | 4.5e-16 | 28.9 | 2.18 |
| control | gb4, nodal FD rows | 801 | 2.4385119512834 | −77.373 | 8.7e-16 | 25.3 | 2.14 |
| S3 | exact, mirrored P2 (2C^ex − P2) | 801 | 2.4385075066116 | +3994.122 | 2.3e-16 | 29.1 | 2.78 |

- S0 [M]: the production value is reproduced (+43.3579 against +43.358), and so is the evaluator on the landed form
  (+1958.544, as green_jets' P2a with the strong lapse term).
- S1 [M]: with the surface at mid-cell (802) the exact-supply excess (exact − nodal) changes sign, +1915.19 → −1290.03.
  The ratio is −0.674 against the predicted −0.580, 16 % off (asymptotic single-kink prediction, report-only). The
  nodal pole moved +8.97, so it is not offset-invariant, through the other classes.
- S2 [M] (first order about the S4 pole ω0 = 2.4385119511 − 77.054e-9 i, −yᴴ(S_t − S_0)x/(yᴴS'x)):

| target operator | predicted dIm | measured (polished) dIm |
|---|---|---|
| exact, pointwise rows | +2035.610 | +2035.598 |
| nodal (production) | +120.411 | +120.412 |
| **exact − nodal** (the bar) | **+1915.199** | **+1915.186** (6e-6 relative) |
| nodal, P2 | +146.590 | +146.590 |
| gb4: exact points, nodal FD node rows | −0.318 | −0.318 |
| gb5: exact node jets, nodal points | +2156.338 | — |
| P2 with 12 (16) Gauss nodes per panel | −0.084 (+0.068) | — |

- The per-row identity (`PEANO_ROW`, ray 1, rows 389-404, surface on node 401) is the seven-point second difference
  of the node values against the five-hat moment of the exact second s-jet, over max |φ_ss|. It is ≤ 2e-10 on every
  row except offsets −7..−3. Those rows straddle the tail join, which the scratch hat rule does not split, and there
  the gap is 1.2e-7 with 8 nodes and 3.0e-8 with 16 (quadrature, not the identity). Not to rounding at the join
  rows: a harness limit.
- The exact supply's per-row defect, (jet − moment)/scale, is largest at the surface row: ρ −4.6e-3, α +5.5e-3,
  γ 7e-6. γ has no e-kink because ν''_e + α''_e = 0. In absolute size α/ρ = −0.500 = −4π/8π, as
  `sphere_curvature_coefficient.wls` gives. Relative to the surface row, rows −1, +1, −2, +2 measure −0.190, −0.095,
  +0.022, +0.024, against −0.189, −0.095, +0.023, +0.024 from `kink_defect_phase.wls`.
- The tr+rr change (exact − nodal), reported unbarred, is +1582.63, 0.826 of ΔIm. Gauge +348.75 (0.182) and areal
  lapse product −16.84 make up the rest. In the exact state the constraint work lies mostly outside the surface band
  (rest of the star: tr −1324.2, rr +2853.9; band: −45.4, +119.4). This fits the constraint-channel reading of A2,
  which stays [C].
- S3 [M]: the mirrored operator moves the pole by +4071.177 from S4, against +4071.219 predicted (2 × 2035.610).
  Re moves by −4.4445e-6, against −4.4445e-6 predicted.
- S4 [M]: P2 removes the 2035 excess. Re differs from nodal by +3.78e-7 (1.6e-7 relative; bar 1e-6). P2 over the nodal
  supply makes the nodal route worse by +26.18 (A3(a), refuted for that supply). The 8 → 12 → 16 node checks show the
  pole converged to 0.1e-9.

**Work budget on the S4 state (owner addition, report-only; `im_remainder.md` terms).** [M] The instrument
reproduces the archived CELL budget on the nodal state to the printed digits.

| state | Im | tr with compression (rest / surface 8h) | rr | gauge test | areal lapse product | weak sum |
|---|---|---|---|---|---|---|
| nodal | +43.358 | +22.550 (+25.479 / −2.929) | −1.494 | +5.678 | +16.579 | +43.343 |
| S4: exact, P2 | −77.054 | −78.818 (−68.740 / −10.078) | +15.744 | −13.721 | −0.264 | −77.028 |
| gb4: exact points, FD rows | −77.373 | −79.345 (−69.258 / −10.087) | +16.012 | −13.779 | −0.264 | −77.346 |
| exact, pointwise rows | +1958.544 | −1369.597 (−1324.205 / −45.392) | +2973.279 | +354.433 | −0.264 | +1957.881 |

- With exact jets accepted by the rows, the evaluator supply removes the +16.6 areal lapse product (+16.579 →
  −0.264). The interior tr term goes from +25.48 to −68.74. It is set by the point supply (gb4 equals S4 to 0.5), not
  by P2. Not investigated (report-only).

**S5, report-only, once each.** [M]

| case | nodal | S4 (exact, P2) |
|---|---|---|
| H1 (10,0), sphere | −9.682 (archived, same form) | −7.727, Re 5.6306749162 |
| χ = 0.10 F (5,3), strict spin | +143.569 (reproduces archived) | +30.693, Re 2.4314017222 |
| χ = 0.10 F (8,3), strict spin | +210.315, Re 2.4313285665 | +94.845, Re 2.4313289586 |

The physical width at χ = 0.10 is unknown, so these are not error statements.

## Proposed production design and migration

- **Statement.** The metric rows on the matter's support take the five-hat moment of the true value-jet coefficient,
  the same functional as the matter. The nodal FD jets are that moment (identity I; gb4 against S4: 0.32e-9), so
  production is already consistent and nothing changes for green_rule = nodal.
- A pointwise supply (the evaluator) must enter the rows through P2. It must not be combined with P2 over
  interpolated nodal jets (+26.2).
- **Not proposed for landing now**: no gain on the nodal route, and with the evaluator supply |Im| is 77.05 against
  43.36, because of the point supply. No patch file (label MECHANISM-ONLY).
- **Callers, if the point supply is resolved first**, each beside its matter channel:
  - displacement: `displacement_qnm_mod.f90:1027` (per λ) and `:1033` (coefficient form, per λ);
  - IL: `potential_qnm_mod.f90:1021, 1905`;
  - Dirac: `dirac_qnm_mod.f90:544`, plus its own ∂∂g at `:824-825`;
  - neutral m ≥ 2 and tide: `stationary_f_mode_mod.f90:913`, products at `:167, 549`.
- **Migration order, if wanted:**
  1. A unit kind of the product set with dry cells, as an extension of `eos_cell_products` (`toolkit_mod.f90:996`) and
     `surface_product_points`. Its test row is the per-row identity with the join split.
  2. The vacuum channel in `displacement_surface_matter` (a second matter channel, not a new body), then IL, Dirac,
     neutral.
  3. Evaluator nodes (green_jets migration step 3).
- Deleted: nothing now.

## Functions added (scratch only), search and nearest body

| function | search | nearest existing body; why it cannot serve |
|---|---|---|
| `prepare_curvature_points` | `rg -n 'subroutine (fitted_panel_rule\|surface_product_quadrature\|eos_cell_products\|surface_product_points)' src` | `eos_cell_products` (`toolkit_mod.f90:996`), `surface_product_points` (`perturbation_grid_mod.f90:345`): EOS kinds on the wet part only, no unit kind, no dry cells |
| `displacement_curvature_moments` | `rg -n 'call surface_moment_rows' src` | `displacement_surface_matter` (`displacement_qnm_mod.f90:566`): same body; its point matter is λ-free stress per unit e+p, here the λ-dependent `qnm_node_block(max_jet=1)` |
| driver `measure_rows`: `prepare_state`, `predict_targets`, `sample`, `diagnose_real_work` | `tar -tf` of the green_jets and im_remainder archives | archived `measure_green.f90` (`rotating_budget`, `mix_shift`, `sample_budget_pencil`) and `measure-final.f90` (`diagnose_real_work`), adapted |
| `peano_identity` | `rg -n 'SURFACE_KERNEL\|five-hat' src tests` | `test_qnm_surface_moments` checks the kernel on model data, not on the solved background |

Wolfram (`wolfram/surface_metric_rows/`, `wolfram_run.sh -m 4`, about 2 s each, ≤ 220 MB, all sections PASS):
`sphere_curvature_coefficient.wls` (5) and `kink_defect_phase.wls` (3); F3 of `egal_surface_rows.wl` is reused, not
rerun. Resources: 18 jobs, single thread, at most 2 at once, peak RSS 2.78 GB, longest 47.8 s, zero swapouts. TSV
`surface_metric_rows.tsv`, regenerated byte for byte by the archived `make-tsv.sh`. Evidence
`surface_metric_rows_evidence.tar.zst` (md5 `surface_metric_rows_evidence.md5`) holds the scratch source diff, the
driver, the P2 include, the regenerated work instrument, namelists and raw logs.

Not checked: a crust EOS; the survey (coefficient-form) path; IL, Dirac, neutral and tide with P2; the cause of
S1's +9 nodal shift; the interior tr change under exact points; the physical rotating width.
