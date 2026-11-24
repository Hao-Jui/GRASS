# IL surface package: design (D0)

2026-11-21. Base `2187a79` (worktree `GRASS.wt/il_surface`). Brief `brief_il_surface_package_opus_20261121.md`, rulings
of the acceptance round included. Single domain, MDIV 41, Fortran 2003. Notation: ray j, uniform s nodes s_i (spacing
h), surface s*, cut cell c (s_c < s* <= s_c+1), depth δ(s) = log-enthalpy above the floor (Hermite profile of the moment
body), hat moment <g>_i = h^-1 ∫ g hat_i ds, q = 1/(Γ_tail - 1), d = s* - s.

## Terms and coverage (code at base)

| Term | Assembly | Package |
|---|---|---|
| T1 density metric RHS | `perturbation_grid_mod.f90:127-288` (moments), `potential_qnm_mod.f90:523,539-557` (node tensor x trial), phase `/chi(s_i)` `:733-734,1360-1369` | corrected moment of the phased product |
| T2 pressure/velocity RHS | `potential_qnm_mod.f90:976-982`, hard mask `:522`; `:724-734`, form `:1149-1176,1342-1357` | corrected moment of the phased product |
| T3 metric-jet stress | `potential_qnm_mod.f90:968-975`; band `qnm_tensor_grid_mod.f90:412,422-427`; form `:1155,1172,1341-1346,1526-1533` | corrected moment, Taylor onto jets 1-5 |
| T4 direct metric jets | `qnm_mode_mod.f90:2427` -> `field_jets` 7-point `Dr`; `interp_stencil` `toolkit_mod.f90:288`, applied `potential_qnm_mod.f90:1474-1485` / `:805` | (c) one-sided jets |
| T5 rows straddling s* | `qnm_tensor_grid_mod.f90:403-433`, reach 3 | moment identities of R; (b) registered |

## Corrected moments R

Π f is the 9-point interpolant of nodal values (`interp`, `toolkit_mod.f90:213`: window [n-5, n+3] about the nearest
node n, breakpoints at half-integers). Kernel W(δ) = ∫_{-1}^{1} (1-|y|) l_δ(y) dy, δ = -6..4 (l_δ = cardinal of node δ).
On the support S_j = [i_lo, c+6], i_lo = max(2, min(i_J, c) - 7), i_J = last node above the tail join (δ(s_i) >= k_1;
i_J = c when the join is in the cut cell or the tail is thinner than one cell):

    R_i[f] = f_i + <f>_i - Σ_δ W(δ) f_{i+δ},        R_i[f] = f_i outside S_j,

f_i nodal (zero at vacuum nodes, hard mask). Properties (W4): (P1) Σ_δ W(δ) δ^m equals the hat moment of y^m for
m <= 8, so R_i = f_i + O(h^9 f^(9)) where f is smooth on the window: collocation, no hat smoothing, no transition error at
the support edges (the O(h^2) sources of item 2 of the acceptance round). (P2) For any finitely supported nodal data,
Σ_i R_i (s_i - a)^m h = ∫ f (s-a)^m ds for m = 0, 1 (translation invariance plus linear reproduction of the hats): the
zeroth and first moments of the RHS are exact, including the Γ-tail singularity, the join kink and unresolved layers.
[P, unverified] With R on T1-T3 the Navot-type errors of the FD rows on the singular u are balanced by those of R
through O(h^(q+1)); the s* rows then contribute O(h^(q+2)). Falsifier: N1 spherical Im error after (a)+(c) still O(h^2)
with a constant >= 0.3x the base one. D1: N1 Im still converges at order 2.1-2.2 with 0.18x the base constant, so the
falsifier did not trigger, but no row-level measurement attributes the remaining O(h^2).

## Shared body option (`surface_density_moments`, `surface_power_moments`)

Optional `products` (type `surface_product_set`): support range per ray, kernel W, and for every support cell i (cells
i_lo-1 .. c) and part p (1 = above the join, 2 = Γ tail) six product nodes ξ_n (Gauss-Legendre on the wet part [a, b])
with weights ω(n, e, κ): endpoint e (1 -> node i, 2 -> node i+1), scalar κ (1: the body's response, 2: e+p) such that

    <w_κ G>_i = Σ_{cells i-1,i} Σ_p Σ_n ω(n, e, κ) G(ξ_n)        exact for G of degree <= 5 on each part.

Part 1: ω = h^-1 Σ_knot panels Σ_g (b_g - a_g) gw_g w_κ(x_g) hat_e(x_g) L_n(x_g), the existing knot panels (brent cuts,
4-point Gauss, `:210-223,256-273`) run on every support cell. Part 2: w_κ = P_κ(x) d^(Q_κ-1), Q_1 = q, Q_2 = q+1, P_κ
interpolated at the nodes:

    ω(n,e,κ) = h^-1 (b-a) d_a^(Q-1) P_κ(ξ_n) Σ_k c_nk (h0_e μ_k + h1_e μ_{k+1}),  μ_k = ∫_0^1 t^k (1 - f t)^(Q-1) dt,

d_a = s* - a, f = (b-a)/d_a, c_nk monomial coefficients of the Lagrange basis on the unit Gauss nodes, hat_e = h0_e +
h1_e t as in `surface_power_moments`. P_1 = `tail_prefactor` (`:275-287`); P_2 = J_H e^(δ-k_1) (expm1 δ /(d expm1 k_1))^q
by the same function with an optional enthalpy-density form (J_H = e+p at the join). μ_k for k <= 7: optional output of
`surface_power_moments`, the same two routes with the series for f < 0.5 and the primitives otherwise (the three
internal moments keep f < 0.25). The default path of both routines is unchanged (bitwise for displacement, neutral and
static tide).

## IL adapter (`potential_qnm_mod.f90`)

- T1: f_i = 8π H[stress(δe = w_1)](s_i) V(s_i) (nodal response, replaces the blended moment); G_d(ξ) = 8π H[stress(δe=1)]
  V(ξ), κ = 1. H = helicity components, V = trial value at ξ (analytic, `make_trial_functions`).
- T2: f_i = node sources (`potential_node_sources`, V loop); G_pv(ξ) = the same closure at ξ with e = 1 - ρ̂, p = ρ̂,
  ρ̂ = p/(e+p)(ξ), density response 0 (the V stress is linear in e+p: `stationary_metric_mod.f90:469-471`), κ = 2.
- Phase: rows hold R_i[S/chi] chi(s_i). Products and the Π-subtraction carry chi(s_i)/chi(x) = (1-s_i)/(1-x)
  exp(λ_φ (φ(x) - φ(s_i))) evaluated exactly per λ (λ_φ the phase lambda); dλ and dλ² analytic.
- T3: zeroth Z_t = <w_2 G_M>_i - Σ W M_{i+δ}, first F_t = <w_2 G_M (x - s_i)>_i - Σ W(δ) δh M_{i+δ}, t = 1..3; node
  block jets: t += Z_t, plus jet 2 += F_1 r', jet 4 += F_2 r', jet 5 += F_3 r', r' = r_e/(1-s_i)^2. G_M = matter block at ξ
  with e = 1 - ρ̂, p = ρ̂; no phase factor (the block at x is already divided by chi(x)). Band pattern and reach unchanged.
- Support vacuum nodes (c+1 .. c+6) receive rows. Pointwise route: G at ξ from `potential_node_sources` per λ. Form
  route: product points carry poles and residues exactly like grid nodes (`grid_node` logic, same 1e-12 gap check); per λ
  the partial-fraction sums with dλ, dλ² feed the same combination. `potential_node_sources` takes (r, μ, trial jets).

## (c) one-sided jets at Gauss nodes

The stencils were removed on 2026-11-24 because their node-mask dependence caused the remaining IL pole jump after
surface-row unification (MPA1 401, m = 2, at 1e-7 cells: dRe went from -6.6e-6 to +4.2e-9, while the damping-time
error moved from -0.0619% to -0.0640%).

Quadrature node (i, j) with nearest grid node n >= c_j - 5 (its value window or the FD stencils behind its jets reach a
vacuum node): value and d_θ by `interp_stencil` on s(1:c_j); d_r by the derivative of that interpolant on node values
(optional output of `interp_stencil` through `interp_dual` on unit columns, existing callers bitwise) times (1-x)^2/r_e.

## (b) and (d), registered branches

(b) Only on rays where the response follows P d^(q-1) over >= 3 cells (|Γ_local/Γ_tail - 1| <= 0.01 at node c-2: N1,
MPA1; not SLy_SRq). Singular field u_sing,k = A_k (s* - s)_+^(q+1)/chi(s*), A = B4(s*)^-1 σ(s*) / (r'(s*)^-2 q(q+1)),
σ = P_1(s*) 8π H[stress(δe=1)](s*) V(s*), B4 = jet-4 block of the vacuum rows at s*. Row correction on nodes within 6 of
s*: Σ_{t=2,4,5} block_i(t) (J_t^FD[u_sing] - R_i[J_t^exact u_sing]). Built only if a bar fails after (a)+(c) and
fixed-mode attribution against a collocation-consistent reference puts the residual on rows within reach of s*;
landed only after W1-W4. (d) Knots inside S_j are resolved by the knot panels; the support is widened over the crust
only if SLy misses a bar with the residual attributed to the crust bulk.

## Identities for Wolfram (Codex)

- W1 (b). A, B, C, P analytic near s*, A(s*) != 0, q >= 1, L u = A u_ss + B u_s + C u, S = P d^(q-1). With a_0 =
  P(s*)/(q(q+1)A(s*)): [L(a_0 d^(q+1)) - S]/d^(q-1) -> 0 as d -> 0+ (residual O(d^q)), q in {1, 1.25, 3}. Wrong variant
  2 a_0: limit P(s*) != 0.
- W2 (b). Metric ds^2 = -e^(γ+ρ)dt^2 + e^(2α)(dr^2 + r^2 dθ^2) + e^(γ-ρ) r^2 sin^2θ (dφ - ω dt)^2. E_ab[h] = δR_ab[h] -
  ∇_(a C_b), C_b = ∇^c h_cb - (1/2) ∇_b h: the coefficient of ∂_r^2 h_cd in E_ab is -(1/2) e^(-2α) δ_a^c δ_b^d, so B4 =
  -(1/2) e^(-2α) I_10 in helicity components. Wrong variant δR_ab alone: not proportional to δδ.
- W3 (a). Tail polytrope (`eos_mod.f90:151-158`): H = e^h = a e^δ, n ∝ (H-a)^q, e+p = nH, c_s^2 = (H-a)/(qH), w_1 =
  (e+p)/c_s^2. Then w_1(δ) = J_1 e^(2(δ-k_1)) (expm1 δ/expm1 k_1)^(q-1) and w_2 = e+p = J_H e^(δ-k_1) (expm1 δ/expm1
  k_1)^q identically; with δ = σ_1 d + σ_2 d^2 + O(d^3), σ_1 > 0: w_1/d^(q-1) -> J_1 e^(-2k_1)(σ_1/expm1 k_1)^(q-1),
  w_2/d^q -> J_H e^(-k_1)(σ_1/expm1 k_1)^q. Wrong variant: exponent q in w_1.
- W4 (a). (i) W(δ) rational; Σ_δ W(δ) δ^m = 2/((m+1)(m+2)) for even m, 0 for odd m, m = 0..8; fails at m = 9.
  Wrong variant: linear kernel (1/6, 2/3, 1/6) fails at m = 2. (ii) μ_k(f, Q) = ₂F₁(1-Q, k+1; k+2; f)/(k+1); both branches
  match it to 1e-14 relative, k = 0..7, Q in {1, 1.25, 2.25, 3, 4}, f in {0, 0.1, 0.249, 0.251, 0.5, 0.9, 1}.
  (iii) For f = (s*-s)_+^(q-1) P(s) b(s) (P quadratic, b a smooth compact bump) on s_i = i h, exact <f>:
  Σ_i R_i (s_i - s*)^m h - ∫ f (s-s*)^m ds = 0 for m = 0, 1, and O(h^3) for m = 2 (θ in {0.1, 0.5, 0.9}, q in {1, 1.25,
  3}, h in {1/50, 1/100}). Wrong variant R_i = f_i: m = 0 residual O(h^q).

## Reuse and added functions

Search `rg -n 'surface_density_moments|surface_power_moments|tail_prefactor|add_crust_panel|interp_stencil|interp_dual|
barycentric_weights|potential_node_sources|grid_node|gauss_legendre' src`. Reused: the knot loop, brent cuts and
`add_crust_panel` (products accumulate there), `tail_prefactor` (one optional form), `surface_power_moments` (optional
integrals), `gauss_legendre`, `dgesv` (Lagrange monomials on the six unit nodes; `barycentric_weights` was not
needed), `interp` (kernel), `interp_stencil` + `interp_dual` (`toolkit_mod.f90:288,306`), `potential_node_sources`,
`prepare_potential_point`, `qnm_node_block`, `make_trial_functions`, `uniform_background_enthalpy`, `pe_at_h`,
`trace_reversed_stress`, `helicity_components`, `outgoing_phase_argument`. Added as built (D2): type
`surface_product_set` with the body's internal `record_point`, `crust_products`, `tail_products`, `product_kernel`; IL
`prepare_surface_points`, `prepare_one_sided_stencils`, `potential_surface_point` (pattern of `potential_grid_point`),
the per-λ combinations `surface_rows` (pointwise) and `surface_rows_form` (pole form, dλ, dλ²), and `source_node` /
`node_point` (the former `grid_node` body, shared by grid nodes and product points); no existing body forms
product-weighted corrected rows (nearest: `potential_qnm_mod.f90:539-557`).
`prepare_one_sided_stencils` was removed on 2026-11-24 because its node-mask-dependent stencil end made the IL pole
jump when the surface crossed a node, with little change in damping-time error.

## D1 plan and bars

Harness: the S3 driver (`split_driver.f90`, frozen 1601 donor, variant J, spherical m = +2, 8 rays, trials (8,1),
pointwise roots, Muller 1e-12) rebuilt on this tree. Rows, cumulative: V0 base (reproduces the S3 roots, known answer),
V1 T1, V2 +T2, V3 +T3, V4 +(c); MPA1_SR, SLy_SRq, N1 at 201/401/801 vs OscillationTub (2160.241528 Hz / 149.396239 ms,
1930.496640 / 154.033036, 2395.367965 / 129.283379). Decision on V4 (the full set). Then the form route: V4 roots by form
equal pointwise to 1e-10 relative; N1 rotating 0.99 at 201/401/801 against its own frozen-801 root; survey at 201 11/11
per sign. Bars and stops as in the brief; floor branch (trials (10,1) at 801 once) report-only. Costs: about 5 min per
variant set, about 1.5 h compute in all, peak RSS about 1.5 GiB, builds -j 2 in a scratch build tree.

## Revision 2026-11-24 (8c2bc3c): deconvolved hat-moment rows, one body for every closure

The rows above (R_i = f_i + <f>_i - sum_d W(d) f_(i+d)) carried the nodal sample of a node the surface crosses, so
they jumped when the fluid mask flipped (0.23 of the row for a Gamma = 2 tail, independent of the offset). They are
replaced by D_i[f] = sum_{d=-4..4} m(d) <f>_(i+d), with m the unique weights that reproduce p(s_i) from the hat
averages of every polynomial p of degree <= 8: m(0..4) = 1627/1260, -4343/25200, 43/1400, -109/25200, 1/3150
(symmetric; exact through degree 9, degree-10 residual 2400/11; `wolfram/verify_hat_deconvolution.wls`). No nodal
sample enters except the closure's own row at i, which is subtracted. `product_kernel` computes m from the 9x9
hat-moment system. `surface_density_moments`, `surface_power_moments` and the blended moments no longer exist; the
body is `surface_moment_rows` with `surface_product_quadrature` and serves the displacement, Dirac, neutral, static
tide and IL closures. Measured effect: `HANDOFF.md`, entry of 2026-11-24.
