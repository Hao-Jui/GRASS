# Surface rows of the metric system: where the two sides differ, and a discretisation in which they cannot

2026-11-25, dev a3b00d7. Design only (Fable); nothing built, run or edited. Brief
`~/.celephais/briefs/brief_surface_rows_design_fable_20261125.md`. Labels: [D] derived here, [M] measured in a cited
record, [C] conjectured. Wolfram scripts `wolfram/surface_rows_{1,2,3}.wl` are written and NOT run.

## Result

1. [D] The second-derivative side and the stress side of the surface rows are already the same kind of functional.
   The hat average of a second derivative is the three-point second difference of the nodal values, for any field,
   and the production deconvolution kernel is a polynomial in the second difference. So the stress side is an
   eleven-point second-difference of the nodal metric, against the seven-point one on the left. The two loads of
   1.5e-3 are produced by passing through a pointwise intermediate (collocated fine stress, collocated fine second
   derivative); their sum is not a small difference of two independent discretisations.
2. [D]+[M] What does not cancel is the one object in those rows that is still a pointwise sample of a non-smooth
   function: the zeroth-order coefficient of the vacuum operator, which contains the background curvature (second
   radial jets of the potentials, a kink ~ distance^q at the surface). With `background_refinement` > 1 these jets
   are differenced on the fine background and injected at every stride-th node
   (`perturbation_grid_mod.f90:762-771`). Formed at the receiver spacing they are, by the same identity, exact
   moments of the kinked curvature. The record already measured this as a control (TSV rows 43-44): forming the
   jets on the 801 samples moves Im by -2.39259 / -2.41778 (1e-6), against -2.44049 / -2.34339 for the whole
   surface-row term, and leaves -0.630 / -0.772 against the 1601 receiver's -0.723 / -0.679.
3. Recommendation, in order: **P0** background radial jets formed with the receiver's own stencil (deletes the
   injection branch); **P1** the five-hat kernel that is the exact dual of the seven-point stencil (replaces the
   nine-hat kernel); **P2** (only if the owner keeps fine jets) the value-jet vacuum block as a hat moment. First
   run: `surface_rows_3.wl`, then one replay of the existing donor-jet control at 401 and at chi = 0.025, 0.05.

## 1. The present rows as mathematics

Notation: ray j, uniform nodes s_i, spacing h, surface s*, cut fraction theta = (s* - s_c)/h in (0,1], d = (s* - s)_+,
q = 1/(Gamma_tail - 1) (the brief's a = q - 1), hat average <g>_i = h^-1 int g hat_i ds, delta^2 the three-point
second central difference. In s the reduced system for the ten helicity fields u reads, per ray,

    A(s) u_ss + B(s) u_s + C(s) u + (angular jets) + M(s) J[u] = S(s),

A = -(1/2) e^(-2 alpha) (ds/dr)^2 (`il_surface_package_design.md` W2; chain rule at `perturbation_grid_mod.f90:799`),
B from the connection (first background jets), C from d(Gamma) and Gamma Gamma (SECOND background jets: the
`change_gi*dvg` term with `point%ddg`, `stationary_metric_mod.f90:521-524`, called from
`qnm_metric_rows_mod.f90:55`), M the matter block (~ e+p), S the fluid source (density response
w_1 ~ d^(q-1), and e+p ~ d^q, times analytic trial data).

Row i on the support `first..last` (`perturbation_grid_mod.f90:336-337`), as assembled:

    A_i D7ss[u]_i + B_i D7s[u]_i + C_i u_i + (Z_i u_i + F_i D7s[u]_i) = D_i[S],             (1)

- left: seven-point stencils on nodal values (`ope_eq_mod.f90:273-276`, consumed at `qnm_tensor_grid_mod.f90:511`),
  with the node block of `qnm_node_block` at s_i (`qnm_tensor_grid_mod.f90:493`): pointwise coefficients;
- right: D_i[g] = sum_{d=-4..4} m(d) <g>_(i+d) (`perturbation_grid_mod.f90:631-636`), m from `product_kernel`
  (`:471-490`), the hat averages by the product quadrature (`:255-513`), exact for the tail weights;
- matter: zeroth and first moments Z_i = D_i[wM], F_i = D_i[wM (x - s_i)] mapped on node jets (`:637-644, 684-695`).

**Identity [D]** (`surface_rows_1.wl`, `surface_rows_2.wl`). For every u, smooth or not, <u_ss>_i = delta^2 u_i / h^2
(two integrations by parts against the hat). The production kernel is

    m = 1 - delta^2/12 + delta^4/90 - delta^6/560 + delta^8/3150        (= 1627/1260, -4343/25200, 43/1400, ...),

the series of h^2 D^2 / delta^2 cut at delta^8; the seven-point stencil is delta^2 (1 - delta^2/12 + delta^4/90)/h^2.
Hence D_i[u_ss] is exactly the ELEVEN-point second difference of the nodal u, and with constant A row (1) reads
"seven-point of u = eleven-point of the exact field v". Consequences:

- The collocated intermediates are bad functionals; the scheme is not. A node sum of the pointwise u_ss ~ d^(q-1)
  has the Euler-Maclaurin defect h^q zeta(1-q, theta); so has the node sum of the pointwise stress, with the
  opposite sign. These are the two loads; they cancel identically in monopole and dipole because both sides of (1)
  are nodal differences.
- T1, kernel order gap: u - v = -(delta^6/560) v + ..., a compact ripple of size h^(q+1) within five nodes of every
  non-smooth point, with vanishing moments through degree 5. [M] the seven -> nine point swap (+0.186 / +0.190)
  is the size of its delta^8 part: a raised left side is not "worse", it is a different gap to the same
  eleven-point right side.
- T2, principal coefficient: A_i D7ss[u]_i against D_i[A u_ss] differ by h (2 g'A' + g A'') int u_ss beta_2(t) ds
  under a smooth adjoint weight g (beta_2 = t(1-t)/2 - 1/12 per cell): total h^(q+2) zeta(-q-1, theta).
- T3, first-order Taylor of u in the matter moments: h int w M g u_ss beta_2: total h^(q+2). [M] 0 / +0.046.
- **T6, pointwise sample of a kinked coefficient.** If C_i is the true C(s_i) = C_smooth + c_0 d^q, then
  C_i u_i - D_i[C u] has the node-sum defect of a kink:

      sum_i g_i (C_i u_i - D_i[C u]) h = c_0 g u h^(q+1) zeta(-q, theta) + O(h^(q+3)),                     (2)

  zeta(-q, theta) = 2 Gamma(1+q) (2 pi)^(-1-q) sum_n n^(-1-q) sin(2 pi n theta - pi q/2): for q = 1 it is
  -B_2(theta)/2, for q = 1.25 it is -cos(2 pi theta - pi/8) to leading harmonic. Extremal at a node-aligned
  surface, sign-changing across a cell. If instead C_i carries the seven-point jet AT THE ROW SPACING, the
  identity above makes it the five-hat moment of the true curvature, and (2) drops to O(h^(q+3)). For jets
  differenced at h/k and injected, the first harmonic of (2) is multiplied by the hat-times-kernel symbol at
  xi = 2 pi / k: 0 (k = 1), 0.61 (k = 2), 0.98 (k = 4), 1 (pointwise limit).

T6 is the only term of class h^(q+1) and the only one with a cos-like cut-phase. Against the measurements [M]:
(i) the donor-jet control equals the surface-row term within 2-3 % in both closures (above); (ii) the consistent
pair TOV1601 / R1601 ends at -0.0695 / -0.0153, while every step that makes the jets finer than the receiver moves
Im up (+0.173, +0.150), the sign of (i); (iii) the surface contribution correlates r = 0.987 with cos(2 pi theta);
(iv) the 801 runs use `background_refinement=2` (`qnm_m0_im_residual_evidence/displacement.nml`), the 1601 runs 1,
where T6 vanishes: the "receiver 801 -> 1601" step switches T6 off. Not a confirmation: the 401/801 ratio of the
surface term referenced to 1601 is 4.74 / 4.52; the clean-kink value is 2^(q+1) x 0.98/0.61 = 7.6, and the tail is
only 2 / 4 cells thick there, so the asymptotic regime of (2) is not reached.

## 2. Regularity at the surface [D]

Lorenz rows: -(1/2) box h_ab + Riemann h + Ricci h = 8 pi (delta T_ab - g_ab delta T / 2 ...). With enthalpy ~ d:
e, e+p ~ d^q, p ~ d^(q+1), density response w_1 = (e+p)/c_s^2 ~ d^(q-1), delta p = c_s^2 delta e ~ d^q.

| Object | Singular part | First non-smooth derivative |
| --- | --- | --- |
| Diagonal helicity fields (trace-reversed delta e reaches every diagonal entry; t-phi when rotating) | d^(q+1) | u_ss ~ d^(q-1) |
| Off-diagonal fields (sourced by (e+p) u delta u, p h) | d^(q+2) | u_ss ~ d^q |
| Background potentials gamma, rho, alpha, omega | d^(q+2) | second jets ~ d^q (kink) |
| Row coefficients | A: d^(q+2); B: d^(q+1); C: d^q | C is a kink; A, B are C^1 or better |
| Matter block M, sources S | M ~ d^q; S ~ d^(q-1) | integrated by the product rule |

Gamma = 1.8 (MPA1_SR, HANDOFF 2026-11-24): q = 1.25, u_ss ~ d^0.25 continuous with infinite slope, u_sss ~ d^-0.75.
Gamma = 2 (q = 1): the density response jumps, u_ss jumps, the background curvature has a corner. The product rule
refuses Gamma_tail > 2 (`perturbation_grid_mod.f90:291`), so q >= 1 and u is always C^1 with bounded u_ss; a
density jump (shell source, jump of u_s) is outside the admitted class. The same exponents hold at every EOS knot
and at the tail join, with their own strengths and their own cut fractions.

Error classes of a nodal scheme [D]: a quantity ~ d^beta that enters through its node values contributes
h^(beta+1) zeta(-beta, theta); through hat moments or nodal differences it contributes two orders less. Present
rows: u (beta = q+1, q+2) enters by differences; S and M (q-1, q) by moments; C (beta = q) by node values when its
jets are injected. That single entry sets the order q+1.

## 3. Candidate schemes

### P0 (recommended first). Background radial jets at the receiver spacing

Rows: (1) unchanged; only C_i (and B_i) change. Formula: for each potential phi,

    phi_r,i = (ds/dr)_i D7s[phi]_i,   phi_rr,i = (ds/dr)_i^2 D7ss[phi]_i - 2 (1-s_i)^3 / r_e^2 D7s[phi]_i,

with D7 at the perturbation spacing: the `stride == 1` branch at `perturbation_grid_mod.f90:757-761` for every
stride (`Dr`, `Drr` are already scaled by the stride at `:793-796`). By the identity, D7ss[phi]_i =
sum_{d=-2..2} m_2(d) <phi_ss>_(i+d): the row coefficient becomes a five-hat moment of the true kinked curvature,
the same kind of functional as the matter moments and the right side.

- Unknowns, stencil, band, reach, conditioning: unchanged (coefficient values only).
- Cut cell, continuity: no mask, no one-sided stencil; the jets are smooth functionals of nodal potentials, so
  rows stay continuous in s*; the theta-periodic term (2) is removed at class h^(q+1).
- Formal order of the surface rows: h^(q+2) (T2, T3 remain), against h^(q+1).
- Residue at 801 [M, rows 43-44 of the TSV, the control replayed all nodes]: Im -0.630 / -0.772 (1e-6) from
  +1.763 / +1.646; relative to the 1601 receiver +0.093 / -0.093, i.e. 4 % of the present surface term. The
  remaining -0.6 to -0.8 is the size of the equilibrium terms of the budget (GRASS -> TOV +0.654 / +0.664),
  outside these rows. [C] at 401 (stride 4): Im within 0.5e-6 of the 1601 value, from +11.51 / +10.12. [C] chi =
  0.025, 0.05: Im(F) follows the "after surface" column (-0.99, -1.10 mHz) instead of +1.49, -0.45.
- Cost: negative. Deleted: `fine_identity`, `fine_Dr`, `fine_Drr`, `fine_scale`, `fine_background`, the second
  `regrid_fields` and the fine `radial_derivative_matrices` call (`:719, 762-771`): three n_fine^2 arrays (62 MB
  each at 1601) and 1601 stencil sweeps per setup.
- Reuse: `field_jets`, `radial_derivative_matrices`. Functions added: none.
- Reach of the change: every row at `background_refinement` > 1; stride 1 is bitwise unchanged. Pins that move:
  `test_static_tide_refined` and the refined IL / N1 pins of HANDOFF 2026-11-21.
- Standing verdict touched: HANDOFF 2026-11-21 "background jets computed on the fine grid and injected (not
  recomputed by coarse FD)", recorded there as an unmeasured strategy. Changed fact: the control of 2026-11-25 (rows
  43-44) and (2): in a scheme whose other terms are moments, the fine jet is the inconsistent object. In the smooth
  interior both are sixth order; the control changed every node and landed on the fine receiver, so the interior
  cost at 801 is inside 0.1e-6 [M]. At 201 (stride 8) the interior truncation of receiver-spacing jets is not
  measured: see section 6.

### P1. Matched kernel: five hats, the exact dual of the seven-point stencil

    m_2 = 1 - delta^2/12 + delta^4/90 = (1/90, -23/180, 37/30, -23/180, 1/90),   D_i = sum_{d=-2..2} m_2(d) <.>_(i+d).

Then A_i D7ss[u]_i = A_i D_i[u_ss] identically for every u, kinked or not: with constant A the nodal values are
exact, T1 is zero and the two "loads" of the attribution cancel term by term at every resolution. This is the
weak row (family a) with the test function sum_d m_2(d) hat_(i+d), the Peano kernel of the stencil, integrated by
parts exactly; it is also the immersed-interface row (family c) with all correction terms summed, since
D7ss[v]_i - v_ss(s_i) = (D_i - point value)[S/A].

- Unknowns, band, reach: unchanged; the left side is untouched. Hats i-2..i+2 cover exactly the stencil's cells.
- What changes: `product_kernel` solves the 5x5 hat-moment system (same body, degree <= 4, exact through 5);
  kernel loops +-2 (`:631`); last row cut+3 instead of cut+5 (`:337`); cells from three below the first row
  (`:338`). Per ray about 13 rows instead of 17, moment work x 5/9. No nodal sample enters: continuity in s*
  as now.
- Smooth accuracy: D_i[g] = g_i - h^6 g^(6)/560 ..., the stencil's own truncation; the rows stay sixth order.
- Effect at 801 [M for the delta^8 part, C for the rest]: Im moves by about +0.19e-6 (the measured swap), within
  +0.1 to +0.3; after P0 that is -0.63 -> about -0.44 (displacement).
- Pins that move: every QNM/neutral/tide row at any stride; `tests/qnm/test_qnm_surface_moments.f90:93-116`
  asserts the nine weights and degree 9.
- Standing fact touched: the nine-hat kernel of 8c2bc3c was chosen for "collocation to O(h^9)". Changed fact: the
  identity; the kernel is not an interpolation device but the right side's difference stencil, and it has to be
  the left side's.

### P2. Value-jet vacuum block as a hat moment (alternative to P0, not in addition)

If fine jets are kept, the kinked coefficient must be integrated like the matter. Row:

    A_i D7ss[u]_i + B_i D7s[u]_i + Z^C_i u_i + F^C_i D7s[u]_i + (matter as now) = D_i[S],
    Z^C_i = sum_d m(d) <C>_(i+d),   F^C_i = sum_d m(d) <C (x - s_i)>_(i+d),

C(x) = jet-1 block of `qnm_node_block(..., max_jet=1)` at quadrature points, through the existing `matter` /
`nodal_matter` arguments of `surface_moment_rows` (nodal jet-1 block subtracted, `:648-652`). Needs a unit-weight
hat rule on every support cell, split at s* (a third scalar in `record_point`, a dry part of the cut cell), and
the fine jets kept on the support band to evaluate C between nodes. About 100 points per ray, one sixth of a node
block each: +2 % of the node-block work per frequency. Formal order h^(q+2), as P0. More code than P0 for the same
class; ranked third.

### Rejected

- (b) analytic subtraction of A d^(q+1): registered as branch (b) of `il_surface_package_design.md` and never
  needed; the tail is 4.1 cells thick at 801, so the leading term does not represent the layer; needs an EOS-regime
  switch. No changed fact. The principal part needs no subtraction after P1.
- (c) jump-corrected differences: identical to P1 for the principal part [D]; for C it is P0.
- (d) first-order (flux) rows: doubles the unknowns on the support and changes the block partition of
  `assemble_qnm_field_band`; buys only the exactness P1 already has.
- A fully weak left side with u interpolated between nodes: the lower-order integrals need u inside cells; their
  error is the trapezoid defect of u, class h^(q+2), no better than T2, with reach 4 or more (band change).

## 4. Model problems (falsifiers before any solver work)

F1, `surface_rows_1.wl` (exact, < 60 s): kernel = polynomial in delta^2; production weights; reproduction through
degree 2K+1; m_2 delta^2 = (2,-27,270,-490,270,-27,2)/180; wrong variant m_4 delta^2 is not that stencil.

F2, `surface_rows_2.wl` (exact integrals, < 120 s): u = d^(a+2)/((a+1)(a+2)), f = d^a on the unit grid, a in
{0, 1/4, 2}, theta in {1/10, 1/2, 1}: sum_d m_2(d) <f>_(i+d) - D7ss[u]_i = 0 on rows -7..5 (bar 1e-30); wrong
variant, the nine-hat kernel, leaves a gap > 1e-4 in every case. This is the cure of the cancellation, exactly.

F3, `surface_rows_3.wl` (34 digits, wall 30 min): a u'' + c u = f on [0,1], a = 1/(1+x/2),
c = 1 + x + phi'', phi = d^(q+2)/((q+1)(q+2)), q = 5/4, exact u = 1 + x - x^3/3 + d^(q+1), surface at
(3n/5 + theta) h, n = 50, 100, 200, theta in {1/8, 3/8, 5/8, 7/8, 1}; every scheme exact on the polynomial part.
Variants: `pt` (true c at the node; fine-donor limit), `inj` (seven-point phi'' at h/2: production at refinement
2), `con` (seven-point phi'' at h: P0), `con7` (P0 + P1), `weak` (P2 with m_2). Observable: nodal error at
x = 0.3, amplitude = max over theta. Predictions, all required for PASS: order(pt) in [q+0.6, q+1.4];
inj/pt in [0.3, 1.0] at n = 200 (estimate 0.61); con/pt <= 0.1 and order(con) >= order(pt) + 0.7; weak/pt <= 0.1.
A FAIL of the first or third falsifies (2) and P0; then the attribution of section 1 is wrong and nothing is
landed. `con7` against `con` is reported, not barred.

Solver-side, after F3 passes, in this order, each one replay of an existing instrument: (S1) the donor-jet control
at 401 and at chi = 0.025, 0.05 (decision: P0 lands or not; predictions above); (S2) the nine -> five hat kernel
on the P0 tree at 801 (decision: P1). No ladder, no new instrument.

## 5. Callers of the shared bodies (all served by the same change)

| Caller | Rows | P0 (`prepare_stationary_grid`) | P1 (`product_kernel`, `surface_moment_rows`) |
| --- | --- | --- | --- |
| Displacement m = 0 | `displacement_qnm_mod.f90:564, 613` | jets of its grid | sources and matter moments |
| IL (potential), all m | `potential_qnm_mod.f90:1023, 1914` | same | same, lambda orders 0..2 |
| Dirac | `dirac_qnm_mod.f90:545` | same | same |
| Neutral m >= 2 | `stationary_f_mode_mod.f90:912` (setup `:166`) | same | same, `density_matter` channel |
| Static tide | `stationary_f_mode_mod.f90:548` | same | same |
| Axisymmetric / radial neutral | refuse refinement /= 1 (HANDOFF 2026-11-21) | unaffected | via the fluid rows only if they call the moments (not found by `grep surface_moment_rows`) |

Each needs only that its metric rows use `Dr`, `Drr` of the grid (they do: one `radial_derivative_matrices`) and
the kernel of the product set (`setup%surface_kernel`, `surface%kernel`). No option pair, no EOS branch: q enters
only through the existing weights.

## 6. Attack on the preferred scheme, ranking, what is not determined

Attack on P0. The evidence that the surface term is T6 is one control that changed the jets at EVERY node and
landed on the fine receiver within 4 %; it does not separate the surface band from the centre, where the
background jets are known to be defective (`centre_rows_test.md`), and an agreement of two poles is not an error
measure. If the centre carries part of the -2.39, P0 trades a visible defect for a compensation. P0 also gives up
pointwise accuracy of the coefficients where the background is smooth: at stride 8 (201 on 1601) receiver-spacing
jets have a sixth-order truncation 2^18 times the fine one, and the stride knob existed to avoid exactly that; the
measured statement covers 801 only. And P0 makes the perturbation rows consistent with a background whose own
surface error is untouched (+0.65e-6 GRASS against TOV): the residue after P0 is an equilibrium number that these
rows cannot lower. Answers available without new work: F3 isolates the surface mechanism in a model with no centre;
S1 at 401 tests the stride scaling; the centre share is readable from the existing control by restricting the jet
replacement to the surface rows (same instrument, one more replay) if S1 disagrees with the prediction.

Ranking: P0 (largest measured effect, deletes code, same functional class for every term), P1 (exact identity,
small measured effect, wide re-pin), P2 (only as the alternative to P0). Rejected: (b), (d), fully weak left side.

Derived: the identity and its consequences (section 1), the regularity table, the classes T1-T6 and (2) for the
1-D model, the stride factors, P1 = (a) = (c) for the principal part. Conjectured: that (2) is the leading term of
the ten-field rows (supported by four measurements, not proven); every number for 401 and for rotation; the size of
the delta^10 part of T1.

Not determined by reading:
- why translating the hats half a cell moves Im by +1.4e-4 (9 % of a load; the pure-tail value of the load's
  theta-dependence would be of order the load itself);
- the absolute scale of the 1.5e-3 loads from the tail strength (the layer of crust plus tail is a few cells thick;
  the asymptotic exponents do not give magnitudes at 401 or 801);
- the share of EOS knots and the tail join in T6 (same mechanism, own cut fractions);
- whether the jet-4 block equals -(1/2) e^(-2 alpha) times the identity to rounding in the code (needed only for
  the coefficient-ratio variant of T2, not proposed);
- the interior price of P0 at strides 4 and 8;
- Gamma_tail of MPA1_SR was taken from HANDOFF, not recomputed from the table;
- the three scripts have not been executed.

Reuse search for this design: `grep -rn 'call surface_moment_rows\|call surface_product_quadrature\|call
add_surface_matter\|call assemble_qnm_field_band\|call qnm_node_block\|radial_stencil_value\|interp_stencil' src`;
nearest existing bodies: `field_jets` + `radial_derivative_matrices` (P0), `product_kernel` (P1),
`surface_moment_rows` matter channel (P2). Functions added by the design: none.

[M] **Dispatcher 2026-11-25.** The three scripts ran under the RSS watchdog, exit 0, PASS each. Model problem (q = 5/4), far-field error amplitude at n = 200 and order 100 -> 200: pointwise coefficient 1.005e-7, order 2.23; jets at h/2 injected 4.25e-8 (0.42 of pointwise), order 2.25; jets on the receiver stencil 2.60e-10 (0.0026), order 3.25; same with the five-hat kernel 2.60e-10; hat-tested coefficient 1.43e-10 (0.0014), order 3.24.

[M] **Dispatcher 2026-11-25, P1 measured (lane five_hat, not landed, tree 50c1092 + patch).** Five-hat kernel on the P0 tree, MPA1_SR sphere displacement F: Im at 801 -6.300871e-7 -> -6.287068e-7 (shift +1.38e-9; the predicted +0.19e-6, window +0.1 to +0.3e-6, is missed by a factor 140), at 401 +7.690987e-7 -> +7.521140e-7 (-2.2 %). CORRECTED (audit `five_hat_prediction_audit.md`): the +0.19e-6 behind the prediction was a different operation, the vacuum second derivative going from seven to nine nodes (tree 9c2f282, `qnm_m0_im_residual.tsv:74-75`), not a stress-kernel change; the kernel change itself is +1.38e-9 with either jets. Unit identity holds (five-hat gap 4.05e-13, nine-hat control 4.04e-3).
