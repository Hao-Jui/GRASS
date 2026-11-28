# Shared moments for the axisymmetric F pole

2026-11-28 · GRASS b89bfb6 · MPA1_SR · GREEN_CELL · 801 × 8 and 401 × 8 · (8,3) trials · equilibrium stop \(10^{-12}\).
Positive Im denotes damping. The nonrotating physical width is zero. The rotating estimate at \(\chi=0.025\) is \(+0.682144\times10^{-9}\).
[Signed metric-work attribution and spin calibration](im_dominant_source.md).

## Discrete identity and spherical condition

[D] On the native uniform compact grid let \(h\) be the spacing, \(H_j\) the nodal hats and
\(K_i=h^{-1}\sum_{d=-2}^2 c_d H_{i+d}\), \(c=(1/90,-23/180,37/30,-23/180,1/90)\).
Write \(\Pi_i v=\int K_i v\,ds\). For any globally \(C^1\) nodal reconstruction \(U_h\), two integrations by parts give
\(\Pi_i[U_{h,ss}]=D^2_h u_i\) on each complete stencil. The distributional second derivative of the hat gives exactly the seven-point stencil.
At the domain ends retain the regularity and exterior conditions and their flux in the constraint reduction.
With outgoing carrier \(\eta\), \(a=-g^{ss}/2\), normalized radial drift \(\ell\), and other operator \(L\), the metric identity is
\[
D_h^2 u_i + \Pi_i[\ell U_{h,s}+L U_h]=\Pi_i[F/(a\eta)].
\]
The drift includes \(2\eta_s/\eta\) and the compact-coordinate Jacobian derivative. Evaluate the stress and all coefficients inside the same test.

[D] At fixed areal radius \(R\), \(\delta m|_R=\delta m-4\pi R^2 e\delta R\) and \(\delta e|_R=\delta e-e_s\delta R/R_s\).
Varying \(m_s=4\pi R^2eR_s\) gives \((\delta m|_R)_s=4\pi R^2R_s\delta e|_R\).
Using \(\Delta m=-4\pi R^2p\Delta R\), with \(\Delta R=R_s\xi^s+\delta R\), gives \(R^2R_s\delta e|_R=-J_s\), \(J=R^2(e+p)\Delta R\).
For the tensor coefficient \(M\) of \(\delta e\), set \(W=M/(a\eta R^2R_s)\). Then
\[
\Pi_i[M\delta e/(a\eta)]=\int (K_i W)_s\,J\,ds+\Pi_i[M e_s\delta R/(a\eta R_s)].
\]
Both \(W_s\) and the area-radius metric term contribute. The flux \(J\) continues by zero into vacuum, so the wet/dry split contributes no extra trace.
Using the same trial metric and the transpose of the same flux contraction for the radial part of the weak return preserves this product rule in the tested equation.
The same moments must be used in the split quadrature of both sides, including the explicit product derivative.

[D] Let \(A_h u=B_h x\) be the outgoing metric solve, \(D_hx+C_h u\) the fluid residual, and \(U\) the discrete embedding of the spherical constrained solution.
Set \(E=A_hU-B_h\), \(G=D_h+C_hU-S_{\rm SL,h}\). Then
\[
D_h+C_hA_h^{-1}B_h=S_{\rm SL,h}+G-C_hA_h^{-1}E.
\]
The restricted physical form \(S_{\rm SL,h}=K_h-\omega^2 M_h\) is real symmetric, with \(M_h>0\) and vanishing endpoint Wronskian.
Multiply the homogeneous equation by \(x^\dagger\) to get real \(\omega^2=x^\dagger K_h x/(x^\dagger M_h x)>0\) on the isolated stable F branch.
At first order the numerical width is \(-\operatorname{Im}[y^\dagger(G-C_hA_h^{-1}E)x/(y^\dagger S_\omega x)]\).
For a simple isolated pole with bounded inverse/normalization, a defect bound gives a pole bound of the same order.
A shared source test alone supplies no bound on the projected constraint or outgoing closure defect.
For \(w=(1,-1)/\sqrt{2}\), \(A_h=I+i\epsilon ww^T\), \(B_h=w\), \(C_h=w^T\), and \(D_h=\omega^2-2\),
the positive pole is \(1+i\epsilon/2+O(\epsilon^2)\) with a conservative load and exact adjoint coupling.

[D] With \(d=s_*-s\) and \(q=1/(\Gamma_{\rm tail}-1)=1.2500002\), \(F/(a\eta)\sim d^{q-1}\).
Nodal normalization produces an \(O(h^q)\) cut-row commutator. Complete translates reproduce constants and affine functions, giving \(O(h^{q+2})\) against a smooth dual.
Shared normalization cancels that term. Including \(d_+^{q+1}\) gives a first omitted value \(O(h^{q+2})\) and slope \(O(h^{q+1})\).
The lower derivative on the common \(C^1\) reconstruction can be integrated onto a uniformly Lipschitz dual weight, giving isolated \(O(h^{q+3})\) work.
A weak term weighted by the vanishing density \(d^q\) gives \(O(h^{2q+2})\) for that slope remainder.
At a continuous response join the slope kink has a cubic primitive. Its quartic remainder gives \(O(h^5)\) paired work. Smooth sixth-order terms contribute \(O(h^6)\) with consistent coefficient jets.
Thus the sphere is real through \(O(h^{q+2})\) **for these covered terms**. To extend the bound \(O(h^{q+3}+h^5+h^6)\) to the whole pole
requires projected intertwining at that order, quadrature consistency and matched endpoint flux. An unresolved wet knot can give an earlier
\(-J_F h^2 B_2(\theta)/2\) term times a smooth weight, with \(J_F\) the slope jump and \(\theta\) the knot phase. Its sign is phase-dependent.
No common-moment construction by itself certifies the absolute order of the outgoing spherical pencil.

## Placement on the native grid

[C] Reuse the translated kernel over every complete row, reconstruct across wet and dry cells, and split integration at the physical cuts.
Use local degree-four polynomials with the tail primitive \(d_+^{q+1}\) and join branch \((s-s_{\rm join})_+^3\) where independent on the seven nodes.
On adjacent cells blend successive row reconstructions with \(t^2(3-2t)\) to preserve nodal values and equal first derivatives from both sides.
Drop an unresolved branch from the fit and preserve its one-sided integration trace. The stated error orders assume bounded reconstruction weights.
This is quadrature and interpolation on the existing unknowns.

```mermaid
flowchart LR
  accTitle: Shared metric reconstruction on the native cells
  accDescr: The metric reconstruction and the differentiated constraint use the same cell moments, which also supply the weak return.
  Grid["Native metric nodes"] --> Basis["Cell values and derivatives"]
  Basis --> Test["Translated moments"]
  Flux["Differentiated constraint"] --> Test
  Test --> Metric["Normalized metric equation"]
  Test --> Return["Weak Euler return"]
```

- [C] Extend eos_cell_products to expose the solved physical join and reuse eos_range_moments, surface_power_moments, and the existing tail condensation.
  Use the same split to integrate the response multiplying the two trial lifts. [EOS moments](../../src/core/eos_product_quadrature_mod.f90#L414).
- [C] Extend surface_product_quadrature and surface_moment_rows to share the intervals, hat, and coefficient-weighted contractions.
  Reuse green_point_potentials for geometry jets. Evaluate the kernel and its derivative in the same body.
  [Intervals](../../src/perturbation/perturbation_grid_mod.f90#L265) · [Contractions](../../src/perturbation/perturbation_grid_mod.f90#L453) · [Geometry](../../src/perturbation/perturbation_grid_mod.f90#L620).
- [C] In assemble_qnm_field_band, retain the principal stencil and assemble tested lower blocks at their actual radial offsets.
  Reuse vacuum_node_terms and quadratic_block_value for geometric coefficients and their frequency derivatives.
  Pass identical blocks to apply, factorization and residual replay. [Assembly](../../src/qnm/qnm_tensor_grid_mod.f90#L327) · [Coefficients](../../src/qnm/qnm_tensor_grid_mod.f90#L712).
- [C] Extend prepare_displacement_projection to cache reconstruction and coefficient contractions and consolidate the two existing surface stress/matter bodies into the shared deposition.
  In displacement_projection_matrix, use the same value and derivative reconstruction including the carrier and its derivative.
  Apply the existing frequency derivative paths to the shared products as well. [Projection](../../src/qnm/quasiradial/displacement_qnm_mod.f90#L720) · [Deposition](../../src/qnm/quasiradial/displacement_qnm_mod.f90#L524) · [Weak return](../../src/qnm/quasiradial/displacement_qnm_mod.f90#L833).
- [C] Use the rotating linearised baryon flux \(\delta(nu^t\sqrt{-g})=-\partial_A(nu^t\sqrt{-g}\,\xi^A)\) and its metric work.
  Test the radial derivative by parts with \(K_iW\), and use the existing angular derivative for the angular flux. Maintain the physical outgoing multipoles.
  The same \(m=0\) path covers both backgrounds without a new input. Cut phase moves \(O(\Omega^2/h)\), with one-sided limits at a node. Physical damping starts at \(O(\Omega^4)\).
  [Conserved current](../../src/neutral/axisymmetric/axisymmetric_fluid_rows_mod.f90#L87).

[C] The scratch bodies and their nearest reuse points are translated_hat (perturbation_grid_mod.f90:484, evaluate the existing piecewise hat),
metric_moment_basis and metric_cell_basis (toolkit_mod.f90:359, two independent primitives and a common \(C^1\) jet),
metric_row_basis (eos_product_quadrature_mod.f90:57, cardinal values with derivatives of both primitives),
prepare_metric_moments (displacement_qnm_mod.f90:720, cache uniform coefficient moments),
and displacement_metric_moments (displacement_qnm_mod.f90:524,577, normalize inside those contractions and extend the lower integration to dry rows).
For integration, extend the existing bodies where possible. The scratch patch keeps the original source and matter routines available for inspection.
The reuse and call-site search is in evidence.

[C] Bilinear pairing alone left a width of magnitude 17.1 on the exact-TOV comparison. Local surface supply/matter pairing left background work.
Here the differentiated constraint includes the coefficient derivative, areal-radius work and tested lower terms on all complete rows.
[Reciprocal pairing](bilinear_l0_falsifier.md) · [Local supply pairing](surface_pairing_design.md).

## Registered forecasts and measurement

[M] Earlier exchanged metric work contributes \(-6.157/-7.018\) from stress deposition, \(+12.331/+19.880\) from normalization,
and \(-3.322/-4.912\) from other lower terms (sphere/spin in \(10^{-9}\) units). The claimed correction needs their cancellation.
The prior centre and outer work was \(+0.00124/+0.00194\) in the same units. Residual deposition and lower work have phase-dependent signs.
At 801 the full metric work forecasts Im \(+0.68/+0.10\) and \(\Delta\mathrm{Re}=+6.4/+8.3\) in those units.
The prior separately exchanged weak slope would move Im by another \(-1.19/-2.29\), giving a competing negative prediction.
At 401 the sphere forecasts are \(+6.4\) and \(+100\), via \(2^{q+2}\) and \(2^4\) respectively, with uncertain knot phase.
The signed residual forecast assumes the normalized common-grid return preserves the full metric increment. The forecast was hashed before the native runs.

[M] The prototype uses native equilibrium, pointwise fluid elimination, polynomially interpolated lower geometry, and the original exterior closure.
It measures the common reconstruction and coefficient-form metric moments with the weak return evaluated on that reconstruction.
The native control uses direct assembly. Earlier matched coefficient-form controls bounded the option shift below \(10^{-12}\) on their models.
[Coefficient-form controls](qnm_block_assembly_smodel_3.md#c2-rows-with-the-option-on--pass).


| [M] Row | Native Im | Forecast Im | Scratch Im | Scratch Re | \(\Delta\mathrm{Re}/s_0\) | \(\Delta\mathrm{Im}/s_0\) |
|---|---:|---:|---:|---:|---:|---:|
| 801 sphere | −2.175203 | +0.68 | +0.408648 | 2.438511785513 | +5.471e−9 | +1.060e−9 |
| 801 spin 0.025 | −7.850149 | +0.10 | +1.347580 | 2.438058380187 | +1.831e−9 | +3.773e−9 |
| 401 sphere | −6.953306 | +6.4 | −269.794124 | 2.438510992519 | −2.239e−7 | −1.078e−7 |

[M] Im columns are in \(10^{-9}\) units. Both fractional changes use \(s_0=\max(1,|\mathrm{Re}_{\rm native}|)\).
The Re shifts in \(10^{-9}\) units are \(+13.341,+4.464,-546.081\). Every row has zero radial and ray nodes, reduced residual \(\leq1.25\times10^{-15}\), and an equilibrium stop below \(10^{-12}\).

[M] The 801 sphere passes the registered primary comparison, reducing \(|\mathrm{Im}|\) by 81.2% and falling below the rotating signal.
The spin gap to \(+0.682144\) falls from \(8.532293\) to \(0.665436\). Its positive sign and gap pass marginally, at 97.6% of the one-signal limit.
The sphere forecast misses by \(0.271352\) and the rotating forecast by \(1.247580\) in \(10^{-9}\) units.
The latter exceeds the forecast tolerance and refutes transferring the signed full metric exchange to this rotating native-grid scheme.
The 401 result refutes the signed \(2^{q+2}\) extrapolation and is report-only. Two sphere rows give no measured asymptotic order.
The poles do not identify how much of the remaining work comes from deposition, metric lower terms or the differentiated constraint absent from this prototype.

[C] The shared metric moments improve the two primary 801 widths, with a marginal rotating result. The 401 width and projected spherical
constraint defect leave a production remedy unverified. The prototype covers the complex outgoing coefficient path and the weak metric jet.
It retains pointwise baryon elimination, so it does not validate the common differentiated flux contraction or its intertwining with the exterior inverse.

[M] Runs used one thread and builds used two workers. Peak RSS was 4.44 GiB with zero swapouts. Each timed run held the suite lock.
The raw logs give resource, constraint and complex pole diagnostics. The suite lock excluded the other cooperating builds and timing jobs.
The sandbox refused the process inventory at run start. Dispatcher execution of the symbolic checks is pending.

[Evidence and replay](im_remedy_evidence.tar.zst) · [MD5](im_remedy_evidence.md5) · [Symbolic dispatcher](../../wolfram/im_remedy/run_all.sh).
