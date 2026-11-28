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

## 2026-11-28 · 401 pole attribution on cb4d425

[D] Let \(u_0=A_0^{-1}B_0x\), \(A_1^\dagger z=C_1^\dagger y\) and \(N=y^\dagger S_{0,\omega}x\) at the native complex pole.
The exact fixed-frequency secant is
\[
y^\dagger(S_1-S_0)x=z^\dagger[(B_1-B_0)x-(A_1-A_0)u_0]+y^\dagger[(D_1-D_0)x+(C_1-C_0)u_0].
\]
Dividing its negative by \(N\) linearises only the pole shift. The transpose solve uses the shared factorisation with native row units restored.
For the load split, evaluate the same shared quadrature first with nodal normalization and then with normalization inside the moments.

[M] Registered 401 shifts in \(10^{-9}\) units before solving. Lower geometry \(\sim-213\) from the old \(h^6\) scale,
with no smooth exponent for bare \(1/s,1/s^2\) near the centre. An ordinary weak mismatch gave \(-11\) by \(h^{q+2}\);
an overlapping, poorly resolved lift pair could amplify it to negative \(O(100)\), depending on phase.
Both operators retain pointwise baryon elimination. Completing it was estimated to give \(+O(10)\) if it cancelled the ordinary mismatch.
Deposition \(-25\) used the \(h^2\) wet-knot scale, normalization \(+117\) the \(h^{q+2}\) tail scale, and metric-linear matter \(-O(1\text{–}10)\) the wet-knot scale.
These signs used the earlier signed 801 work, with phase dependence in the terms. The forecasts and source anchors are in evidence.

| [M] 401 work | Im shift × 10⁹ | Within six cells of either cut |
|---|---:|---:|
| Stress deposition | −28.488 | −0.000 |
| Normalization | +148.002 | +158.988 |
| Geometric lower terms | −90.099 | −77.421 |
| Metric-linear stress | −0.416 | +0.249 |
| Weak return | −291.816 | |
| Secant total | −262.817 | |
| Polished complex-pole increment | −262.841 | |

[M] The native and replayed complex Im are \(-6.953306\) and \(-269.794124\). The adjoint sum predicts the increment within 0.01%.
The unchanged trial transform and a relative row closure of \(8.96\times10^{-13}\) check the finite secant.
The centre contributes \(+0.134\) from geometry. This rejects the proposed centre geometry and load sign reversal as dominant mechanisms.

[M] On the frozen native metric, changing only the return reconstruction gives \(+1.006\) from value and \(-292.822\) from slope.
Of the slope work, \(-292.816\) lies in the two-cut band. Rejecting the double fit when its scaled determinant is below \(1/4\)
restores \(+260.213\) of slope work in that band, within 1.0% of the magnitude of the polished increment. The associated value shift is \(-2.338\).
This isolates interpolation of the lapse derivative while retaining the original baryon elimination and lower geometry. The remaining terms cancel to \(O(30)\).
[Weak return](../../src/qnm/quasiradial/displacement_qnm_mod.f90#L833) · [Existing one-lift interpolation](../../src/tool/toolkit_mod.f90#L359).

[D] On 401 the cut is \(2.0\times10^{-7}h\) from a node and the join is \(2.0506724h\) inward. The hats have complete translated support.
In seven-node coordinates \(-3,\ldots,3\), let \(p_6=(1,-6,15,-20,15,-6,1)/720\) and \(p_{5,j}=j(p_6)_j\).
For join \(\tau-2.0506724\in(-3,-2)\), its cubic quotient modulo degree four lies in direction \((-3,1)\).
For the tail lift, \((p_5+3p_6)\cdot(\tau-j)_+^{q+1}=[-6(\tau+2)^{q+1}+30(\tau+1)^{q+1}]/720\) for \(-1<\tau<0\).
This vanishes at \(\tau=(2-a)/(a-1)\simeq-0.04289\), \(a=5^{1/(q+1)}\). Both functions remain independent between nodes.
Consequently no uniformly bounded linear seven-node reconstruction can reproduce both exact lifts over the allowed phases.
The 401 geometry gives a scaled determinant of \(0.0743\). At the earlier 801 sphere spacing the cuts are \(4.10h\) apart and the lone overlap gives \(0.591\).
The first omitted tail term \(d_+^{q+2}\) gives a point-slope defect about 128 times larger at 401, including the spacing factor \(2^{q+1}\).
This is a conditioning effect in the primal reconstruction. Completeness of the row tests alone cannot control it.

[M] Both final scratch variants share the changed reconstruction across the weak return, geometric lower terms and metric-linear stress.
The first retains the tail lift under the \(1/4\) determinant cutoff. The second keeps the dominant singular direction of the two column-normalized lifts.

| [M] 401 variant | Im × 10⁹ | \(\Delta\mathrm{Re}/s_0\) | \(\Delta\mathrm{Im}/s_0\) |
|---|---:|---:|---:|
| Bounded tail lift | +14.537000 | +6.346e−8 | +8.813e−9 |
| Dominant direction of both lifts | −77.307026 | +5.038e−7 | −2.885e−8 |

[M] Both miss the native sphere bar \(|\mathrm{Im}|<6.953306\times10^{-9}\). The first gains \(+284.331\) over the replay, \(+26.457\) beyond the frozen weak correction.
The second changes the weak contribution from \(-291.816\) to \(-156.505\), the geometry from \(-90.099\) to \(+5.509\), and normalization from \(+148.002\) to \(+111.234\).
Its secant is \(-70.354\) against a polished increment of \(-70.354\). This refutes the forecast that retaining the resolved direction recovers a width of order five.
The two 401 failures ended the pole runs. The earlier 801 widths \(+0.409\) and \(+1.348\) describe the replayed scheme at b89bfb6.

[D] The rank obstruction concerns uniformity across cut phases and unresolved cut separations on the fixed stencil. As \(h\to0\) at fixed
nonzero physical separation, the lift supports eventually separate. Matching the differentiated baryon constraint can remove a separate error,
but it supplies no missing nodal information to this exact fit. The two bounded variants give no evidence that this completion alone would meet the width bar.

[C] Keep the translated tests and a bounded polynomial \(I_h\). Obtain the leading primitive \(T\) from the coefficients of the split normalized
stress and differentiated constraint in the existing EOS product moments, and add \(T-I_hT\) to the cell reconstruction.
Use the existing \(C^1\) blend. The correction is zero at every metric node, hence its second-derivative moment vanishes exactly.
Use the metric- and displacement-linear pieces of the same correction on both sides of the Schur reduction, including the weak return.
This removes the cut-phase divisor and requires no new receiver, unknown, or EOS. Its pole accuracy and spherical intertwining remain unverified.
The cheapest discriminating check would hold the native 401 trial and metric fixed and evaluate the cut slope and the combined adjoint work.

[M] Reuse search and replay commands are in the archive. The highest observed RSS was 2.31 GiB with zero swapouts.
The additional double-lift algebra check is in the existing Wolfram dispatcher and is pending dispatcher execution.

## 2026-11-28 · EOS moment amplitudes on b12811f

[D] Write \(c=c_s^2\), \(R=\mathfrak h n/c\), and \(H\) for enthalpy above the floor. On each ray the tail rule supplies
\(\rho_*=\lim_{s\uparrow s_*} R/(s_*-s)^{q-1}\). If \(G_*\) is the displacement stress per unit \(R\), the tail amplitude is
\(\rho_*G_*/[a_*\eta_*q(q+1)]\). The metric-linear stress starts at order \(d^q\) and contributes no leading tail lift.
At the join use the first full cached enthalpy leaf for \(R_{H,\mathrm{in}}\), and the analytic tail derivative
\(R_{H,\mathrm{out}}=R_j[2+(q-1)e^{H_j}/\operatorname{expm1}(H_j)]\).
With matched first derivatives of \(\mathfrak h n\), \([\partial_s c]=-c_j H_s[R_H]/R_j\), where brackets are outward minus inward.
Multiply the full stress derivative in \(c\) by \([\partial_s c]/(6a_j\eta_j)\) for the cubic. Its metric factor cancels \(\eta_j\).
Differentiate rows 3, 4 and 7 using the same local inverse with RHS \((n\,\nabla\log u^t\cdot\xi/c^2,\,0,\,\mathfrak h\,\delta n)\).

[D] The EOS leaf width, \(R_j>0\), and the nondegenerate principal and fluid inverse bound the amplitudes for this EOS and regular backgrounds.
The radial separation and cut fractions never enter a divisor. The join metric value uses the two bracketing native nodes with convex weights.
For each power \(T\) use the existing \(C^1\) blend of \(T-I_hT\) over active stencils on the native cells, with \(I_h\) the bounded polynomial.
Then \(\|\delta U\|_\infty+h\|\delta U_s\|_\infty\le C(h^{q+1}|P_*|+h^3|P_j|)\), uniform as phases vary and the supports overlap.
The corresponding second-derivative moment vanishes by integration by parts because each primitive correction vanishes at the nodes.
Writing \(\delta U=\Psi(P_uu+P_xx)\), the lower metric action adds \(L\Psi P_u\) to \(A\) and subtracts \(L\Psi P_x\) from \(B\).
The weak return \(Q\) adds \(Q\Psi P_u\) to \(C\) and \(Q\Psi P_x\) to \(D\). Angular blocks use the bubble of each source ray.
This matches the radial principal of the discrete split. The pointwise baryon elimination and the outgoing closure remain those of the replay.

[M] Registered Im × \(10^9\) forecasts for 401 sphere, 801 sphere, and 801 at \(\chi=0.025\) are \(+12,+0.5,+1.2\).
The coarse sign and scale use the earlier \(+14.5\) bounded tail result with an \(O(1\text{–}10)\) join correction.
The other signed estimates use the better conditioned 801 results. No spherical width bound follows from the amplitude estimate.

[M] First pole, 401 sphere, MPA1_SR, GREEN_CELL, \(8\) rays, \((8,3)\), equilibrium residual \(2.54\times10^{-13}\).
All rays have a join-to-surface distance of 2.05067 cells and a surface phase \(2.00\times10^{-7}\) from a node.
The native pole is \(2.4385115385999607-6.953305553\times10^{-9}i\).
The EOS-amplitude pole is \(2.4385117643733092+7.429986370\times10^{-9}i\), with reduced residual \(1.48\times10^{-16}\).
Its absolute width exceeds native by \(0.476680817\times10^{-9}\), or 6.86%. The fractional Re and Im changes on the native Re scale are \(+9.259\times10^{-8}\) and \(+5.898\times10^{-9}\).

[M] Evaluate the preceding secant at the native pole, using the same trial transform and \(z=A_1^{-\dagger}C_1^\dagger y\).
Im work in \(10^{-9}\) units from deposition, in-moment normalization, lower geometry and regular metric-linear stress is
\(-28.48798,+111.94783,+1.38789,-0.57013\), respectively. The last metric terms, primitive load and join-linear metric action, add \(-27.25025,+0.00020\).
This leaves metric work \(+57.02756\). The weak return contributes \(-234.20534\), including the metric-dependent join bubble in \(C_1\).
The displacement-dependent primitive in \(D_1\) contributes \(+191.56090\), leaving weak work \(-42.64444\).
Normalization contributes \(+122.93404\) within six cells of a cut and \(-10.98621\) farther inside. The summed metric term retains a large cut contribution.
The net adjoint shift is \(+14.38312348\) against the measured \(+14.38329192\), a closure error of 0.00117% of the shift and 0.0353% of the width excess.
The unsplit reduced action gives \(+14.38322928\). These are terms at the native pole with a common final inverse and dual.
The source and lower work are in `displacement_metric_moments` (scratch line 1164) and `apply_metric_primitives` (1283).
The two weak contributions come from `displacement_projection_matrix` (1374), extending the existing [weak return](../../src/qnm/quasiradial/displacement_qnm_mod.f90#L833).

[C] Bounded amplitudes remove the large negative 401 width of the nodal fit. The coarse result refutes their sufficiency for improving on native with this shared reconstruction and retained fluid elimination.
Most of the weak-return defect cancels, but the remaining weak work falls short of cancelling the positive metric work at the tolerance required by the coarse bar.
The secant identifies the work of the implemented operator. It gives no separate estimate for a change to the pointwise baryon equation.
The 401 bar stopped this route. The 801 forecasts remain untested on the EOS-amplitude scheme, and there was no further fit.

[M] Reuse search, exact replay and logs are in the archive. The locked 401 solve took 23.11 s and 2.23 GiB peak RSS with zero swapouts.
The schedule lane held the lock during build queuing. No timed suite jobs overlapped. The Wolfram extension is pending dispatcher execution.
[Evidence and replay](im_remedy_evidence.tar.zst) · [MD5](im_remedy_evidence.md5) · [Symbolic dispatcher](../../wolfram/im_remedy/run_all.sh).
