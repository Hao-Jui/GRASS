# Single bilinear form on the 801-node sphere

_2026-11-26 · MPA1_SR at central density 8.6622797046284025e14 g cm⁻³ · base `8e616fc7` · Part A awaiting Wolfram · Part B unmeasured._

---

## 📐 Spherical action

Use the GRASS isotropic radius \(r=r_e s/(1-s)\) and \(\lambda=i\omega\).
The static metric is \(g=-a^2dt^2+b^2dr^2+R^2d\Omega^2\), with \(a=e^{(\gamma+\rho)/2}\),
\(b=e^\alpha\), \(R=rb\), and radial density \(V=abR^2\).
The coordinate perturbation has \(h_{tt},h_{tr},h_{rr},h_{\theta\theta}\) and
\(h_{\varphi\varphi}=\sin^2\theta\,h_{\theta\theta}\). Use the spherical radial frame with angular
coefficient \(h_{\theta\theta}/r^2\), obtained by expressing the cylindrical frame in the
radial/tangential directions. The fluid variable is the coordinate displacement \(\xi=\xi^r\).
[Background](../../src/perturbation/stationary_metric_mod.f90#L130) · [Frame and phase](../../src/qnm/qnm_tensor_grid_mod.f90#L67)

Write \((k,\eta)\) for the signed-frequency test fields and \((h,\xi)\) for the trial fields.
The bilinear notation below incorporates the opposite time sign on the test.
The physical test and trial metric carriers are \(\chi(s;-\omega)\) and \(\chi(s;\omega)\),
where \(\chi=(1-s)e^{-i\omega\phi}\), \(\phi=r+2M\log(1+r/r_e)\).
At complex \(\omega\) conjugate test coefficients only. The matrix continuation uses \(-\omega\)
in the test carrier, and on the real axis it gives the usual sesquilinear pairing.
The radial integrals below use \(dr=r_e(1-s)^{-2}ds\).

For \(C_b[h]=\nabla^a(h_{ab}-g_{ab}\operatorname{tr}_g h/2)\), the gauge term in the action is
\(-\int\sqrt{-g}\,C^2/(32\pi)\). With \(D(k,h)=k^{ab}h_{ab}-(\operatorname{tr}k)(\operatorname{tr}h)/2\), the metric Hessian is

\[
Q_g=-\frac18\int V\,[D(\nabla_c k,\nabla^c h)+2k^{ab}\mathcal K_{ab}(h)]\,dr,
\]
\[
\mathcal K_{ab}
=-R_{acbd}h^{cd}-R_{(a}{}^c h_{b)c}+\tfrac12\mathcal R h_{ab}
+\tfrac12 g_{ab}R_{cd}h^{cd}+\tfrac12 R_{ab}\operatorname{tr}h
-\tfrac14 g_{ab}\mathcal R\operatorname{tr}h.
\]

Here \(\mathcal R\) is the Ricci scalar. Varying \(\sqrt{-g}G^{ab}\) adds
\(\tfrac12(\operatorname{tr}h)G_{ab}-2h_{(a}{}^cG_{b)c}\) to \(\delta G_{ab}\) in the
background-lowered equation. Use the full term on all donors. Combining the gravitational and
matter variations on TOV yields the trace reverse of
\(\delta R_{ab}-\nabla_{(a}C_{b)}-8\pi\delta(T_{ab}-g_{ab}T/2)=0\).
Taking the matter displacement variation gives the linearised radial Euler equation.
The opposite sign on a complex test time derivative arises from \(e^{-i\omega t}\).
[GRASS reduced rows](../../src/qnm/qnm_metric_rows_mod.f90#L55)

On the reference star use the affine material map \(r\mapsto r+\xi(t,r)\). The proper time
rate \(L\) is the square root of minus the pulled-back \(tt\) component. The volume density
\(V_{\rm pb}\) includes the radial map Jacobian. The advected number gives
\(n/n_0=(L/a)/(V_{\rm pb}/V)\). For differences \(v_1=\delta V_{\rm pb}/V\), \(l_1=\delta L/a\)
and indexed mixed derivatives,
\[
Q_m=4\pi\int_0^{r_*} V\,[p v_{12}-(e+p)\{l_{12}+c_s^2(l_1-v_1)(l_2-v_2)\}]\,dr.
\]
Put \(v_h=\operatorname{tr}h/2\), \(l_h=-h_{tt}/(2a^2)\), and analogously for \(k\).
For the trial, \(v_2=v_h+\xi'+V'\xi/V\), \(l_2=l_h+a'\xi/a\). Index 1 uses the test pair.
The mixed derivatives are
\[
\begin{aligned}
v_{12}&=v_k v_h-\tfrac12\operatorname{tr}(g^{-1}kg^{-1}h)
 +[\eta(V v_h)'+\xi(V v_k)'+V''\eta\xi]/V\\
&\quad+\eta'(v_h+V'\xi/V)+\xi'(v_k+V'\eta/V),\\
l_{12}&=-l_k l_h+[\eta(a l_h)'+\xi(a l_k)'+a''\eta\xi]/a\\
&\quad-(h_{tr}\dot\eta+k_{tr}\dot\xi+b^2\dot\eta\dot\xi)/a^2 .
\end{aligned}
\]
A prime is \(d/dr\). For \(U=b'/b+2R'/R\), Eulerian changes have
\(\delta e=-(e+p)(\xi'+U\xi+\gamma^{ab}h_{ab}/2)-\xi e'\) and
\(\delta p=-(e+p)c_s^2(\xi'+U\xi+\gamma^{ab}h_{ab}/2)-\xi p'\),
with \(\gamma^{ab}=g^{ab}+u^a u^b\). The radial Euler row is
\((e+p)[(b^2\ddot\xi+\dot h_{tr})/a^2-(h_{tt}/a^2)'/2]
+(\log a)'(\delta e+\delta p)+\delta p'\).
[Fixed-current action](https://arxiv.org/abs/gr-qc/9407008) · [GRASS number and Euler rows](../../src/neutral/axisymmetric/axisymmetric_fluid_rows_mod.f90#L85)

Use the outgoing action load
\[
Q_{\rm out}=\left.\frac{V}{8 b^2}
   \left[-\frac1{r+r_e}-i\omega\phi'\right]D(k,h)\right|_{\rm SMAX}.
\]
Its sign follows from cancellation of the integration-by-parts endpoint of \(Q_g\)
when \(\nabla_r h\simeq(\chi'/\chi)h\). The residual is \(O((1-s)^2)\) in
the Robin coefficient for a smooth outgoing envelope. There is no TT monopole.
The bulk Hessian is real symmetric in time-domain jets on any real background. If \(L_+\)
and \(L_-\) insert the trial and test harmonic derivatives and carriers, \(L_-(\omega)=
\overline{L_+(\bar\omega)}\), giving interior reciprocity. At real \(\omega\), with
\(U_m=-A^{-1}B\), the anti-Hermitian part of \(S=D-C A^{-1}B\) equals
\(U_m^\dagger\operatorname{Im}_H(Q_{\rm out})U_m\). This statement concerns discrete work
and requires an invertible metric block. [Vacuum monopole](https://arxiv.org/abs/gr-qc/0502028)

## 🔍 Corrections and checks queued

| Identity | Discriminating check |
|---|---|
| A(a), Euler–Lagrange | Compare the corrected Hessian with independent Christoffel/Ricci variation and stress/Euler rows. The original metric potential misses \(4\pi(e+p)h_{tr}\) in its \(tr\) entry on TOV. Keep the full affine pullback Hessian for off-shell donors. |
| A(b), volume and boundary work | Test both signs of the analytic carrier, off-shell Hessian symmetry and the Schur work identity. A deliberately unpaired coupling must break that identity. The metric-only volume is quadratic in \(\omega\). Mixed entries retain the carrier phase on the star. |
| A(c), surface weights | Only \(p,e+p,(e+p)c_s^2\) multiply the weak matter kernels. Their powers are \(q+1,q,q+1\) for \(q>0\). Strong Eulerian density can still contain \(d^{q-1}\). Schwarzschild Weyl curvature survives the material surface, so the geometric Hessian uses ordinary Gauss on wet and dry panels. |
| A(d), far end | The \(\omega^2\) principal pair uses \(g^{tt}+g^{rr}(\phi')^2=-(7M^2/2+4Mr_e)/r^2+O(r^{-3})\). The paired measure \(V|\chi|^2 dr\) grows as \(r_e^3(1-s)^{-2}ds\). Radial and time connection terms in the radial frame are \(O(r^{-2})\), angular-gradient products \(O(r^{-2})\), and vacuum curvature \(O(r^{-3})\). The outgoing Robin is asymptotic at the finite node. An exact flat outgoing radial vector gives a nonzero \(O(r^{-2})\) mismatch. |
| A(e), centre | Smooth scalar fields have even physical profiles. The original factored scalar obeys \(u_s(0)=[1+i\omega(r_e+2M)]u(0)\). Test a global mapped basis with even scalar shapes, \(h_{tr}=O(r)\), \(h_{rr}-h_{\theta\theta}/r^2=O(r^2)\), and vanishing centre flux. |

For the mapped basis take \(r_c=\sqrt{r^2+r_e^2}\) and \(x=1-r_e/r_c\).
On the same radial nodes interpolate four amplitudes by \(C^0\) quadratic Lagrange elements
in \(x\). Multiply the vector and anisotropic tensor amplitudes by \(r/r_c\) and \((r/r_c)^2\).
The common physical carrier is \(\chi_c=(r_e/r_c)e^{-i\omega\phi(r_c)}=\chi J\), with
\(J\to1\) at the outer end. This global envelope factor supplies smooth Cartesian fields at
the centre and leaves the natural load correct to its stated order. The same rule applies in
every element. In compactified quadrature pair the temporal and radial phase-squared terms
before evaluating the cancellation at the far end.

An exact TOV solution and its displaced conserved stress give the subsidiary equation
\(\Box C_b+R_b{}^a C_a=0\). A Lorenz-compatible physical F solution embeds in the
gauge-fixed pencil and is a reduced (Schur) zero where \(A\) is invertible. Regular,
outgoing residual vectors can solve the same vector wave equation and generate \(C_b=0\)
pure-gauge states. The reduced determinant is meromorphic at metric-block singularities.
Use \(C_t,C_r\), metric-solve conditioning, and the nonzero gauge-invariant material
\(\Delta R=h_{\theta\theta}/(2R)+R'\xi\) to distinguish the nodeless F from gauge roots.
Report the production coordinate node count as well. Small constraint residuals and
boundary work are hypotheses for Part B. [GRASS gauge diagnostics](../../src/qnm/qnm_tensor_grid_mod.f90#L904)

## 🧪 Prototype sequence and reuse

1. Run the five checks through [the dispatcher runner](../../wolfram/bilinear_l0/run_all.sh).
   Logs go to `build-test/bilinear_l0/wolfram/`. Run no metric prototype before Part A clears.
2. B0 uses the archived cell-rule donor with `SDIV=801` and receiver stride 1.
   Demand exact N nodal parity with native grid jets. Report the production Cowling gap on
   the same radial order. On smooth TOV the two continuum Cowling stiffnesses differ by a
   total derivative and the masses agree. Native quadrature and the off-shell nodal supply
   can differ, so check those inputs before interpreting a root discrepancy.
3. B1 computes interior, transfer and Schur defects independently from the two assembled
   legs at real \(\omega=2.4385\). Use Frobenius norms of their parent blocks or pencil.
   B2 uses N/G/T at order 8 and T at 12, extracting just the \(k=0\) trial family.
4. B3 changes the lapse gradient in the shared material kernel over the last eight wet
   cells, with the metric geometry and all other raw background jets fixed, parallel to the
   native source/return gradient intervention. B4 changes one occurrence in \(B\) only and
   compares the re-polished Im shift with the baseline left/right derivative prediction.
   B5 reports real reference gaps, per-pole wall/RSS and one H1 on T at order 8.
5. Record B0–B5 and the decision, with a source-only replay archive and TSV. Planned resource
   class is below 1 GiB per job. For 3204 metric coefficients the band, metric RHS
   and response arrays are tens of MiB. Meter the scratch build and first pole process
   separately, build with the suite PID lock and two workers, and compare swapout counters.

Reuse search before adding a kernel used `rg -n 'make_trial_functions|fitted_panel_rule|surface_power_moments|prepare_point_geometry|solve_block_system|muller_qnm_root|linearized_ricci' src`
and `tar -tf` / `tar -xOf` on the Green and mapped TOV evidence. The closest bodies are
the native geometry and strong Ricci rows, which provide geometry and independent diagnostics.
The proposed local Hessian is a first-derivative symmetric contraction and has no equivalent
body in those strong rows. No Fortran procedures have been added.
[Grid and fitted rule](../../src/perturbation/perturbation_grid_mod.f90#L183) ·
[Lagrange weights](../../src/tool/toolkit_mod.f90#L820) ·
[Trials](../../src/perturbation/trial_functions_mod.f90#L118) ·
[Block solve](../../src/perturbation/perturbation_grid_mod.f90#L679) ·
[Müller and eigenvectors](../../src/qnm/qnm_mode_mod.f90#L261) ·
[Green evidence](../core/green_jets_evidence.tar.zst) · [TOV map evidence](qnm_m0_im_residual_evidence.tar.zst)

A rotating production rewrite would replace the geometric rows, stress deposition and
Euler projection reached from the displacement evaluator. Current spherical output instead
dispatches to the Dirac monopole solver. Keep the two callers distinct when assessing scope.
[Displacement evaluator](../../src/qnm/quasiradial/displacement_qnm_mod.f90#L920) ·
[Production entry points](../../src/core/analysis_mod.f90#L379)
