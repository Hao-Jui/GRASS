# Single bilinear form on the 801-node sphere

_2026-11-26 · MPA1_SR at central density 8.6622797046284025e14 g cm⁻³ · base `8e616fc7` · REFUTED._

## Spherical action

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
\(U_m^\dagger\operatorname{Im}_H(Q_{\rm out})U_m\). The identity requires an invertible metric block. [Vacuum monopole](https://arxiv.org/abs/gr-qc/0502028)

## Verified corrections

| Identity | Identity and correction |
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
the centre and leaves the natural load correct to its stated order. The same rule applies in every element. Pair the temporal and radial phase-squared terms
before the far-end cancellation. The mapped carrier adds \( -r_e^2/r^2\) to the null coefficient.

An exact TOV solution and its displaced conserved stress give the subsidiary equation
\(\Box C_b+R_b{}^a C_a=0\). A Lorenz-compatible physical F solution embeds in the
gauge-fixed pencil and is a reduced (Schur) zero where \(A\) is invertible. Regular,
outgoing residual vectors can solve the same vector wave equation and generate \(C_b=0\)
pure-gauge states. The reduced determinant is meromorphic at metric-block singularities.
Use \(C_t,C_r\), metric-solve conditioning, and the nonzero gauge-invariant material
\(\Delta R=h_{\theta\theta}/(2R)+R'\xi\) to distinguish the nodeless F from gauge roots.
Use the coordinate displacement node count as well. The constraint residuals and
boundary work are measured below. [GRASS gauge diagnostics](../../src/qnm/qnm_tensor_grid_mod.f90#L904)

All five scripts exited 0 and printed PASS on every check. The dispatcher ran one kernel at
a time through its watchdog with a 6 GiB cap. Observed peak tree RSS was 264 MiB in A(c).
[Runner](../../wolfram/bilinear_l0/run_all.sh) · [Logs](../../wolfram/bilinear_l0/logs/)

## Discrete experiment

Use 400 quadratic elements with two native cells per element. P2 is the lowest degree
that uses the intervening native node in each element and gives curvature to the envelope.
Use eight Gauss points per native cell, splitting at the stellar surface. The wet material rule
integrates \((s_* - s)^q\) times degree-seven polynomials, with \(q=1/(\Gamma_{\rm tail}-1)\).
Its constant weighted moment passed to relative \(10^{-12}\) in every case. The geometry
uses ordinary Gauss. The same compactified mesh is used on every donor, with the exact TOV
isotropic radius and mass on T. The archived TOV profile is mapped with Hermite values and
analytic TOV jets. G uses the cell-rule evaluator and the native central enthalpy normalisation.

| B0 on N, order 8 | Value |
|---|---:|
| Mesh and radial lapse/spatial metric jets vs production at native nodes | 0 exactly |
| Cowling F, prototype | 3.603756849501631 |
| Cowling F, production | 3.603756712465936 |
| Frequency gap | +1.37036e−7 |
| Relative Gram gap after angular normalisation | 1.13530e−9 |

The smooth-TOV continuum Cowling stiffnesses differ by a total derivative with zero endpoint
term. This comparison uses the same trial family with independent quadratures and off-shell
nodal jets, so agreement is expected within those errors. B0 exited with floating-point
status flags and finite reported values. The first coupled T8 run found a
remote spurious root. A QZ dump showed that no eigenvalue was near zero at the F seed.
The pressure and energy units in the TOV EOS callback had been reversed. Restoring
the archived conversion recovered the nodeless F. [Evidence and diagnostic replay](bilinear_l0_falsifier_evidence.tar.zst)

| B1 at \(\omega=2.4385\) | Volume AH | Transfer \(C-B(\bar\omega)^\dagger\) | Schur AH minus boundary |
|---|---:|---:|---:|
| N8 | 2.43e−18 | 0 | 1.44e−15 |
| G8 | 5.96e−18 | 0 | 1.35e−15 |
| T8 | 6.59e−18 | 0 | 1.24e−15 |
| T12 | 1.73e−17 | 0 | 5.72e−16 |

Defects use relative Frobenius norms. Each mixed leg evaluates its signed jets independently.
Boundary work uses the solved metric response.

| B2 and B5 | Re \(\omega\) | Im × \(10^9\) | Reduced residual | \(\xi,\Delta R\) nodes | Pole s | Process s | RSS MiB |
|---|---:|---:|---:|---:|---:|---:|---:|
| N8 F | 2.438511839824856 | −11.3487 | 3.22e−16 | 0, 0 | 0.0407 | 1.132 | 98.16 |
| G8 F | 2.438511901270209 | −19.7456 | 1.21e−15 | 0, 0 | 0.0401 | 1.740 | 110.50 |
| T8 F | 2.438511940925907 | −17.1475 | 5.69e−16 | 0, 0 | 0.0394 | 1.234 | 98.19 |
| T12 F | 2.438507750933877 | −17.0667 | 3.86e−16 | 0, 0 | 0.0381 | 1.132 | 103.25 |
| T8 H1 | 5.630836489491561 | −7.7850 | 1.16e−15 | 1, 1 | 0.0261 | 1.132 | 98.30 |

All F poles have \(\max|\Delta R|/\max|\xi|\simeq0.961\), metric rcond \(1.31\times10^{-9}\),
and weighted orthonormal-frame constraint ratios \(C_t\simeq2.75\times10^{-6}\) and
\(C_r=2.41\times10^{-5}\) at order 8, \(5.28\times10^{-6}\) on T12.
The T12 Re gaps are \(+5.18\times10^{-8}\) to GRASS 1601 and \(+1.63\times10^{-6}\) to
OscillationTub. The T8 gaps are \(+4.24\times10^{-6}\) and \(+5.82\times10^{-6}\).
RSS and process wall include the donor and assembly. Pole wall includes Müller and the
final diagnostics. Native library build peak was 850 MiB across two workers. Zero swapout pages
in the monitored Part B jobs. [TSV](bilinear_l0_falsifier.tsv)

| B3 and B4, exact to nodal lapse gradient, Im × \(10^9\) | Measured | First-order prediction |
|---|---:|---:|
| B3 paired, last eight cells | +0.06265 | |
| B4 one occurrence in \(B\) only | +0.04229 | +0.04178 |

B3 holds the geometric metric block fixed and substitutes the nodal lapse gradient at the
same physical radii in the shared material Hessian. In the nodal-to-exact direction the
shift is −0.06265 versus production's −121. B4 substitutes that gradient only in
\((a l_k)'/a\). The complex left/right prediction uses a centred pencil derivative, step
\(10^{-4}\), and differs from the observed Im shift by 1.22%.

**REFUTED.** The falsifier was two T widths above 2 with B1 below \(10^{-12}\). Both
T widths exceed 17 despite closure of the Schur boundary-work identity and the paired
gradient check. The experiment uses one metric mesh and the specified asymptotic outgoing
load. It leaves the source of the remaining width, metric convergence, residual gauge
pole locations and rotating stars untested.

A production version would replace the collocated geometry and outgoing rows at
qnm_tensor_grid_mod.f90:301,738 and the stress deposition, surface moments, weak Euler
projection and kinetic assembly used by displacement_qnm_mod.f90:920,1024,1036,1127.
The displacement evaluator is called by the direct solver at displacement_qnm_mod.f90:1529
and by the survey at displacement_qnm_mod.f90:1651,1684. The application survey dispatch
is analysis_mod.f90:384. Spherical output calls the Dirac route at analysis_mod.f90:380.

The archive contains the scratch assembly, replay recipes, raw logs and reuse.tsv with every routine, search and nearest body. Geometry, EOS, radial trials,
fitted moments, block LU, QZ and Müller reuse native or archived bodies.
[Archive](bilinear_l0_falsifier_evidence.tar.zst) · [MD5](bilinear_l0_falsifier_evidence.md5)
