# Differential rotation in full-metric IL

2026-11-28 · GRASS `945961f` · derivation and design. [D] Derived with the symbolic checks cited below or by a direct consequence of those identities. [C] Claim, proposed design, or unresolved extension. [A] Assumption.

## Cold circular fluid and the Lorenz source

[A] An exact stationary axisymmetric GR equilibrium with circular flow, cold isentropic barotrope, $H=e+p>0$, $c_s^2=dp/de>0$ in the open fluid, and no phase interfaces. Work at fixed $m$ with $e^{-i\omega t+im\phi}$, $\sigma=\omega-m\Omega(r,\theta)$, $s=-\gamma\sigma$, $\gamma=u^t$. GRASS uses $\lambda=-i\omega=i\omega_{\rm code}$, so $\omega_{\rm code}=-\omega$. Growth means $\operatorname{Im}\omega>0$. The neutral point $\omega=0$ is outside IL; use one solver per $m$ and read the imaginary part from its complex pole. [`potential_qnm_mod.f90:887`](../../src/qnm/potential/potential_qnm_mod.f90#L887)

[D] Write $u=\gamma(t+\Omega\phi)$, $q=g+u\otimes u$ with indices placed by $g$, $j=\gamma u_\phi$, and $V=\delta U=\delta p/H$. The equilibrium Euler equation (IL3) gives

$$
 dp/H=d\ln\gamma-j\,d\Omega=-a,\qquad dj\wedge d\Omega=0,\qquad
 \partial_bu_a=(\partial_bg_{ac})u^c+u_a\partial_b\ln\gamma+\gamma g_{a\phi}\partial_b\Omega .
$$

Subtract the connection to obtain $\nabla_bu_a$. `circular_velocity` returns $d\ln\gamma|_\Omega=dp/H$, the metric jet at fixed local $\Omega$. The total jet adds $j\,d\Omega$. Thus its output still supplies the acceleration term and pressure gradient. [`stationary_metric_mod.f90:118–128`](../../src/perturbation/stationary_metric_mod.f90#L118)

[D] Linearise $H a_b+q_b{}^a\nabla_a p=0$. Normalisation gives $v^a=q^a{}_b\delta u^b$ and $\delta u^a=v^a+u^a h_{uu}/2$, with $h_{uu}=h_{ab}u^au^b$. The cold EOS gives $\delta e=HV/c_s^2$. Substituting $\delta p=HV$ cancels the extra pressure-gradient term against the perturbed enthalpy times the background acceleration. With $W_b=\nabla_b V-F_b$, IL9–20 become

$$
 \begin{aligned}
 F_a&=q_a{}^b[-u^c\nabla_c(h_{bd}u^d)+\tfrac12u^cu^d\nabla_b h_{cd}]-h_{uu}a_a,\\
 iM_{ab}v^b&=-q_a{}^bW_b,\qquad M_{ab}=(Q^{-1})_{ab}=s q_{ab}-2i q_b{}^c\nabla_cu_a+i\gamma(q\phi)_a\nabla_b\Omega,\\
 v^a&=iQ^{ab}W_b,\qquad \xi^a=\frac1s\left[q^a{}_c-\frac{i\gamma}{s}(q\phi)^a\nabla_c\Omega\right] Q^{cb}W_b .
 \end{aligned}
$$

Here $Q$ inverts $M$ on $u^\perp$. In the displacement gauge $u\cdot\xi=0$, the Lie derivative gives $v=is\xi-\gamma(q\phi)(d\Omega\cdot\xi)$. Its rank-one shear has square zero because $\phi\cdot d\Omega=u\cdot d\Omega=0$. The metric force uses $h_{ab}$ and its first jets. Its velocity-derivative contraction is along $u$, where $u^c\partial_c\Omega=0$. [IL92 §§II–III](https://articles.adsabs.harvard.edu/pdf/1992ApJ...389..392I) · [GRASS IL92 checks](il92_full_gr.md)

[D] IL8–34 already allow differential rotation. The cold reduction sets the Schwarzschild discriminant to zero independently of rotation. The rigid specialisation sets $d\Omega=0$ in the velocity derivative, IL15 and IL20, then uses $w=2O$ in IL21–26 and a spatially constant corotation frequency in the assembled pencil. Using the fixed-$\Omega$ log jet as the total jet and taking $\kappa^2=w^2$ are rigid steps in GRASS. All the conservation and Einstein rows can retain the metric perturbations.

[D] Lowering the perturbed velocity gives $\delta u_a=g_{ab}\delta u^b+h_{ab}u^b$, hence

$$
 \delta T_{ab}=(\delta e+\delta p)u_a u_b+H(\delta u_a u_b+u_a\delta u_b)+\delta p\,g_{ab}+p h_{ab}.
$$

The matter source on the right of $\delta R_{ab}-\nabla_{(a}C_{b)}$ is $8\pi[\delta T_{ab}+(\delta e-3\delta p)g_{ab}/2+(e-3p)h_{ab}/2]$, with $C_b=\nabla^a\bar h_{ab}$. `trace_reversed_stress` already computes it. [C] Preserve the common Lorenz transmission, subsidiary constraints and residual gauge quotient subject to the existing global attainment/range conditions. [`stationary_metric_mod.f90:461`](../../src/perturbation/stationary_metric_mod.f90#L461) · [Einstein source](fullgr_einstein_2.md#L16) · [Lorenz design](fullgr_design.md#L60)

## Inverse, rotation laws and admission

[D] Let $\varpi^2=g_{t\phi}^2-g_{tt}g_{\phi\phi}$, $\hat\phi=q\phi/(\gamma\varpi)$, $B=\gamma^2\varpi$, and $\epsilon_\perp^{ab}=\epsilon^{abcd}\hat\phi_c u_d$. In regular rest frames the IL vorticity and rotation vectors obey

$$
 w^a=\epsilon^{abcd}u_b\nabla_cu_d,\quad 2O^a=\gamma\epsilon^{abcd}u_b(\nabla_ct_d+\Omega\nabla_c\phi_d),\quad
 w-2O=B\epsilon_\perp d\Omega,\quad w=B^{-1}\epsilon_\perp(dj-j^2d\Omega).
$$

Because $dj\wedge d\Omega=0$, the displayed vectors $w,2O$ are collinear (IL33), allowing either to vanish. In an orthonormal rest frame $(x,y,\hat\phi)$ with $x$ along the shear gradient when nonzero and $\epsilon_\perp^{xy}=1$, put $c=\kappa^2=2O_yw_y=2O\cdot w$, a signed squared epicyclic frequency. Then

$$
 M=\begin{pmatrix}s&0&-2iO_y\\0&s&0\\iw_y&0&s\end{pmatrix},\qquad \det M=D_f=s(s^2-c),\qquad
 Q=\begin{pmatrix}s/(s^2-c)&0&2iO_y/(s^2-c)\\0&1/s&0\\-iw_y/(s^2-c)&0&s/(s^2-c)\end{pmatrix}.
$$

At rigid points choose $y$ along the common vorticity axis when it exists. The production tensor numerator already has this inverse's form with $O,w$ supplied separately. [`potential_closure_mod.f90:78–132`](../../src/qnm/potential/potential_closure_mod.f90#L78)

[D] Write $G_j=dj-j^2d\Omega$. The cold relativistic Rayleigh discriminant is $c=G_j\cdot(G_j-B^2d\Omega)/B^2$. Here $G_j=(1+\Omega j)^2d\ell$ for $\ell=-u_\phi/u_t=j/(1+\Omega j)$ where defined. For either shipped differential law write $\Omega=f(j)$ on its local branch. Then

$$
 c=\frac{|dj|^2}{B^2}(1-j^2 f')(1-(j^2+B^2)f').
$$

This is the aligned angular-momentum part of a Solberg–Høiland criterion, with the buoyancy term absent for the cold barotrope. It fixes the local IL sign. [C] A global hydrodynamic stability criterion needs the equilibrium and domain. Expressions with $B$ in the denominator are evaluated off axis and extended by the regular frame limit.

| Rotation law | [D] Local discriminant and frequency range prescription |
|---|---|
| `uniform` | $c=w\cdot w\ge0$. The real union is centred on $m\Omega$ with half width $\sup\sqrt{c}/\gamma$. |
| `const_j` | The shipped $j$-constant law has $j\propto(\Omega_c-\Omega)$ at finite positive law length, so $f'<0$, $c\ge0$. Use the extremal local real endpoints below. Exact Newtonian constant specific momentum is the separate limit $w=c=0$. [`rotational_law_mod.f90:30–38,89–106`](../../src/theory/rotational_law_mod.f90#L30) |
| `uryu` | Set $a_j=(j/a)^{p+q}, b_j=(j/b)^p$. Then $f=\Omega_c(1+b_j)/(1+a_j)$ and $f'=f[p b_j/(1+b_j)-(p+q)a_j/(1+a_j)]/j$. At a regular point with $dj\ne0$, $c<0$ iff $1/(j^2+B^2)<f'<1/j^2$ (use the product at $j=0$). Use real endpoints on $c\ge0$, all corotation centres, and vertical segments on $c<0$. A rotation maximum $f'=0$ alone leaves $c=\lvert dj\rvert^2/B^2$. [`rotational_law_mod.f90:63–72`](../../src/theory/rotational_law_mod.f90#L63) |

[D] For a real unit meridional covector $k$, $Q(k,k)=(s^2-c|k_y|^2)/D_f$. Fluid admission at each point is exactly $s^2\notin[\min(0,c),\max(0,c)]$, with margin $\operatorname{dist}(s^2,[\min(0,c),\max(0,c)])/|D_f|$. At $d\Omega\to0$, $w\to 2O$, $c\to w^2$, the displacement shear drops out, the two log jets coalesce, and the full tensor and source recover the production closure. For $c\ge0$ the refusal is equivalent to real $s$ with $s^2\le c$, exactly the production guard including $c=0$. [`potential_closure_mod.f90:65–76,125–131,207–230`](../../src/qnm/potential/potential_closure_mod.f90#L207)

[D] Over a connected closed fluid, corotation frequencies fill the sorted band $m[\inf\Omega,\sup\Omega]$ for $m\ne0$. For $m=0$ there is no nonzero-frequency corotation. The pointwise inverse poles are $m\Omega$ and $m\Omega\pm\sqrt c/\gamma$. The excluded characteristic frequencies fill their connecting segments $m\Omega+t\sqrt c/\gamma$, $-1\le t\le1$. Their union on the real axis is $[\inf(m\Omega-\sqrt{c_+}/\gamma),\sup(m\Omega+\sqrt{c_+}/\gamma)]$, with $c_+=\max(c,0)$, because every real segment meets the range of its centres. On $c<0$ the segments are vertical in the complex plane. A nonreal QNM frequency clears every fluid point for $c\ge0$ and otherwise clears only outside the union of vertical segments. Surface and metric-block conditions still apply. [C] These are local candidate continuous-spectrum ranges. Membership and matching in the global coupled problem remain open.

[D] Where $c\ne0$ the three inverse poles are simple with rank-one residues. At $s\ne0,\ s^2=c$, a transverse crossing yields a simple pole in the reduced flux and can yield a double pole when the divergence differentiates the denominator. Finite velocity across that layer requires the source to annihilate the corresponding left null vector of $M$ at the crossing. At $c=0$, $N=M-sI$ has $N^2=0$ and $Q=I/s-N/s^2$. One surviving rotation vector gives the double pole. With both zero the inverse is $I/s$. A finite inverse away from the poles still permits meridional real-null directions inside the characteristic set.

## Weak form, critical layers and surface

[D] With $P^a=H Q^{ab}W_b$, the cold energy equation is $R_{30}=\nabla_a P^a-(\partial_a p/H)P^a+s HV/c_s^2+sH q^{ab}h_{ab}/2=0$. Use $J=\sqrt{-g}$ in the chosen meridional coordinates $z^A$. Integrate only the meridional divergence by parts, taking zero regular flux at the axis, centre and zero-density surface. The same test $f$ gives

$$
 \int J\,\left\{\bar f[\lambda P^t+im P^\phi-(\partial_a p/H)P^a+sHV/c_s^2+sH q^{ab}h_{ab}/2]-\partial_A\bar f\,P^A\right\}\,d^2z=0 .
$$

Shear is already inside $P$ and the local Fourier coefficients. In strong form differentiating the flux uses $\partial_A s=s\partial_A\ln\gamma+\gamma m\,\partial_A\Omega$. The azimuthal derivative along $\hat\phi$ is $iL$ with $BL=\gamma m+s j$. The mixed drift $iL(Q^{A\hat\phi}+Q^{\hat\phi A})=-BL\partial^A\Omega/(s^2-c)$ cancels $Q^{AB}(\partial_Bs/s-\partial_Bp/H)$ in $R_{30}/s$.

[D] On admitted patches, the weighted *Cowling* operator $R_{30}/s$ therefore has divergence coefficient $HQ^{AB}/s$, a real zeroth-order term for real $\omega$, and the usual Green flux. It is formally self-adjoint at real frequency with vanishing Green boundary flux. Its complex continuation is bilinearly reciprocal under the same boundary condition. [C] Keep the unweighted native projection and left eigenvectors. The rigid native matrices already have measured asymmetry, and the outgoing metric boundary problem is non-Hermitian. The pencil depends on inertial $\omega$. Its Doppler shift $\sigma$ varies across the star. [Rigid matrix evidence](il_math_study_2.md#L117)

[C] In the interior joint second-derivative symbol, the metric block keeps its Lorenz principal part. Matter feeds it at first order in $V,h$, while divergence of the metric force couples second derivatives of $h$ into the fluid row. This gives a triangular principal symbol in $(h,V)$, with the signed scalar test on the fluid diagonal. Metric boundary solvability and the global gauge range remain independent checks.

[A] For a simple interior corotation layer use orthogonal coordinates adapted to $\Omega$'s level sets, $x=0$ on the layer, $y$ tangential, $s=\beta(y)x+O(x^2)$ with $\beta=\gamma m\partial_x\Omega\ne0$, and $c_0\ne0$. Coefficients below are their one-sided normal limits.

[D] The unweighted scalar operator has a simple tangential principal pole. In $JR_{30}/s$ the normal principal coefficient tends to $A_0=-JH g^{xx}/c_0$, the tangential principal coefficient is $B_0/x^2$ with $B_0=JH g^{yy}/\beta^2$, and the Cowling zeroth order has at most a simple pole. The leading homogeneous amplitude $x^r a(y)$ solves $A_0 r(r-1)a+\partial_y(B_0\partial_y a)=0$. Freezing tangential coefficients and taking $a=e^{iky}$ gives

$$
 r_\pm=\tfrac12(1\pm\sqrt{1-4b}),\qquad b=\frac{c_0g^{yy}k^2}{\beta^2g^{xx}}.
$$

For $c_0>0,\,k\ne0$, both potentials are bounded and decay, including the repeated $x^{1/2}\log|x|$ and the complex powers. Tangential velocity can diverge as $x^{r-1}$, so bounded $V$ alone does not select a physical continuation. At $k=0$ the roots are 0 and 1, both bounded, with an $x\log|x|$ correction if the simple-pole residue acts on the constant amplitude. For $c_0<0,\,k\ne0$, the lower exponent is negative. With $c\equiv0$ near a transverse crossing, the frozen leading scalar exponents are $1,2$ when $w=0\ne O$, and $0,3$ when $O=0\ne w$.

[C] The metric force can enter the leading tangential balance through $\partial_y[B_0(\partial_y V-F_y)]/x^2$. The indicial powers above describe the homogeneous scalar operator. Coupled boundedness and transmission require a joint Euler–Lorenz analysis, including non-simple corotation and a zero of $c$ confined to the layer.

[A] At a smooth material surface in a common chart, use inward proper distance $x$, $H=h_0(y)x^N[1+o(1)]$ with $h_0>0,N>0$ and controlled derivatives, $g_s=\partial_n p/H>0$, finite nonzero $s,D_f,Q^{nn}$, and the regular metric/force trace hypotheses of the rigid design. The current EOS tail supplies a zero-density limit and supersedes the old first-table-row cutoff verdict in `fullgr_design.md`. The new background still has to supply regular support and differentiated traces. [`eos_mod.f90:150–162,492–514`](../../src/core/eos_mod.f90#L150) · [Rigid surface hypotheses](fullgr_design.md#L39)

[D] The extra displacement term is Killing-plane directed, so $\Delta p/H=V+(dp/H)\cdot QW/s$. With $c_s^2\sim g_s x/N$, the leading terms divided by $H/x$ are $N[(QW)_n+sV/g_s]$, giving the regular condition and $\xi_n=-V/g_s$. The other branch $x^{1-N}$ (logarithm at $N=1$) has nonzero limiting flux and divergent normal displacement. The existing diagnostic still uses the fixed-$\Omega$ log jet. [C] In the identified Lorenz chart keep $[h]=[\partial_n h]=0$ for the smooth zero-density surface, with induced metric and extrinsic curvature matching on the displaced surface. Finite-density jumps or critical layers meeting the surface need separate trace analysis. [Surface branch and shear](fullgr_boundary_2.md#L42) · [Transmission](fullgr_boundary_3.md#L89)

## Changes at the existing entry points

[C] Minimal implementation map using the current bodies, unified solver and parameter set. Paths are relative to `src/`, with line numbers at `945961f`.

| Item | Status | Existing body and action |
|---|---|---|
| Equilibrium and support | changed structure | `theory/green_matter_mod.f90:20–91` owns the off-grid law root and first integral. Extend that route to reuse the metric jets of `qnm/potential/potential_qnm_mod.f90:663–751,786–837`, returning local $\Omega,d\Omega$ and enthalpy at native, fluid quadrature and surface product points. Implicitly differentiate the same root. Refuse missing or singular law roots, including the nearest-node fallback. Replace the uniform enthalpy inputs to `perturbation/perturbation_grid_mod.f90:70–203,265–451` while preserving their existing rigid callers and the surface and moment machinery. |
| Fluid tensor and velocity | changed coefficient | `qnm/potential/potential_closure_mod.f90:35–142` keeps the tensor numerator at `:125–131` with the total velocity jet, local $s$, independent $w,O$, and signed $c$. The velocity, EOS and force bodies at `:148–203` take the new point data. Keep the fixed-rotation pressure jet. Add shear in any reconstruction of the full displacement. |
| Admission and survey | changed structure | `qnm/potential/potential_closure_mod.f90:207–230` becomes the signed-segment test. Share it across `qnm/potential/potential_qnm_mod.f90:887–949,1225–1276,1884–1920` for native, quadrature and product points, before both assembly routes. Replace the rigid guards and scalar-spin/hull decisions at `:148–202,246–275,329–365,541–579` with local shifted poles and the admitted search domain. Preserve conjugation under $(m,\omega)\mapsto(-m,-\bar\omega)$. |
| Metric-fluid coupling | changed coefficient | `qnm/potential/potential_qnm_mod.f90:1278–1310` continues to put the linear stress in $h$ on the left and the linear stress in $V$ on the right. `perturbation/stationary_metric_mod.f90:461–477` already gives the stress variation. `qnm/qnm_metric_rows_mod.f90:21–84` keeps the geometry and Lorenz rows. |
| Fluid weak projection | changed coefficient | `qnm/potential/potential_qnm_mod.f90:1088–1161,1312–1332,1610–1628,1794–1851` keeps the divergence integration by parts, pressure drift and Gram projection. Feed the local Fourier/flux data to both routes. No new explicit $d\Omega$ term in the test-function derivative. |
| Coefficient caches and analytic jets | changed structure | `qnm/potential/potential_qnm_mod.f90:1334–1585,1635–1709,1861–1973` currently assumes uniform pole count (one or three), real offsets, common spin and simple residues. Use local complex offsets and pole orders, and carry them through all three populations and the pointwise reference. Remove the assumption that the current setup probe clears every point for $c<0$. |
| Free surface and moment corrections | changed coefficient | `qnm/potential/potential_qnm_mod.f90:1029–1085,1148–1161,1884–1973` retains pressure diagnostic, $H/c_s^2$ density moment and pressure/velocity corrections. Supply local law, derivatives, thermodynamics and admitted closures in the existing surface fit. The production tail and surface search still require regular, single crossings on each fitted ray. |
| C-equation phase form and metric transmission | unchanged | `perturbation/perturbation_grid_mod.f90:453–526` and `qnm/potential/potential_qnm_mod.f90:1954–1967` retain $R_i[S-\chi M_{\mathrm{mat}}J_u]/\chi_i$ with unphased source $S$, phased metric jets $J_u$ in the matter map, and the phase evaluated at product points. Keep exact jets of phase ratios and the common trace rules on the smooth surface. [C-equation design](il_surface_package_d1.md#L109) |
| Grid, trials, linear solves, certification | unchanged | `qnm/qnm_tensor_grid_mod.f90:36,181,301,738,908`, `perturbation/trial_functions_mod.f90:24,199`, `perturbation/perturbation_grid_mod.f90:791`, `qnm/potential/potential_qnm_mod.f90:2038–2050` keep metric grid, regular helicity/trials, vacuum rows and outgoing continuation, block LU, and direct residual/final pole checks. Meridional symmetries must still match the background. |

```mermaid
flowchart LR
    B[Equilibrium law and metric jets] --> P[Local fluid closure and admission]
    P --> F[Weak fluid projection]
    P --> M[Lorenz matter and surface moments]
    M --> L[Outgoing metric block LU]
    L --> F
    F --> C[Complex pole and direct certification]
```

[C] In the equilibrium root route, differentiating $j=\gamma u_\phi$ gives $\partial_\Omega j=B^2+j^2$ at fixed metric. For $\Omega=f(j)$, use $[1-(B^2+j^2)f']\partial_A\Omega=f'(\partial_A j)_\Omega$ on the chosen root. The same factor is the second factor of the Rayleigh product. Check the implicit-root jet before using it in the closure, especially at a Uryū turning point of the implicit equation.

## Frequency arithmetic and compression

[D] Fixed backgrounds make $s-p$ affine in inertial $\omega$, even when a node's rest pole $p$ is nonreal. Local matter and weak terms remain polynomial plus rational residues with orders up to two before frequency differentiation. In user frequency $\partial_\omega^n(s-p)^{-k}=(k)_n\gamma^n(s-p)^{-k-n}$. Convert to internal $\lambda$ jets by the chain rule. Vacuum node blocks remain quadratic in $\lambda$. The finite full pencil includes analytic exponentials from the outgoing phase ratios and meromorphic dependence from the metric solve. On admitted patches with invertible metric matrix $A$, retain $AX'=B'-A'X$ and $AX''=B''-A''X-2A'X'$ for $AX=B$. These dependencies require a nonlinear pencil in the original frequency.

[C] For coefficient setup, extract repeated-pole terms from the local numerator or use the paired denominator near coalescence to avoid cancellation between large residues. If a probe is needed, choose it outside the full local exclusions. A purely imaginary inertial probe with $\lvert\operatorname{Im}\omega\rvert>\sup_{\rm fluid}(\sqrt{\max(0,-c)}/\gamma)$ clears the signed fluid gate at every point with finite coefficients.

[C] The existing Cowling compression study is a prototype. Except for uniform rotation or $m=0$, include the distributed corotation residues in the real pole hull or in their own hull using the same kernel. With half width $h$, exterior gap $\delta$, $q_{\max}=\exp[-\operatorname{acosh}(1+\delta/h)]$, and map bound $\rho$, retain $L=1+2\lceil\log[\tau(1-q_{\max})/2]/\log\rho\rceil$ for simple real poles at the corresponding query exteriors. Keep the affine term and any exactly common pole exact. The existing `node_clearance=0.02` in $s$ implies a sampled exterior gap at least $0.02/\max\gamma$ when all real pole populations are included. It supplies no gap near an interior critical layer or for a general complex-pole hull. Double poles need a differentiated kernel bound, and near-hull and unbounded-error cases use the exact quadrature projection. Retain $D,D'$ comparison bars $10^{-13},10^{-11}$ and report $D''$. [`potential_qnm_mod.f90:40,1400–1425`](../../src/qnm/potential/potential_qnm_mod.f90#L1400) · [Cowling rank rule and bars](cowling_compression.md#L5)

## Evidence and open checks

[D] `wolfram/il_differential/run_all.sh` dispatcher rerun returned `IL_DIFF_BATCH_EXIT=0`, with all five section markers. The common held import's flag is distinct from the imported IL92 flag. Each section had a 120 s wall and 2 GiB RSS cap. Maximum reported launcher RSS was 208,928,768 bytes. [Batch](../../wolfram/il_differential/run_all.sh) · [Exact identities](../../wolfram/il_differential/il_differential.wl) · [Dispatcher log](../../wolfram/il_differential/run_all.log)

| Section / log line | Certified scope and explicit mutations |
|---|---|
| `reduction` / 46 | IL92 displacement and Euler identities, cold density/flux, shear/acceleration/metric force, and stress trace. |
| `inverse` / 84 | Two-sided inverse, signed determinant and law slopes, Newtonian Rayleigh and constant-$j$ limits, pole residues and jets. The rigid replacement $w=2O$ leaves $i(2O_y-w_y)$ under shear. |
| `uniform` / 116 | Rigid and static inverse, exact signed-segment admission, and a nonreal characteristic point for negative $c$. |
| `corotation` / 151 | Principal pole orders, indicial operator, frozen powers, logs, velocity scaling and both nilpotent cases. |
| `weak-form` / 179 | Drift cancellation, the missing drift on dropping shear, Green identity and real coefficients at real frequency. |

[D] In the cylindrical Newtonian limit $B\to R, j\to R^2\Omega, \gamma\to1$, $c=R^{-3}\partial_R j^2=2\Omega(2\Omega+R\Omega')$. The frozen corotation parameter becomes $c k_z^2/(m\Omega')^2$, matching the local inertial-wave corotation equation in its incompressible disk limit. Strictly constant Newtonian $j$ gives $w=0$; in GR the corresponding marginal gradient is $dj-j^2d\Omega=0$. [Comparison, Latter & Balbus, eqs. 12–19](https://academic.oup.com/mnras/article/399/2/1058/1064805)

[C] Reopen the following only when the domain or an implementation requires the answer. No numerical runs were performed for this record.

| Open question | Cheapest falsifier or discriminating check |
|---|---|
| Does the admitted background route provide consistent gradients and surface support? | Check one native and one off-grid jet against the differentiated law and Euler first integral, including a point in the surface collar. Compare the rigid inputs to the current body exactly. A vanishing implicit-root derivative or multiple ray crossings defeats this route. |
| Which critical-layer branches and frequencies survive in the full domain? | Insert a localised singular sequence into the unreduced Euler–Lorenz rows and test the graph norm and normal flux. Do the leading coupled normal balance first for $c=0$ only on the layer or at its junction with the surface. A nonzero residual at leading order rules out the proposed branch. |
| Is local surface complementing and global gauge/radiation coverage retained for a new admitted star? | Freeze one nonrigid surface jet and test the existing normal transmission symbol with signed $Q$. A decaying homogeneous trace with the stated regularity would falsify the local extension. A metric or vector resonance needs the existing range test. |
| Can the current compression certify an eligible real-pole query? | Compare exact and compressed $D,D'$ at the least-clearance exterior query only, after computing the residue-weighted bound. Reopen a complex or repeated-pole compression only if exact projection is a demonstrated bottleneck. |

Reuse inventory (`rg -n 'prepare_potential_point\(|rigid_admission\(|uniform_background_enthalpy\(|surface_(fitted_quadrature|product_quadrature|product_points)\(' src`). Extend the existing bodies in the table. The surface quadrature family is also called by `neutral/axisymmetric/axisymmetric_neutral_mod.f90:160`, `neutral/nonaxisymmetric/stationary_f_mode_mod.f90:166,168,296,566` and `qnm/quasiradial/displacement_qnm_mod.f90:258,263,440`. The symbolic batch adds no named helper and reuses `exact` and the held IL92 definitions from [`egal_il92_full_gr.wl:14–56,127–183`](../../wolfram/egal_il92_full_gr.wl#L14).
