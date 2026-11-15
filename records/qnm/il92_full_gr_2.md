# IL92 verified system and GRASS map — 2026-11-15

Scope: local fluid system in Section2, not an Einstein-sector construction.
Signature(-+++), G=c=1, `epsilon^{t r theta phi}=+1/sqrt(-g)`,
`exp(i omega t+i m phi)`, `sigma=omega+m Omega`, `s=sigma gamma`,
`H=rho+p`, `K=p Gamma`. Here `V=delta U_paper=delta p/H`;
`v^a=delta uhat^a`, `h_ab=delta g_ab`, `F^a=delta F^a`.
Indices are raised/lowered with the background metric. D below is the
four-dimensional metric-compatible covariant derivative.

The exact proof uses a nonsingular rational chart on the same backgrounds:
`G=gamma`, `O=Omega`, `J=g_tphi+O g_phiphi`, `W=varpi`,
`C=exp(2(zeta-nu))`, `k=G²(W²-J²)`.
Then `g_phiphi=k`, `g_tphi=J-O k`, `g_tt=-1/G²+O² k-2O J`,
`g_rr=C`, `g_thetatheta=r² C`; `sqrt(-g)=r C W`.
Conversely `exp(2nu)=W²/k`, `alpha=O-J/k`, `B=W/(r sin theta)`,
`zeta=nu+log(C)/2`. Thus no differential rotation or metric potential is fixed.
The coordinate calculation is on regular patches r>0, W>0, C>0, G>0, k>0.
Local tensor identities extend by smoothness where a regular frame exists.

## System in the paper's numbering

No correction was needed. Definitions and physical postulates are labelled;
Eq12 is recorded as an input, not claimed derived from fluid conservation.

\[
\tag{1} T^{ab}=\rho u^a u^b+p q^{ab},\qquad q^{ab}=g^{ab}+u^a u^b.
\]
\[
\tag{2}u^a=\gamma(t^a+\Omega\phi^a),\qquad u^a u_a=-1.
\]
\[
\tag{3}a_a=u^bD_bu_a=-D_a\log\gamma+\gamma\phi^bu_bD_a\Omega=-D_ap/H.
\]
\[
\tag{4}\phi^bD_bt^a=t^bD_b\phi^a.
\]
\[
\tag{5}ds^2=-e^{2\nu}dt^2+e^{2(\zeta-\nu)}(dr^2+r^2d\theta^2)
 +B^2e^{-2\nu}r^2\sin^2\theta(d\phi-\alpha dt)^2.
\]
\[
\tag{6}\epsilon^{abcd}t_a\phi_bD_ct_d=0,\qquad
\tag{7}\epsilon^{abcd}t_a\phi_bD_c\phi_d=0.
\]
\[
\tag{8}u^aD_a\delta\rho+v^aD_a\rho+H D_av^a
 =-\tfrac12H u^aD_a(q^{bc}h_{bc}).
\]
\[
\tag{9}H(q^a{}_b u^cD_cv^b+v^bD_bu^a)
 +(\delta\rho+\delta p)a^a+q^{ab}D_b\delta p=H F^a.
\]
\[
\tag{10}F^a=-q^{ab}u^cD_c(h_{bd}u^d)
 +\tfrac12q^{ab}u^cu^dD_bh_{cd}-(u^cu^dh_{cd})a^a.
\]
\[
\tag{11}u_a\delta u^a=-\tfrac12u^au^bh_{ab},\qquad
\tag{12}\delta G^{ab}=8\pi\delta T^{ab}\quad\text{(field-equation input)}.
\]
\[
\tag{13}\Delta p=(K/H)\Delta\rho\quad\text{(EOS input)},\qquad
\Delta f=\delta f+\xi^aD_af\quad(f=p,\rho).
\]
\[
\tag{14}v^a=q^a{}_b(u^cD_c\xi^b-\xi^cD_cu^b).
\]
\[
\tag{15}\xi^a=-\frac{i}{s}\left(q^a{}_b-\frac{i}{\sigma}q^a{}_c\phi^cD_b\Omega\right)v^b,
 \qquad\xi^au_a=0.
\]
\[
\tag{16}\delta\rho=H^2\left(\frac{V}{K}+\frac{i A_av^a}{s}\right),\qquad
\tag{17}V=\delta p/H,\qquad
\tag{18}A_a=\frac{D_a\rho}{H^2}-\frac{D_ap}{HK}.
\]
\[
\tag{19}iM_{ab}v^b=-q_a{}^bD_bV-H A_aV+F_a.
\]
\[
\tag{20}M_{ab}=(Q^{-1})_{ab}=s q_{ab}-2i q^c{}_bD_cu_a
 +i\gamma q_{ac}\phi^cD_b\Omega-\frac{D_ap A_b}{s}.
\]
\[
\tag{21}D\equiv\det M^a{}_b\big|_{u^\perp}
 =\frac{s^4-s^2(A^aD_ap+2\Omega^a\omega_a)
 +2(\omega^aA_a)(\Omega^bD_bp)}s=\frac{s^3}{\Lambda}.
\]
\[
\tag{22}\omega^a=\epsilon^{abcd}u_bD_cu_d,\qquad
\tag{23}\Omega^a=\tfrac12\gamma\epsilon^{abcd}u_b(D_ct_d+\Omega D_c\phi_d).
\]
Here the angular-velocity vector Omega^a is distinct from the scalar Omega.
\[
\begin{split}
\tag{24}Q^{ab}=\frac1D\bigg[&(s^2-A^cD_cp)q^{ab}-2\omega^a\Omega^b+D^ap A^b\\
 &-i\hat\phi^a\epsilon^{bc}\left(s\omega_c-\frac{\omega^dA_d}{s}D_cp\right)
 +2i\hat\phi^b\epsilon^{ac}\left(s\Omega_c-\frac{\Omega^dD_dp}{s}A_c\right)\bigg],
 \quad Q^{ac}M_{cb}=q^a{}_b.
\end{split}
\]
\[
\tag{25}\hat\phi^a=\frac{q^{ab}\phi_b}{\varpi\gamma},\qquad
\varpi^2=-(t^at_a)(\phi^b\phi_b)+(t^a\phi_a)^2,\qquad
\tag{26}\epsilon^{ab}=\epsilon^{abcd}\hat\phi_cu_d.
\]
\[
\tag{27}\delta u^a=iQ^{ab}D_bV+iH Q^{ab}A_bV-iQ^{ab}F_b
 +\tfrac12u^au^bu^ch_{bc}.
\]
\[
\tag{28}\delta\rho=\frac{H^2}s\left\{
 \left[\frac{s}{K}-H A_aQ^{ab}A_b\right]V-A_aQ^{ab}(D_bV-F_b)\right\},\qquad
\tag{29}\delta p=H V.
\]
\[
\tag{30}D_a(H Q^{ab}D_bV)-Q^{ab}D_ap D_bV+\Psi V=\mathcal F.
\]
\[
\begin{split}
\tag{31}\Psi={}&H^2\left[\frac{s}{K}-H A_aQ^{ab}A_b\right]
 +D_a(H^2Q^{ab}A_b)-H Q^{ab}D_ap A_b\\
 &+\frac{i}{\varpi\gamma}(m+s u^a\phi_a)H^2
 (Q^{bc}-Q^{cb})\hat\phi_b A_c.
\end{split}
\]
\[
\tag{32}\mathcal F=-\tfrac12sH q^{ab}h_{ab}-H^2A_aQ^{ab}F_b
 +D_a(H Q^{ab}F_b)-Q^{ba}F_aD_bp.
\]
\[
\tag{33}2\epsilon^{ab}\Omega_a\omega_b=\epsilon^{ab}A_aD_bp.
\]
\[
\begin{split}
\tag{34}\epsilon^{ab}D_a a_b
 &=\epsilon^{ab}D_a(\gamma\phi^cu_c)D_b\Omega\\
 &=\gamma^2\varpi\epsilon^{ab}D_a\Omega\hat\phi^c(D_cu_b-D_bu_c)\\
 &=-\gamma^2\varpi\epsilon^{abc}D_a\Omega D_bu_c\\
 &=\gamma^2\varpi\epsilon_{ab}\omega^a\epsilon^{bc}D_c\Omega
 =2\epsilon^{ab}\Omega_a\omega_b,
 \qquad\epsilon^{abc}=\epsilon^{abcd}u_d.
\end{split}
\]

Eq33 is used in30–31 to remove the meridional antisymmetric Q contribution;
it does not make the entire4D Q symmetric. The remaining Killing-plane
contraction gives the last term31. The last term32 is Q^{ba}, not Q^{ab}.
Reversing the four-dimensional epsilon orientation consistently reverses
omega, Omega-vector and epsilon2, and leaves M,Q,21,33,34 unchanged.

## GRASS background map (read-only)

On the GR branch, with the stored converged fields:

| IL92 | GRASS | Evidence |
|---|---|---|
| nu | (gama+rho)/2 | `src/core/constraint_mod.f90:37`, lapse²=exp(gama+rho) |
| zeta | alpha+(gama+rho)/2 | :35 gives g^{rr}=exp(-2alpha); Eq5 gives zeta-nu=alpha |
| alpha (dragging) | ww | :36 twist=g_phiphi*ww; `src/theory/rotation_solver_mod.f90:111` restores ww from iteration scaling |
| B | exp(gama) | :32 g_phiphi=exp(gama-rho)r²sin²theta; combine with nu |
| Omega (scalar) | omg | `src/theory/spin_updates_mod.f90:285` uses (omg-ww) in fluid speed |
| rho (energy) | energy | `src/core/constraint_mod.f90:38`; GRASS rho is a metric potential |
| p | pressure | same line |
| gamma (normalisation) | [exp(gama+rho)(1-velocity_sq)]^(-1/2) | :37–38 and u normalisation |
| r, cos(theta) | r_e*s_gp/(1-s_gp), mu | :29–31 |

The variable `gutt` at :37 is negative lapse squared, not the full g_tt;
the shift contributes g_phiphi*ww² to g_tt. This is an algebraic interpretation
of the explicitly read metric factors, not a change to GRASS.
The map is for GR; no scalar-tensor conformal-frame map was checked.

## Limits and remaining work

All algebra is local and assumes H!=0, K!=0, s!=0, D!=0 when divided by them.
Thus sigma=0/corotation, D=0 resonances, a surface with H or K vanishing,
and axis/centre coordinate limits require separate regular formulations;
this lane makes no global invertibility or boundary-regularity claim.
Zero rotation, zero dragging, A=0 and m=0 are included algebraically wherever
those denominators remain nonzero. Nonzero/negative/complex frequencies
are unrestricted by the rational identities. No NaN/Inf or convergence
behaviour is relevant to these exact symbolic, nonsampled calculations.
UNVERIFIED: explicit Einstein perturbations; singular-limit continuations;
global mode existence; exterior radiation matching; independent harvest audit.

Full-GR continuation still needs what this fluid reduction does not supply:

- Explicit delta G_ab and its coupling to the reconstructed matter variables.
- Metric gauge and residual-gauge treatment.
- Centre, axis, fluid-surface/interface, and exterior/outgoing boundary conditions.

## Functions added and nearest existing bodies

Searches in the first record, plus
`rg -n 'PolynomialReduce|GroebnerBasis' wolfram src -g '*.wl' -g '*.wls' -g '*.f90'`
and `rg -n 'function|subroutine|grad|div' src/core/ope_eq_mod.f90 -m 12`.

| Added proof function | Reuse / nearest existing body |
|---|---|
|`verify`, `egal_il92_full_gr.wl:48`|calls imported `exact`, `egal_m0_general_omega.wl:42`; adds timeout/output only|
|`grad`, :54|parameterises held `gradLogUt`, `verify_sf_velocity_discriminator.wls:68`, removing the reciprocal scalar; no second derivative-array body|
|`div`, :55|new rank-one covariant divergence; nearest `egal_six_field.wl:721` contracts a rank-two covariant tensor, which cannot accept a vector; `src/core/ope_eq_mod.f90:99` is only f/r and :108 is a discrete meridional gradient|
|`restReduce`, :188|calls held `remainder` assignment from `egal_six_field.wl:482` under local numerator/divisor/variable bindings; no second polynomial-reduction body|
|`sphericalPullback`, :251|calls imported `jet`/`radialDerivative`, `egal_six_field.wl:92`; nearest `sphericalTensor`, `egal_m0_general_omega.wl:71`, is an Einstein/TOV-specific transformation and cannot serve arbitrary-stratification scalar/vector amplitudes|

Imported, not added: `sourceAssignment`, `exact`, `radialDerivative`, `jet`.
Existing connection, stress-divergence variation, covariant-derivative,
Levi-Civita and polynomial-remainder bodies are executed from held source
expressions. No production function or second geometric engine added.

Scan differences: none in the explicitly supplied1–33; the brief omits4 and
summarises34 rather than transcribing it. Both are supplied above. Equation53
continues on p.398 and is needed to interpret the known answer48–52.
No printed-form failure, correction or author-error claim.

Verbatim nonzero wrong-index residual printed by the final run (rest symbols):
```text
(I*fz*(2*oy*px*ss^2 - 2*ox*py*ss^2 - 4*ox*oy*px*wx - 4*oy^2*py*wx - py*ss^2*wx + 4*ox^2*px*wy + 4*ox*oy*py*wy + px*ss^2*wy))/(ax*px*ss^2 + ay*py*ss^2 - ss^4 - 2*ax*ox*px*wx - 2*ax*oy*py*wx + 2*ox*ss^2*wx - 2*ay*ox*px*wy - 2*ay*oy*py*wy + 2*oy*ss^2*wy)
```
