# Explicit Einstein–IL92 component system

Continuation of [lane E](fullgr_einstein.md), 2026-11-15.

## E1–E2 equations, without gauge reduction

All quantities below are amplitudes, with common factor
`P=exp(i omega t+i m phi)` removed. Coordinates `(t,r,theta,phi)`;
`d_a=(i omega,partial_r,partial_theta,i m)` on perturbations, ordinary
coordinate derivatives on stationary axisymmetric background coefficients.
The background metric is IL5, with four arbitrary potentials. Equivalently
use the rational chart `il92_full_gr_2.md:11–19`; it imposes no rotation law.
`H=rho+p`, `K=p Gamma`, `s=gamma(omega+m Omega)`, `V=dV=delta p/H`.
Indices on amplitudes are raised with the background only.

The explicit connection and Ricci variation used in every component are

\[
\Gamma^a{}_{bc}=\tfrac12g^{ad}
 (\partial_b g_{dc}+\partial_c g_{db}-\partial_d g_{bc}),
\]
\[
V^a{}_{bc}=\tfrac12g^{ad}(d_bh_{dc}+d_ch_{db}-d_dh_{bc})
 -h^{ad}\Gamma_{dbc},\qquad \Gamma_{dbc}=g_{de}\Gamma^e{}_{bc},
\]
\[
\mathscr R_{ab}=d_cV^c{}_{ab}-d_bV^c{}_{ac}
 +V^c{}_{cd}\Gamma^d{}_{ab}+\Gamma^c{}_{cd}V^d{}_{ab}
 -V^c{}_{bd}\Gamma^d{}_{ac}-\Gamma^c{}_{bd}V^d{}_{ac},
\quad Z=g^{cd}\mathscr R_{cd}-h^{cd}R_{cd}.
\]

\[
R_{ab}=\partial_c\Gamma^c{}_{ab}-\partial_b\Gamma^c{}_{ac}
 +\Gamma^c{}_{cd}\Gamma^d{}_{ab}-\Gamma^c{}_{bd}\Gamma^d{}_{ac}.
\]
These finite index sums define explicit differential operators, not a call
to an unspecified `delta G`. The runnable script evaluates them in all ten
components through the existing held source. No connection or curvature
formula was copied into a second implementation.

Write `F_a=g_ab F^b` with IL10 as transcribed at
`il92_full_gr_2.md:55–57`; `A_a` is IL18, Q is IL24, not a symmetric4D tensor.
Define the following known linear expressions in `(h,V)`:

\[
v^a=iQ^{ab}(d_bV+H A_bV-F_b),\qquad
\delta u^a=v^a+\tfrac12u^a h_{uu},\qquad h_{uu}=u^au^bh_{ab},
\]
\[
D\equiv\delta\rho=\frac{H^2}{s}
 \{(s/K-H A_aQ^{ab}A_b)V-A_aQ^{ab}(d_bV-F_b)\},
\quad\delta p=HV,
\]
\[
k_a\equiv\delta u_a=g_{ab}v^b+h_{ab}u^b+\tfrac12u_a h_{uu},
\quad X=D+HV.
\]

The normalization term in k includes the metric-lowering variation; dropping
it changes the covariant stress. The ten explicit matter rows are

| ab | S_ab = delta T_ab |
|---|---|
|tt|`X u_t^2+2H u_t k_t+HV g_tt+p h_tt`|
|tr|`H u_t k_r+p h_tr`|
|t theta|`H u_t k_theta+p h_ttheta`|
|t phi|`X u_t u_phi+H(u_t k_phi+u_phi k_t)+HV g_tphi+p h_tphi`|
|rr|`HV g_rr+p h_rr`|
|r theta|`p h_rtheta`|
|r phi|`H u_phi k_r+p h_rphi`|
|theta theta|`HV g_thetatheta+p h_thetatheta`|
|theta phi|`H u_phi k_theta+p h_thetaphi`|
|phi phi|`X u_phi^2+2H u_phi k_phi+HV g_phiphi+p h_phiphi`|

For each of these ten pairs separately the requested equation is

\[
\boxed{\mathcal E_{ab}=\mathscr R_{ab}-\tfrac12h_{ab}R
 -\tfrac12g_{ab}Z-8\pi S_{ab}=0.}
\]

This fixes every index, Fourier sign, trace term and fluid substitution.
No background Einstein equation is used in constructing it. In vacuum set
S_ab=0 and omit V, Q and every fluid reconstruction; do not evaluate an
interior fluid inverse at H=0. Gauge terms remain an unevaluated symbol
`K_ab[C]`, `ASSUMED (lane G)`; the physical tensor above is ungauged.
IL30 is the eleventh interior row, with IL31–32 exactly as in the verified
record. Singular-patch and boundary extensions are `ASSUMED (lane B)`.

## E3 identity and scope

The corrected identity below is verified in [continuation 2](fullgr_einstein_4.md).
Owner ruling: E4 is deferred and does not gate E3.
The originally registered scalar sign was refuted; R30 retains its fixed
definition (IL30 left side minus IL32), and only that sign is replaced.

Let `J_b=delta(nabla^a T_ab)` (including both metric variations), and
`R19_b=i M_bc v^c+q_b{}^c d_c V+H A_b V-F_b`.
Let `R30` be the entire left side of30 minus32. The checks registered in the
script are, first off shell,

\[
\nabla^a\delta G_{ab}-\mathcal K_b[G]=0,\qquad
\mathcal K_b[X]=h^{ac}\nabla_c X_{ab}
 +g^{ac}(V^d{}_{ca}X_{db}+V^d{}_{cb}X_{ad}),
\]
\[
\nabla^a\mathcal E_{ab}-\mathcal K_b[G-8\pi T]=-8\pi J_b,
\qquad J_b=H R19_b+i u_b R30.
\]

The only background Einstein use in the conservation identity is named
**BG-E1**: `G_ab=8 pi T_ab` as a neighbourhood identity, including its
differentiated equation, sets `K_b[G-8 pi T]=0`. Background fluid equilibrium3
is used separately in reducing momentum to19. Meridional Q symmetry uses
the already verified integrability33. No gauge condition is needed.
The resulting verified identity is

\[
\nabla^a\mathcal E_{ab}=-8\pi H R19_b-8\pi i u_b R30.
\]

No selected Einstein component is discarded on the basis of this target.
The scalar implication and formal equation count are in continuation 2.
Reconstruction is restricted to the open fluid with
`H!=0`, `K!=0`, `s=sigma gamma!=0` and nonzero **three-dimensional rest-space**
determinant of M. No4D inverse exists. Singular-locus extensions remain
`ASSUMED (lane B)`; no division by omega alone is inherent in the rotating
reduction.
