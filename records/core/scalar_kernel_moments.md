# Massive scalar kernel moments for the cell Green rule

GRASS `0fa7f9d` · 2026-11-25 · design draft. [D] marks a derivation and names its check. [C] marks an implementation claim awaiting evidence.
Wolfram checks W1-W8 all pass (dispatcher run 2026-11-25, second run): W2 split form exact to 48 digits, W4 quadrature 2.4e-15, W5 massless limit 2e-28. The first run failed W2, W4, W5 through one derivation error (inverted ratio in the growing transfer, corrected below). Walls 2-6 s, peak RSS <= 191 MB.

## Native equation and normalization

[D, W1] Let $\phi=\texttt{sphi}$, $m^2=\texttt{mphi\_r}$, $\gamma=\texttt{gama}$, $B=\texttt{B\_coup}$,
$A^4=\exp(-B\phi^2)$ and $Q=-2\pi B A^4(e-3p)$. With Jordan-frame $e,p$, the stationary scalar equation is
$\Box_g\phi=e^{-2\alpha}(\Delta\phi+\nabla\gamma\cdot\nabla\phi)=(m^2+Q)\phi$.
The massive source is for $U=e^{\gamma/2}\phi$ and is stored as $T=r^2 S$ with

$$ (\Delta-m^2)U=S,\qquad S=U\big[e^{2\alpha}(m^2+Q)-m^2+\tfrac12\Delta\gamma+\tfrac14|\nabla\gamma|^2\big]. $$

The caches use the code's `pade_exp`. For $a=s(1-s)$ and $b=1-\mu^2$, the stored second derivatives are
$g_{ss}=\partial_s(a\gamma_s)$, $g_{\mu\mu}=\partial_\mu(b\gamma_\mu)$ and the Laplacian factor is
$r^2\Delta\gamma=a g_{ss}+a\gamma_s+g_{\mu\mu}$. [Source and caches](../../src/theory/spin_integration_mod.f90#L59-L103) · [Source assembly](../../src/theory/spin_integration_mod.f90#L148-L218) · [Existing symbolic source check](../../wolfram/verify_massive_scalar_source.wls)

[D, W1, W5] The configured map is $r=r_e[s/(1-s)]^{s_{\rm pwr}}$ with $s_{\rm pwr}=1$. The native Bessel argument and Jacobian specifically use this exponent, and the patch requires it.
The code length unit is $\sqrt{\mathrm{KAPPA}}$ cm, $m=(m_{\rm goal}/l_{\rm uni})\sqrt{\mathrm{KAPPA}/10^{10}}$ after any burn,
and $m_{\rm goal}$ is in scalar mass units $\hbar c/(10^5 l_{\rm uni}\,\mathrm{cm})$. During a burn use the current `mphi_r` and `B_coup`.
The current `r_e_new` sets $\lambda=mr_e$, $x=mr=\lambda s/(1-s)$ and $m\,dr=\lambda\,ds/(1-s)^2$, the native `mscale` measure times the nodal weights.
The scalar is divided by the old $r_e$ for the radius update and multiplied by the new $r_e$ before source assembly. Export restores $\sqrt B\phi$.
[Parameters](../../tests/CI/para_panel.f90#L181-L200) · [Mass and coupling](../../src/core/starting_model_mod.f90#L43-L57) · [Burn](../../src/utilities/scalar_burning_mod.f90#L15-L41) · [Rescaling](../../src/theory/rotation_solver_mod.f90#L221-L234) · [EOS rescaling](../../src/theory/spin_updates_mod.f90#L357-L360) · [Projection measure](../../src/theory/spin_integration_mod.f90#L223-L254) · [Export units](../../src/tool/exporter_mod.f90#L70-L84) · [Patch restriction](equilibrium_green_iterated.patch#L525)

[D, W1, W2] Set $\ell=2n$, $0\le n\le\mathrm{LMAX}=10$ in CI, and $S_n=\int_0^1P_\ell(\mu)S\,d\mu$ with $T_n=r^2S_n$.
Let $i_\ell(x)=\sqrt{\pi/(2x)}I_{\ell+1/2}(x)$ and $k_\ell(x)=\sqrt{2/(\pi x)}K_{\ell+1/2}(x)$, so $k_0=e^{-x}/x$.
The solutions regular at zero and decaying at infinity have $W_r(i,k)=i\,\partial_r k-k\,\partial_r i=-1/(m r^2)$.

$$G_n(r,t)=m i_\ell(m\min(r,t))k_\ell(m\max(r,t)),\quad D_n(r)=\int_0^R G_n(r,t)S_n(t)t^2\,dt.$$

The jump of $\partial_r G_n$ is $-1/t^2$. The code projects $T_n$ with even Legendre weights and reconstructs
$\phi=-e^{-\gamma/2}\sum_n(2\ell+1)D_nP_\ell$. In the massless branch it solves for $\phi$ directly, with
$S^{(0)}=Qe^{2\alpha}\phi-\nabla\gamma\cdot\nabla\phi$, and reconstructs $-\sum_n D_n^{(0)}P_\ell$.
[Basis and weight](../../src/theory/spin_workspace_mod.f90#L68-L97) · [Bessel loop and reconstruction](../../src/theory/spin_integration_mod.f90#L398-L460) · [Massless source and projection](../../src/theory/spin_integration_mod.f90#L214-L269) · [Bessel convention](../../src/tool/toolkit_mod.f90#L765-L782)

## Bounded transport and point evaluation

[D, W1, W2, W5] With $x=mr$, $y=mt$, define $d_\ell(y)=y i_\ell(y)k_\ell(y)=1/(\nu_+(y)+\nu_-(y))$ where
$\nu_+=y i'_\ell/i_\ell\ge\ell$ and $\nu_-=-y k'_\ell/k_\ell\ge\ell+1$.
The latter inequality follows from $k=e^{-y}y^{-\ell-1}P(y)$ and $P'\le P$ coefficientwise. Hence $0\le d_\ell\le1/(2\ell+1)$.
Use transfers $K(u,v)=k_\ell(mv)/k_\ell(mu)$ and $J(u,v)=i_\ell(mu)/i_\ell(mv)$ for $0\le u\le v$. Both lie in $[0,1]$.

$$I(r)=\int_0^r d_\ell(mt)K(t,r)S_n(t)t\,dt,\qquad O(r)=\int_r^R d_\ell(mt)J(r,t)S_n(t)t\,dt,\qquad D_n=I+O.$$

[D, W2, W5] For each cell $[a,b]$ in radius, $M^+_{ab}$ and $M^-_{ab}$ denote its source integrals anchored at $b$ and $a$.
Then $I_b=K(a,b) I_a+M^+_{ab}$ and $O_a=J(a,b)O_b+M^-_{ab}$ with $I_0=0$, $O_R=0$ for finite $R$.
At $a<r<b$, $I(r)=K(a,r)I_a+M^+_{ar}$ and $O(r)=J(r,b)O_b+M^-_{rb}$ using the original cell cubic on each part.
Absolute errors propagate with multipliers at most one. Relative accuracy of a signed sum depends on its cancellation.
At the centre $O(0)=0$ for $\ell>0$, $i_0(0)=1$ and $d_\ell(0)=1/(2\ell+1)$. Use these limits for singular anchors and return zero on empty intervals.

## Moments and quadrature

[D, W3, W4] Use the same four cardinals $L_j(\tau)$ on a full or partial cell, $\tau=(s(t)-s_c)/(s_{c+1}-s_c)$.
The required moments are $M_j^+=\int_a^b L_j d_\ell(mt) K(t,b)\,d\sigma$ and
$M_j^-=\int_a^b L_j d_\ell(mt)J(a,t)\,d\sigma$, where $d\sigma=t\,dt$ for the reduced source $S_n$ and $dt/t$ for bounded $T_n$ in dry cells.
At an EOS-piece node $t_i$, use the same anchored factors $d_\ell(mt_i)K(t_i,b)$ and $d_\ell(mt_i)J(a,t_i)$ times $t_i$ and $dr/ds$.
Use the partial evaluation point as anchor on the corresponding part. Scalar matter has $e-3p=(e+p)-4p$, so the two existing EOS weights suffice.
[Patch moments](equilibrium_green_iterated.patch#L570-L667) · [Patch matter node loop](equilibrium_green_iterated.patch#L1030-L1091)

[D, W3] All pure-cardinal finite moments have formal closed forms for this map. Write $L_j=\sum_{d=0}^3 b_{jd}(t+r_e)^{-d}$ and
$C_\ell(w)=\sum_{j=0}^\ell c_j w^j$ with $c_j=(\ell+j)!/[2^j j!(\ell-j)!]$.
Then $k_\ell(x)=e^{-x}C_\ell(1/x)/x$ and
$i_\ell(x)=[e^x C_\ell(-1/x)-(-1)^\ell e^{-x} C_\ell(1/x)]/(2x)$.
The radius integrands reduce by partial fractions to $e^{\pm mt}$ times powers of $t$, $1/t$ and $1/(t+r_e)$.
The primitives for $e^{\sigma z}z^{-j}$ are $F_1=\operatorname{Ei}(\sigma z)$ and
$F_j=(\sigma F_{j-1}-e^{\sigma z}z^{1-j})/(j-1)$, with a shift for the pole at $-r_e$.
For $e^{\sigma z}z^j$, use $A_0=e^{\sigma z}/\sigma$, $A_j=e^{\sigma z}z^j/\sigma-jA_{j-1}/\sigma$.
At zero combine the growing solution's terms before taking the limit. Decaying primitives vanish at infinity. At $m=0$ partial fractions give powers and logs.
EOS-composed pieces generally require quadrature. Use quadrature for the pure moments too, to avoid subtracting large primitives at close endpoints or cancelling poles near the centre.

[D, W4] A Gauss order bound for the pure moments follows from Taylor truncation in $t=t_0+h z$, $h=(b-a)/2$,
$t_0=(a+b)/2$, $\delta=mh$, $\beta=h/t_0$ and $\eta=h/(t_0+r_e)$. Split with $b\le3a/2$ for $a>0$ and $m(b-a)\le4$.
A centre panel uses $b\le r_e/2$, the reduced source, and the regular growing integrand or the monopole outer integrand $t e^{-mt}$.
On $|z|\le2$, $|\tau|\le T_*=1+1/(1-2\eta)$, since the real panel span in $\tau$ is at most one.
Put $C=\max_j\sum_{d=0}^3|[\tau^d]L_j|T_*^d$. For the positive weight $W$ (kernel times measure per $dt$),
$|W|\le W(t_0)F$ in the disk and $\int_a^bW\,dt\ge hW(t_0)L$, with

$$ F=e^{2\delta}(1+2\beta)^{\ell+2}(1-2\beta)^{-\ell-1},\qquad L=e^{-\delta}(1+\beta)^{-\ell-1}. $$

At the centre use $F=e^{2\delta}3^{\ell+2}$, $L=e^{-\delta}$. The growing solution follows from the positive integral representation
$H_\ell(x)=(2\ell+1)!!i_\ell(x)/x^\ell=\mathbb E[e^{xv}]$ with density proportional to $(1-v^2)^\ell$ on $[-1,1]$.
The decaying solution uses the positive coefficients $c_j$. The lower bound uses the right half of the real panel. Gauss exactness
for the degree $2N-1$ Taylor polynomial and positive weights give per-cardinal error $\le8hCW(t_0)F\,4^{-N}$.
Since $\sum_jL_j=1$, the largest absolute moment is at least $\int W\,dt/4$, even after panels are added. Therefore use
$N\ge\max(2,\lceil\log_4(32CF/(L\varepsilon_Q))\rceil)$, rounded up to an available Gauss order. Use $\varepsilon_Q=10^{-15}$
and the refined Gauss nodes. This is an exact-arithmetic quadrature bound, with a separate budget for floating-point evaluation.

[D, W4] For optical width $m(b-a)>D_*$, drop only the far side of an anchor after bounding the omitted integral.
Set $C_0=\max_j\sum_d|[\tau^d]L_j|$, $a>0$ in the dry inner case, and take $D_*\ge2$. The ratio of the discarded contribution to the
largest moment is bounded by the corresponding expression below, where $p=2$ for the reduced source or $p=0$ for the bounded source.

$$ B_{\mathrm{in}}=\frac{4C_0e^{1-D_*}}{(1-1/(mb))^{\ell+p}}\begin{cases}1&p=2\\ b/a&p=0,\end{cases}\quad B_{\mathrm{out}}=4C_0e^{2-D_*}\Big(1+\frac1{ma+1}\Big)^{\ell+1}\begin{cases}1+D_* /(ma+1)&p=2\\1&p=0.\end{cases} $$

The inner estimate bounds the dropped tail by the growing exponential times $t/b$ or $b/t$, using monotonicity of $xe^{-x}i_\ell(x)$.
Its denominator uses the last $1/m$ of the cell. The outer estimate compares the dropped tail to the interval $[a+1/m,a+2/m]$,
using the decreasing polynomial $C_\ell(1/x)$. The same upper bound integrates all the way to infinity. Increase $D_*$ from 40 in steps of 8
until $B\le10^{-15}$ or the whole cell is retained. W4 compares both tails, cut and centre cells, low and high multipoles, and optical widths through the terminal layer.
[C] Refined nodes, local coordinates and compensated accumulation are expected to leave the final four-vector within $10^{-14}$ of reference in working precision. W4 checks that on a finite grid.

## Limits, resolution and differentiation

[D, W5] $H_\ell=1+x^2/[2(2\ell+3)]+O(x^4)$. For $V_\ell=x^\ell C_\ell(1/x)/(2\ell-1)!!$,
$e^{-x}V_0=1-x+O(x^2)$ and $e^{-x}V_\ell=1-x^2/[2(2\ell-1)]+O(x^3)$ for $\ell\ge1$.
Thus $(2\ell+1)d_\ell\to1$, $K(t,r)\to(t/r)^{\ell+1}$ and $J(r,t)\to(r/t)^\ell$ at finite radii.
The normalized $(2\ell+1)M_j^{\pm}$ approach the two power-law moments cardinal by cardinal. The transformed source also has a finite massless limit;
undoing the transformation recovers the native massless equation at a fixed point. At a frozen iterate the two source constructions can differ.

[D, W5, W7] For arguments at most one, evaluate $J$ with the positive $H_\ell$ power series and the radius power.
Its term ratio at order $j$ is $x^2/[2j(2\ell+2j+1)]$. Stop when the geometric remainder bound is below the allocated precision.
For $y=mv\ge x=mu\ge1$, use $J(u,v)=\exp[\log(1+\Delta/x)-\Delta]f_\ell(x)/f_\ell(y)$, with $\Delta=m(v-u)$ and $f_\ell(x)=xe^{-x}i_\ell(x)$.
Split a crossing at $x=1$. Both factors are at most one, since $\log(1+\Delta/x)\le\Delta$ and
$f_\ell$ increases to $1/2$ by substituting $w=x(1-v)$ in the $H_\ell$ integral. Evaluate it from $H_\ell$ up to $X_\ell=\max(2,\ell(\ell+1))$,
then use the finite form above with exponentials scaled. There $c_j/x^j\le(1/2)^j/j!$, and the sum of corrections to the leading 1 is at most $e^{1/2}-1$.
For $x\ge\max(40,X_\ell)$, the reflected exponential is below $10^{-34}$ relative and can be rounded away in double precision.
For $K(u,v)$ use $e^{-m(v-u)}\sum_j\omega_j(mu)(u/v)^{j+1}$ with positive normalized weights $\omega_j(x)\propto c_j x^{-j}$.
Form them using $c_jx^{\ell-j}$ for $x<1$. The slopes are $\nu_+=\ell+x i_{\ell+1}/i_\ell$ and $\nu_-=x+\sum_j(j+1)\omega_j$.
Compute the growing ratio for the slope from $H_{\ell+1}/H_\ell$ or the ratio of scaled $f$ values, with the larger order's cutoff.
At large absolute radius calculate the optical separation from local offsets or $\Delta x=\lambda(s_b-s_a)/[(1-s_a)(1-s_b)]$.
Compute radius and cardinal offsets locally too. Avoid subtracting large rounded radii to resolve a layer a few e-foldings wide.

[D, W1, W6] Away from the centre the two moving-boundary terms cancel in the first derivative and give the Wronskian jump in the second.

$$D_n'=(-\nu_- I+\nu_+ O)/r,\qquad D_n''=(m^2+\ell(\ell+1)/r^2)D_n-2D_n'/r-S_n(r).$$

For the normalized column multiply the source term by $2\ell+1$. The $s$ derivative is $D_n' r_e/(1-s)^2$.
At a source jump the second derivative is one-sided. For regular even modes $D_n'(0)=0$ and $3D_0''(0)=m^2D_0(0)-S_0(0)$.

## Native approximations

- [D, W5] **Mass switch.** The native cutoff is `mphi_tran=1e-11` in input mass units, corresponding to $m\simeq2.48453\times10^{-10}$ in CI code units. It switches the scalar source and kernel together. `mphi_r` still enters `vphi` in the metric sources below the switch.
  Use Yukawa for every $m>0$ and the power-law kernel at $m=0$. For a fixed source and $r_>=\max(r,t)$, positivity of the Green resolvent gives $G_m\le G_0$ and $H_\ell,V_\ell\ge1$ gives $G_m/G_0\ge e^{-m r_>}$.
  At threshold with $r_e=1$ the loss is at most $2.49\times10^{-10}$ inside $r_e$, but is $0.220$ for the monopole from $r=0$ to $t=R$. These are kernel effects. The source-branch change and the coupled solution have no bound here.
  W5 compares the lost fraction from the direct Bessel kernel to $1-e^{-mR}$ and reports the measured value independently of the power-law moments.
  [Switch](../../src/theory/spin_workspace_mod.f90#L10) · [Predicate](../../src/theory/spin_integration_mod.f90#L26-L28) · [Sources](../../src/theory/spin_integration_mod.f90#L206-L218)
- [D, W7] **Bessel clipping.** Remove the $10^{98}$ cap, `tiny` floor, and $x<\epsilon$ zeroing of $k$ in the kernel. At $\ell=0$, $mr=mt=250$, the cap keeps only $1.335\times10^{-8}$ of the weight. The unscaled large-$x$ branch also evaluates `exp(x)` past its floating-point range.
  The first W7 run passed the retained-fraction interval check. W7 now also reports that fraction from the capped and uncapped kernel weights.
  [Caps and floor](../../src/tool/toolkit_mod.f90#L115-L127) · [Branches](../../src/tool/toolkit_mod.f90#L748-L782)
- [D, W4, W8] **Finite cutoff.** Keep the finite source domain of the patch, $R/r_e=999999999$ for the configured `SMAX`. If continued with $|T_n(t)|\le M$ beyond $R$, the omitted contribution at $r\le R$ is at most $M i_\ell(mr)k_\ell(mR)$, from $k(mt)/k(mR)\le e^{-m(t-R)}R/t$. At $r=R$ this is $M d_\ell(mR)/(mR)\le M/[mR(mR+\ell+1)]$, since $\nu_-\ge mR+1$. For $m_{\rm goal}=0.2$ and $r_e=1$ this is below $4.1\times10^{-20}M$.
  For a true terminal cell to $s=1$, use the certified outer tail and take the inner contribution at infinity by its zero limit for bounded dry $T_n$ and positive mass. The massless limit is pointwise on finite cells. On an infinite cell it also needs an integrable massless majorant, which bounded $T_0$ alone does not give.
  [Grid cutoff](../../tests/CI/para_panel.f90#L101-L102) · [Native sums](../../src/theory/spin_integration_mod.f90#L412-L420) · [Patch suffix initialization](equilibrium_green_iterated.patch#L696-L702)

## First dispatcher run

- [D, W5] Candidate causes were an amplitude error and an inverted radius ratio. With $f(x)=xe^{-x}i_\ell(x)$, division gives the prefactor $y/x$. The old expression gave a factor $(x/y)^2$ relative to the correct transfer. At $\ell=0$, $(x,y)=(4,13/3)$, the gap is exactly $25/169$, matching the logged `0.14792899408284023668639053254437869822`.
- [D, W4] Candidate causes were quadrature order or optical truncation, and the growing transfer. Independent composite Simpson integration in the optical coordinate, with the old prefactor as the only change, gave `0.09007978481657099` versus W4's `0.09007978531960155`. The case was dry outer, $\ell=20$, $m=1/25$, $r_e=1$, $s\in[0.99,1-10^{-9}]$. Panel doubling changed the estimate by $3.8\times10^{-10}$.
- [D, W2] Candidate causes were the transfer error and an infinite-domain integration or precision warning. The old growing transfer creates a derivative jump at $mt=1$ in the finite case $\ell=2$, $m=3/4$, suffix anchor $13/10$. Independent integration also gave a $0.05621$ relative discrepancy for the old transfer at $\ell=8$, $m=6$, $r=5/4$. The original log suppressed the message, so its trigger remains unknown. The revised check displays it and charges both analytic tail bounds to the original $10^{-25}$ budget. For the Gaussian source each omitted tail after $T=16$ is at most $e^{-T^2}/[2(2\ell+1)]$, by the bounds on the diagonal and transfers.

## Integration design

```mermaid
flowchart LR
  accTitle: Shared scalar Green evaluation
  accDescr: A route supplies its kernel and transfer factors to the shared moment, sweep, and point evaluation bodies.
  route[Route kernel] --> moments[Cell and partial moments]
  moments --> sweep[Prefix and suffix sweeps]
  sweep --> points[Point evaluation]
  moments --> points
```

- `cell_route_powers` supplies a kernel kind plus its order or powers. `prepare_cell_rule` keeps the cubics and grid geometry cached. Yukawa moments and node transfers also depend on $mr_e$, so include it in their cache key and saved point-evaluation state.
- Parameterize `cell_kernel_moments`, `matter_piece_moments`, `cell_green_column` and `green_radial_modes` with the same weights, transfers and slopes. `cell_green_targets` adds an even-Legendre scalar route. `green_evaluate` applies the scalar sign, angular normalization and $e^{-\gamma/2}$ in the massive route, with the corresponding derivative factors.
- Reuse search `rg -n 'bessel_even_tables|spherical_i_series|spherical_k_value|gauss_legendre_refined|verify_massive_scalar_source' src wolfram records/core/equilibrium_green_iterated.patch`. No Fortran functions added here. Extend the positive-series body in `toolkit_mod.f90:592` and the polynomial/recurrence logic in `:716–783`. Its current outputs are unscaled and clipped. The existing refined Gauss body is in the patch at lines 2148–2191. The new Wolfram evaluator checks explicit scaled expressions and uses independent built-in Bessel functions as reference.
- Outside the kernel, carry the scalar in the centre/pole/equator first integral, radius and rotation conditions, matter prefactors and EOS-piece evaluation. Carry $A^4$ in matter terms, the scalar potential in metric sources, scalar gradients in the rotating $\psi$ source, and the transformed scalar's gamma derivative terms. Resolve optical layers before matter condensation if the existing fixed EOS-node rule cannot resolve them. The pure-moment bound does not cover EOS approximation or nonlinear convergence. The existing scalar relaxation floor is outside the Green map. [First integral](../../src/theory/spin_updates_mod.f90#L303-L315) · [Radius and rotation](../../src/theory/spin_updates_mod.f90#L55-L61) · [Metric sources](../../src/theory/spin_integration_mod.f90#L148-L217) · [Relaxation floor](../../src/theory/spin_relaxation_mod.f90#L385-L401)
