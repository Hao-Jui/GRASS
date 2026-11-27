# EOS-adapted approximation on the native perturbation grid

_2026-11-26 · GRASS base `12cab1f7` · spherical Schwarzschild exterior · Part A and scratch Part B._

**ADAPTED-WINS.** On native quadratic elements the fractional-only tail basis gives
F widths of −0.73848 for MPA1_SR and +0.64896 for SLy_SR at 801 nodes. Im is reported
in code units times $10^9$ throughout. The continuum monopole value is zero.

Derive the endpoint and interface behaviour, replay P0, then compare basis and integration changes
on the native 801 and 401 grids. Test the leading candidate across EOS and donors. In the archived
production state vary one approximation per pole with matched metric stencil and stress moments.

## A1. Surface and interface regularity

[D] Put $H=\log h-\log h_s$, $d=r_*-r$, $d_+=\max(d,0)$ and $q=1/(\Gamma-1)\ge1$.
At a simple surface $H=g_*d+O(d^2)$ with $g_*=(\log a)'_*>0$ for spherical lapse $a$.
The analytic tail gives $n\propto(\exp H-1)^q$, $w=e+p=hn$,
$p\propto(\exp H-1)^{q+1}$ and $c_s^2=(1-e^{-H})/q$. Thus $w\sim d_+^q$,
$p\sim d_+^{q+1}$ and $R_e=w/c_s^2\sim d_+^{q-1}$. The quotient by the leading
power is regular on the wet side to the differentiability of the first integral.
[EOS API](../../src/core/eos_mod.f90#L462) · [Product moments](../../src/tool/toolkit_mod.f90#L1126)

[D] Let $K$ collect the volume and metric terms in the fractional number compression.
Then $\delta H=g\xi-c_s^2(\xi'+K)$, $\delta e=R_e\delta H$ and $\delta p=w\delta H$.
A finite nonzero surface displacement gives $\delta H_*=g_*\xi_*$. Eulerian density and
pressure have powers $q-1,q$. Lagrangian density and pressure have powers $q,q+1$ for
bounded compression. At $q=1.25$, Eulerian density is continuous with a divergent derivative
and pressure is $C^{1,0.25}$ across the surface. At $q=1$ density steps and pressure has a corner.
[Displaced stress and Euler row](bilinear_l0_falsifier.md#L66)

[D] In the static orthonormal frame, the trace-reversed density load multiplies
$u_a u_b+g_{ab}/2$. The normal principal part integrates it twice. The $tt,rr,\theta\theta$
profiles generically contain $d_+^{q+1}$, with second jets $C^{0,q-1}$ for $1<q<2$.
The $tr$ profile first gets $d_+^{q+2}$ through momentum or a first derivative of a diagonal
response. The leading spatial load is isotropic, so it cancels in the archive's anisotropy
envelope. Background potentials have a possible $d_+^{q+2}$ term, with second jets of class
$d_+^q$. Some coefficients vanish in spherical symmetry. In rotation the density load can
also reach $t\varphi$ and the corresponding derivative is normal to the surface.
[Archive basis](bilinear_l0_falsifier.md#L98) · [Metric principal row](surface_rows_design.md#L32)

[D] In the analytic tail, hydrostatic balance and $w_H=w+R_e$ reduce the pressure and buoyancy
terms divided by $w$ to $\delta H'$. The indicial equation for the material map is
$d\,\partial_d\xi+q\xi=q\delta H/g_*+O(d)$. Its bounded branch has a finite surface value and
excludes $d^{-q}$. On exact spherical TOV write $e\sim E d^q$ and $b=e^\alpha$.
Then $g_{\rm sing}=-4\pi b_*^2 E d^{q+1}/(q+1)$ and
$(h_{tt}/a^2)_{\rm sing}=2\xi_*g_{\rm sing}$ from the $tt$ row. The derivative
of $\delta H-h_{tt}/(2a^2)$ has no $d^q$ term in the bounded branch. Thus the
$g_{\rm sing}\xi_*$ forcing cancels in $\delta H-g\xi$, leaving $d^{q+2}$ as
the first possible noninteger term in spherical $\xi$. The rotating normal and tangential
equations need a separate cancellation check.
[Curvature coefficient](surface_metric_rows.md#L24) · [Euler row](bilinear_l0_falsifier.md#L66)

[D] Table panels are smooth in $H$. The log-space PCHIPs for $e(H)$ and $p(H)$ match first
derivatives at ordinary knots. They can jump in the second derivative. The separate $dp/de$
interpolant is continuous there and can have a slope jump. Consequently $\delta e$ can have
a first-derivative kink, $\delta p$ a second-derivative kink, and the radial $\xi$ a
second-derivative kink. A response-slope jump supplies a one-sided cubic in the metric.
A jump in a source value would supply a one-sided quadratic. The tail join matches the
prescribed pressure and tangent and can carry the loader's reported energy offset. The
phase-transition detector flags finite-width segments whose PCHIPs still share slopes.
The archived displacement solver refuses marked transitions. A true discontinuity would
need interface matching. $H(r)$ is a regular first-integral field to the order of the background
jets. The Eulerian stress is an EOS composition and metric/displacement contain integrated
responses. In the table, $e_H=R_e$ and $p_H=w$ hold to the thermodynamic consistency of
the separately interpolated quantities.
[Table and join](../../src/core/eos_mod.f90#L79) · [Response](../../src/core/eos_mod.f90#L664) · [Transition refusal](../../src/qnm/quasiradial/displacement_qnm_mod.f90#L125)

[D] For a non-reproduced surface term $d_+^\beta$ at fixed cut fraction, scaling the cut
element to unit width gives local value error $O(h^{\min(k+1,\beta)})$ and derivative error
$O(h^{\min(k,\beta-1)})$. The local derivative $L^2$ norm adds $h^{1/2}$. Smooth parts
require the actual $k+1$ derivative. A resolved layer of thickness $L\sim n h$ gives nominal
relative $O(n^{-(k+1)})$ in values and $O(n^{-k})$ in derivatives, with constants set by
the internal EOS scales. Integer powers can be reproduced at a matched endpoint. Pole
errors do not inherit the local exponents directly.
[M] The MPA1_SR tail spans 4.1 native cells at 801. Archived P2/P3/P4 widths are
−17.1477/−4.9474/+0.7533. Surface subdivision improved width by 16.9–34.0×, and the controls
away from the surface moved it by at most 0.033%. [C] Higher degree resolves enough of
the pre-asymptotic layer error for the common signed remainder near +0.7 to become visible.
The stated attribution would fail if a comparable order change wholly outside the layer
gave the same gain. The archived off-layer check used subdivision.
[Discriminators](l0_discriminators.md#L25) · [Tail width](surface_rows_design.md#L190)

## A2. Fixed-node representations

Let $x=1-r_e/\sqrt{r^2+r_e^2}$. A replacement of the first interior cardinal uses
$B=(F-I F)/(F-I F)(x_m)$, $u=Iu+B[u_m-Iu(x_m)]$. Here $I$ interpolates through
the other native element nodes, including both endpoints. The archive's frame and carrier
are applied to both test and trial fields. Each native coefficient remains independent.
For P2 the common span contains affine functions and loses generic quadratic reproduction
when $B$ changes. The corresponding local smooth error is $O(h^2)$ in values and $O(h)$ in
derivatives. Generic error can dominate the gained fractional reproduction.

| Representation | Definition, order and data |
| --- | --- |
| (a) Polynomial | Cardinal $\mathbb P_k(x)$ through $k+1$ existing nodes per element. The smooth order and endpoint bounds are those of A1. P3/P4 have the same assembled count as P2 and a wider band. |
| (b) Tail-power bubble | Use $F=(x_*-x)_+^{q+1}$ for lapse and spatial trace and $(x_*-x)_+^{q+2}$ for momentum and anisotropy. On a table, activate an element when its first interior node is wet and its right edge is below the join in enthalpy. This includes the join element. The analytic comparison has one adapted exterior-most wet element and no join. Constant-coefficient powers in the span are reproduced. The next fractional term and lost polynomial degree remain. |
| (b/c) EOS-response bubble | Use the same support with $F''(x)=R_e(H(x))$ or $F''(x)=w(H(x))$ in the respective channels. The supported elements include the actual continuation across the join, integrated with knot cuts. This reproduces a constant-coefficient principal particular solution plus the retained polynomial, to panel accuracy. Varying prefactors leave a one-power-higher term at the surface and residuals at interior knots. |
| (c) Composed integration | Hold the polynomial basis fixed. Integrate the weak $w,p,wc_s^2$ factors using EOS-product weights for $w,p$ and the pointwise quotient $wc_s^2/p$ in the last channel. Use the same rule in both signed mixed legs. This addresses the EOS-factor quadrature error to the accuracy of condensation and panels. The baseline already composes with the EOS pointwise. The new parts are the knot cuts and pressure/enthalpy-product moments. |
| (d) Interior variable | Use $t=(H/H_j)^{1/m}$ on the tail. For MPA1_SR take $m=4$, so $R_e\,dH$ begins at $t^4dt$. The same trials and exact measure give the same integrals. General real powers still need weighted moments and panel breaks. A quadratic in $H$ has the same leading span as radial P2. A quadratic in $t$ generally loses affine radial reproduction. No independent prototype. |
| (e) Particular-solution lift | Add $(1-I_2)\mathcal G_E[8\pi A^{-1}(u_a u_b+g_{ab}/2)R_e\delta H]$ to P2, where $\mathcal G_E$ inverts the principal normal second derivative with homogeneous element traces. $A$ includes the coordinate and frame conversion. The added shape is tied to existing fluid coefficients and vanishes at all nodes. This retains P2 at fixed independent dimension and requires a signed coupled transformation. Deferred because (b) can test the leading shape at lower cost. Reopen if loss of smooth curvature prevents a robust fixed-dimension gain. |

[D] For the EOS bubble on $0\le t\le1$, its negative-curvature Green primitive is
$(1-t)\int_0^t yR(y)\,dy+t\int_t^1(1-y)R(y)\,dy$. The endpoint residual gives the same
span as $F-I_1F$. Positive wet response ensures a nonzero P2 midpoint denominator.
For cut fraction $\theta\to0$, midpoint normalization alone gives derivative energy
$O(1/\theta)$. The tested wet-interior support rule excludes that limit. P4 replaces
the same single interior function on the same support with either the wrong powers
$q+3,q+4$ or generic $t(1-t)(1+t-t_m)$. Degrees of freedom and band are identical.

[C] The fractional-only power candidate preserves the ordinary polynomial when the leading
wet powers are integral, including the smooth analytic controls. An integer one-sided
power can still leave a defect at a cut inside an element. The unrestricted power
variant is retained as a control for this decision.

[D] On cubic elements the same replacement interpolates through the endpoints and second
interior node. It preserves P2 and has smooth local value and derivative errors of order
$h^3$ and $h^2$, respectively. Conditioning depends on the interpolation residual at the
replaced node. Both fixed-degree replacements retain the original sparsity.

[D] The EOS response needs point enthalpy and its surface slope plus the EOS table.
Its normalizations and basis jets can be cached across frequency calls.

## A3. Production prediction

[C] The leading limiter is the collocated metric representation of the coupled surface rows.
The five-hat deposit already uses EOS products. The principal identity on uniform $s$ is
$D_7 u=\sum_{j=-2}^2 k_j \langle u''\rangle_{i+j}$.
Test higher deposit quadrature with the same hats. Match a wider principal difference
stencil to its own hats for all matter, source and background-curvature moments.
The paired change diagnoses the principal representation jointly. Vary weak Euler
quadrature and radial trial extent independently. A substantially larger gain from
either alone would refute the prediction.
[Principal identity](surface_rows_design.md#L52) · [All-exact replay](neon_checks.md#L5)

## B. Scratch measurements

[M] P0 reproduced the archived quadratic at −17.14749085, with the historical P2/Q4 surface
pin giving −17.14768250/+0.75327407. The pin moved an existing coordinate by $5\times10^{-10}$
in these replay cases. Every P1–P4 comparison uses the native coordinates. The prototype uses
trial order 8 and the same $4N$ independent metric coefficients and 9 displacement coefficients
at each $N$. P2, P3 and P4 in the table denote polynomial degree.
[Measurements](surface_basis.tsv)

| Basis | F 801 | F 401 | H1 801 | H1 401 |
| --- | ---: | ---: | ---: | ---: |
| Plain P2 | −17.14811 | −235.15171 | −7.78498 | −19.74376 |
| Fractional-only power P2 | −0.73848 | −112.60390 | −11.84744 | −93.06659 |
| EOS response P2 | +4.40027 | +9.38958 | −8.42452 | +6.88986 |
| EOS products P2 | −17.21954 | −234.90040 | −7.76411 | −19.81650 |
| Plain P3 | −4.94753 | −74.52081 | −4.78970 | −21.58572 |
| Power P3 | −3.35366 | −31.76388 | −5.31343 | −9.55933 |
| EOS response P3 | −1.40302 | +5.35956 | −6.04234 | +10.39468 |
| EOS products P3 | −5.02402 | −74.26422 | −4.76900 | −21.65781 |
| Plain P4 | +0.75154 | −7.74829 | −5.42061 | −7.77488 |

[M] At 801 the P2 power replacement changes F Re from 2.438511940926 to 2.438511839524.
At 401 the response bubble cuts the P2 error by 25.0×, and the power bubble by 2.09×.
The cubic response crosses the threshold at 801. The response bubble costs repeated
partial-element EOS products in setup. The baseline and power P2 F runs take
1.43/1.33 s including setup at 801 and 0.061/0.052 s for pole evaluation. The response
P2 takes 1.74 s and 0.179 s, respectively. Per-case timings include concurrent background
work on the host and serve as cost readings.

[M] The seed Schur 2-norm condition for P2 plain/power/response F is $3.883/3.917/3.934
\times 10^7$ at 801 and $3.399/3.540/3.890\times10^7$ at 401. The smallest singular
value is taken at the common real seed, where the matrix is invertible. F and H1
have zero and one displacement node, respectively. Over P1 the volume, transfer
and Schur structure defects are at most $2.05\times10^{-17}$, 0 and $2.92\times10^{-14}$.
The reduced residual is at most $3.83\times10^{-15}$. The TSV carries Re, seed SVD,
metric rcond, constraints, wall and RSS for every pole. H1 is report-only.

### P2 and P4

| F at 801 | Plain P2 | Fractional-only P2 | Unrestricted P2 power |
| --- | ---: | ---: | ---: |
| SLy_SR exact TOV, $e_c=10^{15}$ g cm$^{-3}$ | −3.91608 | +0.64896 | |
| MPA1_SR evaluated Green supply | −19.74599 | −3.33656 | |
| Analytic $q=1$ | +0.05680456 | +0.05680456 | +0.10531822 |
| Analytic $q=2$ | −0.00011751 | −0.00011751 | +0.00040936 |

[M] SLy_SR's archived donor reproduced the radius 11.1222196976 km within
$7.5\times10^{-9}$ km. The integer guard retains the analytic bases. The $q=1$ result
is marginal against 0.057. Unrestricted power fails $q=1$ and marginally misses $q=2$.
The Green donor gives a 5.92× improvement with a width magnitude above 2.

[M] On the same three MPA1_SR elements the wrong-power and generic skew controls give
−256.86341 and −961.23776. The two controls and the fractional-only P2 have identical
support, band and independent unknown counts, 3204 metric plus 9 fluid. The generic
shape has the third-degree skew term in A2 and differs from the original quadratic.
The ADAPTED-WINS test uses the two exact-TOV F widths and the analytic and matched-count controls.

### P3. Archived all-exact production replay

| Substitution at 801 | Im × $10^9$ | Change | Stencil and stress pairing |
| --- | ---: | ---: | --- |
| R1 replay | −16.53885 | | D7 and five hats |
| Scratch quadrature switches at defaults | −16.53853 | +0.00032 | Preserved, D7 and five hats |
| Stress integration, 4→8 crust Gauss, 6→8 condensation | −16.53550 | +0.00335 | Preserved, D7 and five hats |
| Weak Euler panel quadrature, 4→8 | −16.63292 | −0.09407 | Preserved, D7 and five hats |
| Displacement trials, $j_{\max}$ 8→12 at $k_{\max}=3$ | −16.46172 | +0.07713 | Preserved, D7 and five hats |
| Centred principal $D_{ss}$, 7→9 | −21.86136 | −5.32250 | Preserved on surface rows, D9 and seven hats |

[M] R1 reproduces Re 2.4385118946973221. D9 and its Peano kernel change together in
the centred second derivative, both stress channels and S4 curvature moments.
The first derivatives and one-sided boundary formulas are the same. D7 block storage
and truncated curvature support invalidated two preliminary attempts. The complete
D9 support gives a TT ratio of $4.23\times10^{-10}$.

[M] The largest response is to the coupled metric stencil and stress moments.
Its sign makes this order increase a poorer approximation to zero width. Changing
trial extent reduces the Euler defect from 0.03070 to 0.01469 with only a 0.077 change
in width. The three order tests bound their observed sensitivities at this resolution.
[C] The result is consistent with the metric–stress representation setting the width.
Replacing the five-hat test at fixed D7 would change the principal pairing. For a paired row
the stress Taylor remainder from replacing a smooth multiplier by value and first
derivative scales locally as $O(h^{q+2})$ for the $w$ moment, and $O(h^{q+1})$ for
a density-response moment when that same approximation is used. These are row
estimates in the cut layer. Neither gives a signed pole shift.
[D7 identity](surface_rows_design.md#L52) · [Baseline](neon_checks.md#L5)

### Reproducibility and scratch procedures

[M] Prototype pole RSS ≤119 MiB against <1 GiB estimated. Production peak 2.34 GiB
against 2.8 GiB estimated, with 45–51 s total per pole. Swapout deltas are all zero.
Builds use the suite PID lock and two jobs. The prototype and production run single-threaded.
The evidence includes the commands, input hashes, logs, scratch source diffs and reuse search.
[Evidence](surface_basis_evidence.tar.zst) · [MD5](surface_basis_evidence.md5)

The seven scratch procedures are listed with the reuse search in the evidence
(`reuse.log`). Production scratch adds no procedures. Four 60 s Wolfram checks
cover the exact tail identities, displacement cancellation, bubble primitive and
stencil–moment pairing. A first-party watchdog wraps the runner. Symbolic checks run by the dispatcher 2026-11-26 through the watchdog: all four PASS (tail_response, displacement_coefficient, bubble_primitive, stencil_pair; logs git-ignored).
[Runner](../../wolfram/surface_basis/run_all.sh)

### Facts for subsequent work

Use the A2 fractional-only P2 definition when reproducing the winning F data. It
preserves native dimension and element reach and was active on three elements per
realistic EOS at 801. It needs a surface, a join and $q$, with the background
first integral supplying the wet support. Basis values and first jets need only
two powers and their derivatives on those elements. The Green donor remains above 2
and the two-cell MPA1_SR layer does not meet the 801-node bar. For rotation the
surface and join are ray-dependent roots of $H(s,\mu)$. A regular normal derivative
and the angular variation of shape and support enter the representation. The local
power argument assumes a nonzero surface gradient. A response primitive can include
knot cuts using EOS products, with continuity governed by the EOS and interface matching.
Rotation and marked phase transitions were untested. P3 localizes the largest
measured sensitivity to the coupled stencil and its moments, with the individual
production limiter unresolved.
