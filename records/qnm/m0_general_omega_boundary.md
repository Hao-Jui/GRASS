# Characteristics, boundaries and frequency structure

Continuation of [the formulation](m0_general_omega.md), 2026-11-15.
Outgoing complex-frequency exterior only; no finite real closure is derived.

## 4. Principal characteristics and independent data

The principal symbol is local, away from the axis, centre and density-zero
surface. Curvature, rotation gradients and gravitational forces are lower order.
In a fluid orthonormal rest frame, write frequency sigma and spatial covector
q_i. For variables (delta e,delta v_i), the four-row principal matrix is

    [-sigma, (e+p) q_j; c_s^2 q_i, -(e+p) sigma delta_ij].

Its determinant is `(e+p)^3 sigma^2(sigma^2-c_s^2 q.q)`.
Thus two transverse/vorticity transport characteristics and two acoustic
characteristics. Covariantly the factors are `(u.k)^2` and
`(u.k)^2-c_s^2 (g^ab+u^a u^b)k_a k_b`.
For m=0, u.k=-U omega: no Omega-dependent corotation divisor for omega!=0,
including differential rotation. This does not exclude inertial-mode spatial
degeneracies after lower-order variables are eliminated. Keeping v,xi and
delta Omega avoids that elimination. The displacement kinematics adds two
algebraic-in-space time rows, the EOS one algebraic row; these add no spatial
incoming characteristics. At omega=0 retain the local integrated constraints.

| Part | Independent count | Data interpretation |
|---|---:|---|
| Lorenz-reduced metric | 10 second-order wave rows | 20 local normal Cauchy data |
| Lorenz constraints and subsidiary equation | 4 | remove 8 Cauchy data (C and normal derivative) |
| Residual vector gauge | 4 second-order fields | fix/quotient 8 gauge Cauchy data |
| Physical metric | 2 polarizations | 4 Cauchy data; 2 outgoing amplitudes |
| Fluid acoustic | 2 characteristics | 1 material surface condition; centre regularity |
| Fluid vorticity | 2 advected characteristics | no meridional inflow boundary on a circular background |

These are local counts per tangential function, not a finite total for the
rotating two-dimensional PDE. Four constraints are not four independent
extra elliptic matter equations. In a radial marching count C=0 on one
surface alone is insufficient: the subsidiary equation also has normal data.
For a boundary formulation enforce C throughout and supply a compatible
gauge prescription; do not assume outgoing/regularity excludes vector modes.
No particular discretised row replacement or global complementing-condition
theorem is established by this principal count.

### Centre and axis

Use cylindrical (t,varpi,z,phi) near the axis. Every coefficient below is
smooth in (varpi^2,z):

    k_tt,k_tz,k_zz: even scalars;
    k_tvarpi,k_zvarpi = varpi times smooth;
    k_tphi,k_zphi = varpi^2 times smooth;
    k_varpiphi = varpi^3 times smooth;
    k_phiphi = varpi^2 F, k_varpivarpi = F+varpi^2 G.

This is ten regular coefficient functions (3+4+1+2), with the final pair
enforcing elementary flatness, rather than ten independently chosen Neumann
conditions on coordinate components. Scalars delta n,delta h,delta Omega are
even; xi^varpi,v^varpi=O(varpi), xi^z,v^z even; delta j=O(varpi^2).
The centre is the ordinary smooth Cartesian vertex, not an internal physical
boundary: require the same coefficients smooth also in z. No extra arbitrary
centre source or point mass/spin is permitted. A spherical-harmonic expansion
then selects the regular solid-harmonic branches rather than singular ones.
No equatorial reflection symmetry is imposed on the full m=0 sector; an
equator-even F-branch calculation may impose its tensor parities separately.

In the spherical limit, l>=2 polar has four first-order physical radial rows:
two regular centre amplitudes, one Delta p=0 surface condition and one
no-incoming-wave condition (overall normalization free at an eigenfrequency).
Axial has one second-order master: one regular centre amplitude and one
outgoing condition. Its fluid vorticity is stationary at Omega=0, so absent
for nonzero omega. Radial l=0 has one regular centre amplitude and one surface
condition. These are the actual physical counts after the metric constraints
and gauge quotient, not counts of all ten coordinate components.

Exceptional l=1: the trace-free rank-two harmonic has factor
(l-1)(l+2)=0. Directly, Y_10 is proportional to cos(theta), and
D_A D_B Y_10=-q_AB Y_10;
its trace-free Hessian and its epsilon-rotated axial tensor vanish directly.
The script's norm-factor substitution is a consistency check of this fact.
There is no spin-two vacuum radiation in either parity. Polar l=1 still
contains internal acoustic dipole p modes; translation of the whole star is
a zero-frequency centre-of-mass/gauge sector, fixed by an asymptotic COM
choice. One acoustic pair remains after constraints and gauge. Axial l=1
has a stationary differential-rotation/current sector and exterior delta J;
at nonzero omega its spherical fluid transport gives delta j=0 and its
vacuum metric is pure gauge. l=0 exterior delta M is likewise stationary.
For nonzero-frequency isolated modes delta M=delta J=0. At finite rotation
different l and spherical polar/axial labels couple; only the asymptotic
spin-two radiation count and the m=0 label survive unchanged.

### Surface and interfaces

For the material surface F=0, its coordinate displacement obeys
delta F=-xi^A partial_A F and v=s xi; it is not a fixed reflecting wall.
The single mechanical condition is

    Delta p = delta p+xi^A partial_A p = 0.

It supplies one condition for the normal acoustic pair. For inviscid matter
there is no tangential traction/velocity condition. At a surface where n,p
vanish, interpret this as the regular interior limit; a formal substitution
n=0 in the multiplicative EOS row supplies no replacement boundary condition.
The Lagrangian induced metric and extrinsic curvature agree across the
displaced surface (Darmois/Israel with no surface layer). Metric matching
connects interior and exterior data; it is not an additional independently
specified value and derivative on each side. Lorenz constraints have no
distributional surface source for this matching.

A density jump or phase transition would require an interface displacement,
Lagrangian traction matching and metric matching there. Slow versus rapid
phase conversion changes the material/chemical interface condition; neither
is covered by this smooth-EOS derivation. The current neutral refusal of
n_PT>0 is retained, not bypassed. A mass-shedding cusp similarly lies outside
the smooth material-boundary count.

### Outgoing infinity

Let R be asymptotic areal radius and M the ADM mass. The leading null eikonal
from g_tt=-1+2M/R+O(R^-2), g_RR=1+2M/R+O(R^-2) gives
R_*=R+2M log(R/R0)+O(R^-1), so in asymptotic Cartesian components

    bar{k}_ab = exp(i omega R_*) A_ab(theta)/R + O(R^-2 exp(i omega R_*)).

The leading Lorenz equation is k^a A_ab=0 for the trace-reversed amplitude,
with null outgoing k^a. Ten outgoing metric amplitudes minus four Lorenz
relations minus four outgoing residual-gauge amplitudes leave two physical
TT amplitudes. Setting the two physical incoming amplitudes to zero is the
radiation condition. Fix/quotient the remaining four gauge amplitudes too;
they are solver fields, not two additional polarizations. In spin-weighted
harmonics the physical amplitudes begin at l=2, m=0.

An ordinary rotating-star exterior is not exactly Kerr: higher background
multipoles enter subleading equations and couple angular harmonics. No
separated Kerr/Teukolsky exterior is substituted. The displayed leading
outgoing form is the general asymptotically flat result; a complete rotating
exterior Dirichlet-to-Neumann map is not derived here. For a spherical master
with V=f[l(l+1)/R^2+v3/R^3+...], f=1-2M/R,

    Z_out=exp(i omega R_*)[1+i l(l+1)/(2 omega R)+O(R^-2)].

This inverse-frequency far-field series is explicitly nonuniform as omega->0.
The small-frequency comparison must use an overlap expansion, not set omega=0
termwise at infinity. For damped modes Im omega<0 the outgoing solution grows
on the real R axis; define it by analytic continuation of the outgoing
resolvent from Im omega>0 (or a compatible complex radial contour). A
decaying real-axis Dirichlet value is not the QNM condition.

The small-frequency overlap derivation, exact checks and curved-exterior
scope limit are in [the exterior continuation](m0_general_omega_exterior.md).

## Frequency dependence and branch identification

With all 17 fields retained, each local coefficient is polynomial in
s=-i omega of degree at most two: the Ricci/Lorenz rows contain second time
derivatives, Euler and v-s xi first derivatives, the local constraints and
EOS degree zero. Thus a constrained quadratic operator pencil, with singular
highest-degree block; it is not an ordinary invertible-mass omega^2 problem.
The explicit s xi and s delta q_A rows refute an omega^2-only claim for these
variables. Eliminating velocity can hide some odd powers; eliminating delta
Omega or exterior fields introduces inverses or nonpolynomial dependence.
An exact outgoing exterior map is frequency dependent, so its finite interior
realisation is a nonlinear QNM spectral problem even when the bulk pencil
is quadratic. No claim of a finite polynomial outgoing map is made.

For real omega a scalar radiative master has Green boundary form
`Z1* d_*Z2-(d_*Z1)* Z2 = 2 i omega A1* A2` at outgoing infinity.
This is nonzero. The adjoint exterior condition is incoming. QNM functions
also generally grow at real-axis infinity and are not square-integrable
in a positive radiative-energy norm. Therefore this outgoing problem is not
self-adjoint in the radial W inner product or an ordinary positive L2 energy
inner product. A formal conservative/symplectic bulk pairing does not change
that boundary fact. No claim excluding specialised indefinite QNM bilinear
pairings is needed. Real background coefficients give the outgoing symmetry
omega -> -omega*, not a generic +/- omega pair in the same outgoing domain.
The nonradiative l=0 radial W result in the limits record is the exception.

The full sector contains axisymmetric f/p acoustic branches, axial-led and
hybrid inertial branches, spacetime w modes, and the constrained stationary
degeneracies at omega=0. A cold barotrope has no separate buoyancy g-mode
restoring force; its zero-frequency degeneracy is not an extra finite-frequency
g spectrum. Identify the quasi-radial F branch by continuation from the
nodeless l=0 spherical fundamental with a fixed normalization and displacement
overlap, resolving avoided crossings by the eigenfunction continuation.
It is not defined as the smallest nonzero frequency: inertial modes may lie
below it. This lane derives the operator and identification rule, not a mode
frequency or a numerical continuation.
