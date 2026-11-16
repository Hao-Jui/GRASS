# Lorenz compatibility and spherical vector resonances — 2026-11-15

Continuation of [A1/A2/A4](fullgr_lorenz_attainment.md); same scope/ownership.
No other full-GR lane is running; other sessions commit to `dev`.

## A3 — exact compatibility functional; conditional verdict (b)

Let `W in K_(omega,m)` and `w=T W` denote precisely A2's opposite-Fourier,
same-radial-branch partner. All integrals below are per unit Killing time,
with `sqrt(-g) d^3x`, initially on the convergent sheet, then continued.
The necessary compatibility functional for `L1 z=-C` is

```text
O_W[h] = <w,C> = Integral w^b nabla^a bar h_ab dVol
       = Integral_boundary n_a bar h^{ab} w_b dS
         - Integral bar h^{ab} nabla_(a w_b) dVol
       = - Integral h^{ab} K(w)_ab dVol
       = -1/2 Integral [h^{ab} h^w_ab - h h^w/2] dVol,
h^w_ab=2 nabla_(a w_b),   K(w)_ab=nabla_(a w_b)-g_ab div(w)/2.
```

`A3_INTEGRATION_BY_PARTS=0`, `A3_REDUCED_FUNCTIONAL=0`,
`A3_DEWITT_PAIRING=0`: arbitrary ten-component h, general m, four arbitrary
background potentials, no Einstein-fluid equation used. Surface boundary
terms cancel because h and w have common values after chart identification;
no assumption that all normal h derivatives already match is needed for this
integration by parts. Centre/axis and continued infinity vanish as in A2.
The infinity product is outgoing `exp(-2i omega R_*)` times a symbol; it is
not discarded as a decaying real-axis QNM expression. A C1 gauge may remove
a jump of C while preserving matching values; no delta source is introduced.

For any admissible common gauge v, `C[h+Gv]=C[h]+L1 v` (G3), and A2 gives
`O_W[h+Gv]-O_W[h]=<w,L1 v>=0`. The obstruction is therefore a functional
of the physical gauge class, not of the initially chosen chart extension.
Quotienting K in the unknown z changes neither this functional nor the range.

It is a genuine compatibility condition; the ungauged Einstein-fluid rows
do not give the assertion `O_W[h]=0` as a gauge/Noether identity. In particular:

- `E[h,V]=0` implies `M[h,V]=-K(C)`, not `M=0`. Applying G3's subsidiary
  equation `L1 C=0` here would incorrectly assume the reduced equations.
- `ASSUMED (lane E)` linearised Bianchi/conservation fixes `div E` through
  fluid residuals; on an ungauged solution this is0=0, not a condition on C.
- `ASSUMED (lane G/E)` `(h^w,V_w)` is a pure-gauge physical solution, with
  `V_w=w.grad p/H`, `xi_w=-q.w`. Since L1 w=0 it is also Lorenz. Pairing an
  Einstein-fluid residual with this gauge solution is the Noether identity;
  it is not the displayed DeWitt overlap of h with h^w. The latter is not a
  positive norm and does not vanish by declaring h^w physically zero.

Precisely what is established: the reduced overlap above must be retained,
unless an additional theorem proves that physical solutions annihilate it.
There is no replacement of that condition by a homogeneous-kernel count.
No nonzero overlap on an actual stellar physical mode has been exhibited;
in particular this is not a counterexample, nor a claim of a missed mode.
If all solutions at a vector resonance are gauge, the obstruction vanishes
there by the gauge-class argument; a vector resonance alone proves no failure.

`ASSUMED (Fredholm)`: the continued outgoing transmission realisation has
closed range and its full dual kernel is A2's transformed K (hence index0).
This includes the functional-space/continuation duality; formal symmetry
and a local elliptic symbol alone are not proofs of it. Under that hypothesis:

```text
K=0:                  unique admissible z; global attainment holds.
K!=0, all O_W[h]=0:    admissible z exists, affine modulo K; attainment holds.
K!=0, some O_W[h]!=0:  no admissible monochromatic z; that class has no
                      Lorenz representative in this frequency/domain.
```

The finite set of compatibility tests is a basis of the full kernel,
including all independent vectors at a multiple resonance. No generalised
eigenvector test is added: at a fixed frequency the cokernel is the ordinary
adjoint kernel. Jordan chains affect resolvent poles, not this range criterion.
No discreteness theorem or absence of vector resonances is claimed. Use
`vector-resonance set={omega!=0:K_(omega,m)!=0}`; analytic Fredholm meromorphy,
where invoked, remains `ASSUMED (Fredholm)`.

A3 falsifier of the exact formula: a nonzero coordinate IBP/DeWitt remainder
or a surviving admitted boundary flux; coordinate remainders checked0, flux
vanishing has A2's stated continuation assumptions. Falsifier of a universal
attainment claim: one physical class with some O_W!=0; NOT checked/exhibited.
Conversely, an all-physical-source orthogonality theorem would upgrade this
conditional verdict to (a); none is established by these calculations.
This scope limit is part of verdict (b), not an assertion that (a) is refuted.
Functions added in A3: none. No fluid/Einstein identity owned by E/G rederived.

## A5 — nonrotating spherical star: radial systems and determinants

Use isotropic r, `ds^2=-a(r)^2 dt^2+b(r)^2[dr^2+r^2 dOmega^2]`, a,b>0.
This is the same staged circular geometry with
`gam=1/a, rot=ang=0, warp=a b r sin(theta), mer=b^2`; no new connection.
No TOV equation is needed for the reduction. In the exterior a,b are the
vacuum background; the nonvacuum Ricci term in the interior is retained.
Write `L=ell(ell+1)`, `alpha=a'/a`, `beta=b'/b`, `k2=omega^2 b^2/a^2`.
For every `ell>=|m|`, `Y=Y_ellm` is smooth on the sphere and satisfies
`Y_theta,theta+cot(theta)Y_theta+[L-m^2 csc^2(theta)]Y=0` after removing
`exp(i m phi)`. All four vector rows were reduced with arbitrary m using
this equation and its derivative, not a finite list of harmonics.

Polar covector amplitudes:
`z_t=T(r)Y`, `z_r=R(r)Y`, `z_A=P(r)D_A Y`. All have `exp(i omega t)`.
The three radial equations, each multiplied by b^2, are

```text
0 = T''+(2/r+beta-alpha)T'
    +[k2-L/r^2-4alpha/r-2alpha beta-2a''/a]T+2i omega alpha R,
0 = R''+(2/r-beta+alpha)R'
    +[k2-alpha^2-a''/a-(L+2)/r^2+beta^2-8beta/r-3b''/b]R
    +2L(1+r beta)P/r^3+2i omega(b^2/a^2)alpha T,
0 = P''+(alpha-beta)P'+U P+2(1+r beta)R/r,
U = k2-L/r^2-2alpha(1+r beta)/r-6beta/r-2b''/b.
```

Axial covector: `z_t=z_r=0`,
`z_theta=-i m S(r)Y/sin(theta)`, `z_phi=S(r)sin(theta)Y_theta`.
It obeys `S''+(alpha-beta)S'+U S=0`. The axial harmonic is absent at ell=0.
No `div z=0` constraint is imposed: these are the full four residual-vector
components, not a Maxwell field with a separate transversality condition.

Run2 exact zeros: spherical metric; four polar separation rows; four axial
separation rows; three compact polar differences and one compact axial
difference; polar principal matrix `b^-2 I3`; axial leading coefficient b^-2.
The compact rows above were checked against the imported covariant operator,
not only against each other. m cancels from the radial systems except through L.
Curvature/rotation conclusions are not inferred from the flat A4 Wronskian.

At a smooth centre a=a0+O(r^2), b=b0+O(r^2). For T the indicial roots are
ell,-ell-1; for S they are ell+1,-ell. Spatial polar substitution
`R=R0 r^q`, `P=P0 r^(q+1)` gives the leading matrix

```text
I(q) = [[q(q+1)-L-2, 2L], [2, q(q+1)-L]],
det I(q)=(q-ell+1)(q-ell-1)(q+ell)(q+ell+2).
```

The two regular spatial leading branches are `(R0,P0)=(ell,1)` at q=ell-1,
and `(-(ell+1),1)` at q=ell+1. Thus polar has three regular solutions
(one temporal, two spatial), axial one, for every ell>=1. Smooth curved
coefficients couple higher Taylor terms but leave this regular count. The
second spatial leading branch can be mixed with the first's higher terms;
these statements count independent smooth centre data, not decoupled modes.
The script checks the determinant and both leading null vectors exactly.
Frequency terms have higher centre powers; no omega=0 problem is solved.

Exceptional ell=0: D_A Y and the axial harmonic vanish. Retain T and R only,
two second-order equations. Regular T=O(1), R=O(r); singular alternatives
T~r^-1, R~r^-2 excluded. There are two regular-centre and two outgoing
solutions. No P equation is imposed when its harmonic is absent.

Exceptional ell=1: the vector harmonic D_A Y and its axial partner are
nonzero (e.g. D_theta cos(theta)=-sin(theta)); only a rank-two tensor harmonic
would vanish, irrelevant to this vector problem. Polar regular T~r,
spatial branches `(R,P)~(1,r)` and `(r^2,r^3)` with the ratios above; axial
S~r^2. Counts remain three polar/one axial at the centre and at infinity,
for m=-1,0,1. These coordinate gauge channels must not be discarded because
physical spin-two radiation begins at ell=2.

At infinity the full vector wave system has four freely normalised outgoing
amplitudes in asymptotic Cartesian components, or three polar and one axial
per ell>=1; ell=0 has two polar. Opposite branch has the same counts. Select
only the continued outgoing solutions; count is formal ODE dimension, not
proof of absence/existence of a resonance. No numerical roots are sought.

At the stellar radius r_s define polar trace vector
`y_p=(T,R,P,b^-1 T',b^-1 R',b^-1 P')^T` and axial
`y_a=(S,b^-1 S')^T`, using the same normal orientation for both sides
(the displayed derivative is outward; reversing all last rows changes no zero).
With U_p the6x3 regular interior trace matrix and V_p the6x3 outgoing exterior
matrix, `D_p(omega)=det[U_p,-V_p]`; axial uses2x1 matrices and
`D_a(omega)=det[U_a,-V_a]`. A resonance is exactly D_p=0 or D_a=0 in an
analytic basis patch; arbitrary nonzero normalisations multiply determinants
without changing their zeros. For ell=0 use the4x4 determinant of the two
regular and two outgoing `(T,R,b^-1 T',b^-1 R')` columns. Multiple kernels
are retained; no simple-root assumption. Common value/normal-derivative
matching is exactly these trace equalities because a,b and their first jets
match at the zero-density surface. There is no fluid surface condition on z.

A5 falsifiers checked: angular dependence left in any radial row, missing
second derivative, wrong indicial factor or missing ell=1 vector harmonic.
All exact residuals0. Actual determinant zeros, their multiplicities and any
coincidence with physical stellar modes: UNVERIFIED, intentionally no roots.
Functions added in A5: none; spherical pullback parameterises the imported
generic-circular connection/L1 arrays, rather than a new geometry engine.
