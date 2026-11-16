# Weighted fluid half-space and root condition — 2026-11-15

Continuation of [C1/C2/C6 and run evidence](fullgr_complementing.md).
All symbolic checks below are in corrected combined run2, PID19723;
no additional kernel, numeric data, geometry or functions.

## C3 — retain the weight, then select the branch: PASS

Freeze all smooth coefficients at one surface point except H=h0 x^N;
divide only by the nonzero constant h0, not by the surface value H(0).
Write a=Qnn!=0, b=Qny, c=Qyy (meridional symmetric Q), and factor
exp(i eta y), eta real nonzero. For h=0 the weighted principal fluid row is

```text
L V = d_x[x^N(a V'+i b eta V)]
      +i eta x^N(b V'+i c eta V)=0,
L V/x^N = a V''+(Na/x+2i b eta)V'
          +(i N b eta/x-c eta^2)V.
```

In particular `N x^(N-1)` multiplies the COMPLETE normal flux, including
its tangential part. Removing it changes both solutions and surface data.
Under x=eps X, y=eps Y, eta=ey/eps, eps>0, multiplication by eps^(2-N)
retains both second derivatives and that differentiated weight. B2's
`(N s/g)x^(N-1)V` term acquires eps; the pressure-gradient term
`-g x^N(a V'+i b eta V)` also acquires eps. Smooth coefficient derivatives,
frame/connection terms and a normal flux containing a finite Killing
derivative acquire at least eps. The metric trace source is still lower.
Thus (s/g)V0, finite m and explicit omega derivatives do NOT survive this
boundary dilation. Their dependence inside the frozen Q(s) DOES survive;
this is fixed-frequency, large-meridional-frequency analysis, not s->0.
The full B2 relation is retained as stated in C6 and in the design.

Put beta=b eta/a, delta^2=eta^2(ac-b^2)/a^2, nu=(N-1)/2, and
`V=exp(-i beta x) U`. Direct differentiation gives exactly

```text
L V/(a x^N exp(-i beta x))=U''+(N/x)U'-delta^2 U.
R=exp(-i beta x) 0F1(;nu+1;delta^2 x^2/4)
 =C exp(-i beta x) x^(-nu) I_nu(delta x),
D=exp(-i beta x) x^(-nu) K_nu(delta x),
C=Gamma(nu+1)(2/delta)^nu.
```

For delta!=0 these span the solution space; the exact pulled-back Wronskian
is `W[R,D]=-C exp(-2i beta x)x^(-N) !=0`. Branches of powers are fixed
continuously with Re(delta)>0 when the proper split of C4 holds. The cited
DLMF I/K equation, Wronskian and series imply these expressions; the driver
checks the conjugation, C6 equations, series coefficients and Wronskian
pullback, not a numerical fit or a new special-function implementation.
The indicial polynomial is `a r(r+N-1)`, roots0,1-N; log at N=1.
For completeness delta=0 gives exp(-i beta x) times {1,x^(1-N)}, or
{1,log x} at N=1. That repeated-root case cannot have a proper split and
does not occur for admitted rigid Q. The two zero-discriminant ODE checks
are exact0; no singular delta->0 formula is substituted into K.

The regular space is exactly `V=A R`, with free V0=A and
`V1=-i beta A`. Define a surface functional extracting the singular flux:

```text
Breg[V]=lim_(x->0+) x^N(a V'+i b eta V).
Breg[R]=0,
Breg[D]=-a 2^nu Gamma(nu+1) delta^(-nu) !=0.        (fluid determinant)
```

Derivative identity `d[x^(-nu)K_nu(delta x)]/dx
=-delta x^(-nu)K_(nu+1)(delta x)` and DLMF10.30.2 establish the limit:
nu+1=(N+1)/2>0 for EVERY N>0; Gamma(nu+1)>0 is finite. At N=1 it is -a.
For 0<N<1 the excluded solution can have a finite value plus x^(1-N),
but its derivative is O(x^-N); bounded V alone is not regular. At N>1
the leading singular power diverges. Resonant subleading logs do not alter
this flux test. This is a homogeneous branch-selection symbol, not an
extra physical pressure condition alongside B2.

Real-frequency definite Q first: ac-b^2>0 and beta real, choose delta>0.
R contains `C x^(-N/2)exp[(-i beta+delta)x]/sqrt(2 pi delta)` with nonzero
coefficient; D is asymptotic to
`sqrt(pi/(2delta))x^(-N/2)exp[(-i beta-delta)x]`. So regular R grows and
the unique decaying D fails Breg=0. Negative-definite Q works identically;
the sign of a changes the determinant, not its nonvanishing.
Complex symmetric Q requires the C4 root split before that last assertion
is used: Re(delta)>|Im(beta)| makes D uniquely decaying and R growing by
the same nonzero-coefficient asymptotics (DLMF10.40, Re(delta)>0).

Falsifiers checked: loss of the N-weight flux, surviving (s/g) term at
leading dilation order, a wrong conjugation/indicial polynomial, or zero
fluid determinant under a!=0,N>0,delta!=0. Eleven exact groups0,
`egal_fullgr_complementing.wl:63-100`; analytic nonvanishing uses the stated
Gamma domain and powers. The growth assertion is conditional on C4; a
general complex counterexample is deliberately tested there. No new function.

## C4 — proper ellipticity in two meridional dimensions: PASS on admission

With the convention exp(i lambda x+i eta y), the exact characteristic roots
of `a lambda^2+2b eta lambda+c eta^2=0` are
`lambda_+=-beta+i delta`, `lambda_-=-beta-i delta`.
For an arbitrary complex symmetric Q with a!=0, the necessary and sufficient
pointwise split condition (one upper and one lower root, both signs of eta) is

```text
Re sqrt((ac-b^2)/a^2) > |Im(b/a)|,                  (C4 criterion)
```

choosing the square root with nonnegative real part. Equivalently
`Im(lambda_+) Im(lambda_-)<0`; after multiplication by |eta| this says
`Re(delta)>|Im(beta)|`. The exact real-algebra equivalence is checked by
quantifier elimination, not inferred from a determinant count. Changing
eta's sign negates the root set and preserves the split criterion.
In two dimensions no-real-null means only that neither root is real;
it does not determine how many roots lie in either half-plane.

Exact refutation of that insufficient GENERAL implication:

```text
Q=[[1,-2i],[-2i,-3]], det Q=1,
|k.Q.k|^2=(k_n^2+k_y^2)(k_n^2+9k_y^2)>0 for real k!=0,
eta=1: characteristic=(lambda-i)(lambda-3i).
V=exp(-2x)0F1(;(N+1)/2;x^2/4), h=0.
```

Both roots are upper; this nonzero V is regular at0, Breg=0, and decays
like exp(-x)x^(-N/2), every N>0. There are two decaying scalar solutions,
one regularity condition, and a surviving amplitude. This displayed solution
is a genuine counterexample for arbitrary elliptic complex symmetric Q,
including nonsingular det Q, not a sampled rational pre-screen. The Q is
not the stipulated rigid-barotropic IL Q; it does NOT refute verdict(a).
For a formulation admitting arbitrary complex Q, C4 would be ADDITIONAL.

Here the already-established rigid cold-barotrope input is much narrower:

```text
Q=[s^2 I-w w^T]/[s(s^2-kappa^2)],
w=(w_n,w_y) real, kappa^2=w_n^2+w_y^2, s!=0, s^2!=kappa^2.
lambda_+/-=eta [w_n w_y +/- i sqrt(s^2(s^2-kappa^2))]/(s^2-w_n^2).
```

These exact roots are checked by substitution into the IMPORTED Q, not by
re-deriving IL's inverse. Its real-covector numerator is
`s^2 |k|^2-(w.k)^2`. Since `(w.k)^2/|k|^2` fills [0,kappa^2], admission is
EXACTLY `s^2 not in [0,kappa^2]` (as a subset of the complex plane).
Equivalently Lambda=s^2/(s^2-kappa^2) avoids the negative real ray;
Lambda=-r<0 maps back to `s^2=kappa^2 r/(1+r)`, 0<r<infinity.
The inverse map is checked exactly. kappa=0 gives Lambda=1, Q=I/s.
This is not a test on |s| or Re(s) alone. For real s it reduces to
`s^2>kappa^2`, the existing design criterion, with either sign of s allowed.

Proof of the physical split, without choosing an unverified complex radical
branch: continuously replace w by sqrt(t)w, t from1 to0, in this fixed
algebraic Q. For every t in[0,1], s^2 avoids [0,t kappa^2]. The denominator
stays finite/nonzero and the normal coefficient is nonzero because
`s^2!=t w_n^2`. No characteristic root can cross the real line (that would
give a real null covector) or escape through infinity (the quadratic leading
coefficient never vanishes). At t=0 the polynomial is
`(lambda^2+eta^2)/s`, roots +/-i eta, one in each half-plane. Root counts
therefore remain one each at t=1, for BOTH signs of eta. This establishes
C4 from the stated physical admission; generic complex ellipticity alone
was not used as a substitute for this proof.

Surface limit: the design states bulk no-real-null and finite nonzero
surface s,D,Qnn. Rigid rotation makes sigma=omega+m Omega constant in space,
s=gamma sigma with finite positive gamma. If sigma has nonzero real and
imaginary parts then s^2 stays nonreal through the surface; if sigma is
pure imaginary then s^2<0. If sigma is real, bulk s^2>kappa^2 has surface
limit >=; equality is ruled out by surface D!=0. Thus the same strict
admission, and hence split, extends to the surface in this scope. A generic
family Q(x) could lose the split at its limit; that is not silently assumed
away here. No frequency/rotation-gradient scaling is introduced.

Falsifiers checked: incorrect roots, a real null in the displayed generic
counterexample, failure of the forbidden-ray map or homotopy seed.
Eleven exact groups0, script:103-137; the continuous root-count argument
above supplies the inference from those algebraic facts. No extra admission
criterion for this rigid cold design. General rotation/stratification would
need its own C4 test; no extension to those excluded models is claimed.
