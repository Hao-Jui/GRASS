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
