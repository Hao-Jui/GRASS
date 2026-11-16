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
