# Coupling, wrong variants and end report — 2026-11-15

Continuation of [domain/transmission](fullgr_complementing.md) and
[weighted fluid/root condition](fullgr_complementing_2.md).

## C5 — coupled boundary map: PASS

Use G2's ACTUAL weights t_h=2,t_V=1,s_E=0,s_fluid=1,s_C=-1.
At an open-fluid point the metric-row order1 V column is DN-principal;
the fluid-row order2 h term is below its allowed order3 and is NOT
DN-principal. The latter remains present in the ordinary order2 row as
`div(x^N Q grad(V-h_uu/2))`. These two descriptions are compatible, not
opposite principal-symbol conventions.

Boundary dilation x,y=eps(X,Y), h=eps^2 hhat, V=eps Vhat:

```text
metric h''                        O(1),
metric H dV                       O(eps^N),
metric (H/c_s^2)V ~ (H/x)V         O(eps^N),
fluid div(H Q grad V)              O(eps^(N-1)),
fluid div(H Q grad(h_uu/2))        O(eps^N).
```

In particular the possibly divergent density coefficient x^(N-1) for
0<N<1 is NOT set to zero: its amplitude V=eps Vhat makes its metric-row
contribution eps^N, still vanishing for every N>0. Metric force terms
H dh are smaller; finite-frequency/connection terms are lower as in C3.
Normalising the fluid row by eps^(1-N), its h coupling acquires eps.
Thus the limiting weighted DN boundary symbol decouples into C2 and C3.
No assumption of bounded metric second derivatives for N<1 was used.

If the ordinary order2 h_uu term is retained, the system is instead lower
triangular: solve the source-free metric transmission first, obtaining
h=0 exactly by C2, then the fluid source vanishes. This direct kernel
argument needs no inverse of the forced fluid operator, no untested
nonresonance between the metric/fluid characteristic exponents, and no
additional condition on V0. It applies to the coupled frozen model stated
in the brief as well as to its strict DN boundary symbol.

On the decaying DN solution space (20 metric amplitudes plus one fluid
amplitude), the boundary matrix is block diagonal. Allowing any lower-left
row L leaves the same determinant, as checked exactly with20 independent
symbols in L:

```text
Delta=det [[M_T,0],[L,Breg[D]]]
     =(-2|eta|)^10 [-Qnn 2^nu Gamma(nu+1) delta^(-nu)] !=0,
nu=(N-1)/2, delta^2=eta^2 det(Q)/(Qnn)^2,
Re(delta)>|Im(Qny eta/Qnn)|.
```

C4 establishes that inequality on the entire stipulated admitted domain;
a=Qnn!=0, eta!=0, N>0 ensure every remaining factor is nonzero. Lorenz
restriction and residual-gauge quotient cannot add a solution to this zero
kernel. No independent surface conditions on C_b or on the gauge vector
have been invented. A's global range qualifications are unchanged.
Falsifiers checked: a V source surviving metric boundary dilation, an
N<1 density source at order1, or determinant dependence on L. Four exact
groups0, script:139-151. No function or contract replacement added.
