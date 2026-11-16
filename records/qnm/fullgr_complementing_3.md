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

## C7 — both wrong boundary variants: detected

(i) Drop only the derivative transmission. In a frozen comoving Cartesian
frame (t,x,y,z), retain finite omega,m only in frozen coefficients, as in
the boundary symbol. Let the ONLY nonzero components be

```text
h_tz=h_zt=exp(-|eta| |x|+i eta y),  V=0.
[h]=0, [partial_n h_tz]=2|eta| exp(i eta y) !=0.
```

Each side solves the frozen metric row and decays. The tensor is trace-free
and Lorenz (no t,z derivatives in this meridional symbol); h_uu=0, so its
principal fluid force vanishes. It satisfies the regular fluid condition.
Its linearised curvature `R_tyzy=(eta^2/2)h_tz!=0` proves it is not removed
as a frozen pure gauge. This is an explicit surviving solution of the wrong
variant, not just a shortfall in a boundary count. A delta at the interface
would be excluded by the derivative transmission that was deliberately
dropped; no smooth full-space solution is claimed for this wrong model.

(ii) The local REGULAR fluid space before imposing infinity is `V=A R`,
R(0)=1. Adding V0=0 gives A=0, hence the identically zero regular fluid
space: no free surface amplitude remains. This is overdetermination of
the local branch space. The correctly complemented homogeneous problem
already has zero kernel, so zero kernel after adding V0=0 cannot itself
diagnose overdetermination; the displayed amplitude calculation does.
No accidental replacement of the nonzero physical V0 by a gauge choice.

Falsifiers checked: failure of the wrong metric mode's Lorenz/zero-force
conditions, zero derivative jump or curvature at eta!=0, or a surviving
regular amplitude after imposing V0=0. Six exact groups0, script:153-174;
displayed counterterms are2|eta| and eta^2 h_tz/2, and A=0 in variant(ii).
No additional kernel run was needed after the assembly repair.

## Verdict and limits

**(a) The stipulated homogeneous frozen surface problem has only the zero
decaying solution on the entire admitted rigid-rotation, cold-barotrope
domain, every symbolic N>0, including 0<N<1.** C2 forces h=0; C4 gives
one decaying fluid solution; C3's nonzero singular-flux coefficient excludes
it. Equivalently C5's boundary determinant is nonzero. No new pointwise
admission criterion is needed within this scope. For arbitrary complex Q
the explicit C4 criterion is additional; the displayed nonphysical-family
counterexample explains why generic complex ellipticity cannot replace it.

This is local, frozen-coefficient and at nonzero tangential meridional
frequency. It does not prove finite-frequency/global uniqueness (QNM
solutions are precisely a global homogeneous problem), global Lorenz
attainment, mode/EOS admission, a discrete spectrum or existence of modes.
The x^N-degenerate boundary is outside the classical
Agmon-Douglis-Nirenberg theorem. Any Fredholm conclusion remains
**ASSUMED (weighted theory)**. No such theorem is supplied by these44 zeros.

Contract confirmed in this scope: the 11/10 reduced formulation with explicit
Lorenz constraints/residual quotient, the nonzero-frequency convention,
T's common C1 transmission and B2's single regular surface branch are
locally compatible. Replaced: none. Untested: the contract's global
integration/target-mode coverage and the existence of a global Lorenz
representative for every physical mode; A's range qualifications stand.

Every lane-owned input remains an assumption here: ASSUMED (lane G), G2
symbol/weights/principal force/physical Q; ASSUMED (lane B), differentiated
surface asymptotic and regular branch; ASSUMED (lane T), identified common
surface traces; ASSUMED (lane A), vector problem/domain and quotient;
ASSUMED (lane E), stress derivative orders/density reconstruction.
Exact references and scope limits are listed in the first record:36-49.
Those source derivations were read, not independently rerun in this lane.

## End report and validation evidence

| Step | Verdict | Residual / counterterm | Driver lines |
|---|---|---|---|
|C1|surface only; constraints retained|Cartesian centre/axis regular, infinity outgoing; cited domain|record1:90-110|
|C2|PASS|5 groups0; metric det=(-2k)^10, vector det=(-2k)^4|25-36|
|C6|PASS before C3-C5|7 groups0; one regular amplitude, singular flux!=0|41-59|
|C3|PASS|11 groups0; Breg[D]=-a 2^nu Gamma(nu+1)delta^(-nu)!=0|63-100|
|C4|PASS on physical admission|11 groups0; generic-Q counterexample roots i,3i; physical split proved|103-137|
|C5|PASS|4 groups0; Delta=(-2k)^10 Breg[D]!=0|139-151|
|C7|wrong variants detected|6 groups0; [dn h_tz]=2k, R_tyzy=eta^2 h_tz/2; extra V0 kills A|153-174|

Final combined key lines, verbatim:
```text
C5_COUPLED_BOUNDARY_DETERMINANT=InputForm[0]
C7_DROP_DERIVATIVE_LORENZ=InputForm[{0, 0, 0, 0}]
C7_DROP_DERIVATIVE_JUMP=InputForm[{0, 0}]
C7_DROP_DERIVATIVE_FLUID_FORCE=InputForm[0]
C7_NONZERO_CURVATURE=InputForm[0]
C7_EXTRA_DIRICHLET_AMPLITUDE=InputForm[0]
C7_EXTRA_DIRICHLET_REMOVES_SPACE=InputForm[0]
COMPLEMENTING_IDENTITIES=44 RESULT=PASS VERDICT=(a), rigid cold admitted domain; local frozen test only
FREDHOLM=ASSUMED (weighted theory); no global existence or spectral theorem
KERNEL_MAX_MEMORY_BYTES=97841544 WALL_SECONDS=0.218384`5.790765809917617
wolfram_run: exit=0 peak tree RSS 0 MiB (cap 4 GiB)
```

Every exact group is an algebraic difference to the stated result; e.g. the
zero jump-difference line checks the NONZERO derivative jump2k, not zero jump.
Special-function defining identities/asymptotics are separately cited in C6.

| Run | Kernel PID | Exit | Wall s | wrapper CPU s | time maxRSS B | watchdog MiB |
|---|---:|---:|---:|---:|---:|---:|
|1, block-shape fault|19195|1|2.02|0.07|93798400|0, sample miss|
|2, corrected combined|19723|0|2.03|0.08|93978624|0, sample miss|

The time RSS is wrapper accounting; kernel RSS was not sampled in either
sub-second run. MaxMemoryUsed97841544B is kernel allocation, not RSS.
No cap approached in available measurements; zero swaps on both runs,
machine swap2546.25MiB unchanged. First PDF-class runs/costs are in record1.
At 02:55:45 UTC, `ps -p 19195,19723 -o pid=,rss=,etime=,comm=` returned no
rows; `pgrep -x WolframKernel` returned no PID. No owned kernel or .mx.

Review passes, sequential: correctness (signs, complex root branches,
ordinary/DN distinction, full B2 versus symbol); edge cases (both eta
signs, both real definite signs, kappa=0, pure-imaginary s, all N>0,
N=1 logarithm, bounded bad branch N<1, excluded eta=0,a=0,delta=0);
refutation (generic elliptic-Q counterexample and both C7 variants).
No unresolved physical failure or changed equation. No repeat run changes
the decision; reopen only for a changed surface/Q/rotation/stratification
domain or a failure in a later implementation. A sweep now has zero payoff
for this exact pointwise decision; no such sweep is proposed.

Functions added: NONE. Search commands are in record1:58-71; nearest reused
bodies: loader/checker `egal_m0_general_omega.wl:27,44`, IL rest algebra
`egal_il92_full_gr.wl:171-185`, weighted flux/indicial expressions
`egal_fullgr_boundary.wl:63-92`. The driver contains no SetDelayed/new body;
the imported functions remain their existing held source. No geometry cache.

Completed local commits before final C7 commit:
`f8f3973` C1; `cc6346a` C2 + combined driver;
`11a7943` C6; `238f029` C3; `bfab7c2` C4; `2ebee31` C5.
C7 completion/end report is the commit containing this entry; its exact
HEAD is reported in the final response (a commit cannot embed its own hash).
Start HEAD `d9c1c71aed169d04a08110773605d48d1cc21f92`; pre-C7 HEAD `2ebee31`.
All commits use explicit owned paths. Other sessions' working files are
untouched. No push, branch, stash, reset, rebase, HANDOFF or memory edit.

Validation commands: `git diff --check -- wolfram/egal_fullgr_complementing.wl records/qnm/fullgr_complementing.md records/qnm/fullgr_complementing_2.md records/qnm/fullgr_complementing_3.md` (no output);
`git rev-list --objects origin/dev..HEAD | cut -d' ' -f1 | git cat-file --batch-check | awk '$2=="blob" && $3>1000000'` (no output).
All record chunks <=250 lines; no tracked artifact near1MB. Only the four
authorised deliverable files changed by this lane. No global weighted theorem
or target-mode admission result is claimed; those remain UNVERIFIED.
