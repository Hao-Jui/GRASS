# Full-GR surface complementing test — 2026-11-15

Lane C, owner-funded; continuation ACCEPTED. Start command `git rev-parse HEAD`:
`d9c1c71aed169d04a08110773605d48d1cc21f92`, branch `dev`.
No other full-GR lane is running; other sessions commit to `dev`.
Only this record (+ <=250-line chunks) and
`wolfram/egal_fullgr_complementing.wl` may change. No agents, production code,
branch, push, HANDOFF or memory edit. Existing `build-rotating/` is untouched.

## Plan registered before the first edit

Order C1 -> C2 -> C6 -> C3 -> C4 -> C5 -> C7. C1 is a domain argument;
one combined exact kernel checks the remaining steps in that order, with
1200 s per section and cache clearing. No geometry staging is necessary.
The combined proof driver lands with C2; each later completed step gets its
own record commit. No numeric sample, parameter sweep or frequency search.
Use the stricter 4 h wall budget (brief also says 6 h); start 02:30 UTC
2026-11-16, before the first read. Stop for C6 failure after C2, memory/swap
attributable to this kernel, or wall budget. License/seat retry per brief;
never substitute SymPy. Harness faults have the registered repair branch.

Bars: exact characteristic factors, solution/flux residuals and transmission
determinants; nonzero counterexamples for the two wrong boundary variants.
Keep the differentiated x^N flux, distinguish the full B2 Robin relation
from its homogeneous boundary symbol, and test general complex Q before
specialising its root condition to the rigid cold-barotrope Q.
Functions added/planned: none. Imported functions are existing bodies.

## Inputs, reuse and contract attack

Read contract, design, both IL92 records, m0 general-frequency formulation,
boundary/exterior records, HANDOFF 2026-11-15 entries and project memory
`~/.claude/projects/-Users-horay-ptmp-GRASS/memory/fullgr_il92_qnm.md`.
The referenced `RTK.md` is absent in the repo and parent/home locations.
Standing SF98 refutation, excluded neutral point and deferred bulk E4 are
not reopened. No question here requires their re-derivation.

ASSUMED (lane G): metric symbol `-P T/2`, DN weights
`t_h=2,t_V=1;s_E=0,s_fluid=1,s_C=-1`, principal metric force `d h_uu/2`,
and rigid-barotropic meridional Q (`fullgr_gauge_2.md:6-106`).
ASSUMED (lane B): differentiated H=h0 x^N asymptotic, all N>0, regular
branch/finite displacement and full force-dependent surface relation
(`fullgr_boundary_2.md:12-96`).
ASSUMED (lane T): after chart identification, all ten
`[h_ab]=[partial_n h_ab]=0` (`fullgr_surface_trace_2.md:120-138`).
ASSUMED (lane A): vector operator L1=Box+Ricci, its C1 transmission domain
and residual-gauge quotient (`fullgr_lorenz_attainment.md:55-120`).
ASSUMED (lane E): stress derivative orders <=1 in h,V
(`fullgr_einstein_3.md:50-84`), and density coefficient H/c_s^2 from the
design's cited stress; no Einstein conservation identity is re-derived.

Contract attack: `fullgr_contract.md:33-38,40-45,72-74` specifies equations,
gauge and geometric matching, not a boundary theorem. The 15 constrained
rows are not 15 independent second-order boundary equations. T has already
settled coordinate trace completion, A has already separated a gauge range
problem from its kernel quotient; neither result supplies this complementing
test. Counting and G2's bulk determinant alone do not establish it.
No contract equation is replaced at this stage.

Reuse searches, executed before code:
`rg -n 'Bessel[IK]|Hypergeometric0F1|Frobenius|complementing|Lopatinskii|boundary.*det|decay.*root|root.*split' wolfram records/qnm src -g '*.wl' -g '*.wls' -g '*.md' -g '*.cpp' -g '*.f90' -m 5`;
`rg -n 'Bessel[IK]|Hypergeometric0F1|Lopatinskii|complementing|weighted.*flux' /Users/horay/ptmp/Formosa/wolfram /Users/horay/ptmp/Celephais -g '*.wl' -g '*.wls' -g '*.cpp' -g '*.md' -g '!vendor/**' -g '!node_modules/**' -g '!build*/**' -m 2`.
No existing modified-Bessel weighted half-space body found. Nearest bodies:
B2 flux/indicial expressions `egal_fullgr_boundary.wl:63-92`; ordinary
spherical Bessel check `egal_m0_general_omega.wl:422-440`; scalar transmission
in `Formosa/wolfram/kadath_audit_boundaries.wls:96` is not this degenerate
fluid equation. Reuse held boundary-loader expressions, which import
`sourceAssignment`/`exact` (`egal_m0_general_omega.wl:27,44`) and IL rest
algebra (`egal_il92_full_gr.wl:171-185`). No second geometry engine.

IL92 scan pp.393-394 inspected as images: Eqs.2-3,10,15,17,19-20 agree with
the cited convention/force/variable inputs; the scan supplies no Lorenz
surface theorem. PDF jobs estimated <0.1 GiB:
`/usr/bin/time -l pdftotext -f 1 -l 4 -layout /Users/horay/.celephais/briefs/refs/IpserLindblom1992_ApJ389_392.pdf -`
returned bibliographic marks only, exit0, wall0.03s, CPU<0.01s,
maxRSS10387456B, swaps0.
`/usr/bin/time -l pdftoppm -f 2 -l 3 -scale-to 1900 -png /Users/horay/.celephais/briefs/refs/IpserLindblom1992_ApJ389_392.pdf /tmp/grass_complementing_il92`
exit0, wall0.97s, CPU0.93s, maxRSS41238528B, swaps0.
Symbolic estimate <0.5 GiB (finite <=21x21 matrices, scalar special functions,
no curvature or kernel history); required watchdog cap4 GiB, one own kernel.
Preflight swap2546.25MiB; latest Jetsam19:35:36 names
`egalerkin_belt_physical`, predates this work. No running WolframKernel.

## C1 — which boundaries and which constraints: complete

The material stellar surface is a genuine degenerate interface: metric
transmission plus the fluid regular branch require the half-space test.
Centre and axis are ordinary interior points in a regular Cartesian frame;
their helicity/solid-harmonic regularity excludes coordinate singularities,
not incoming half-space modes (`fullgr_design.md:40`; lane B). No artificial
axis or centre wall, extra componentwise Neumann data or equatorial parity.
Infinity selects the outgoing branch of a global exterior problem; it is
not this local finite-interface complementing question. Decay in x below
is the large-meridional-frequency boundary test, not real-radius QNM decay.

Test the square 11x11 reduced interior / 10x10 exterior system first. The
four Lorenz rows C_b=0 remain bulk constraints, not four added independent
surface conditions. T already makes their traces compatible. Restriction
to C=0 cannot create a kernel when the larger square boundary model has
none. A residual-gauge vector must obey the same regular, C1-transmitted,
outgoing domain; its local principal transmission is checked in C2.
Quotienting global residual-gauge solutions neither supplies local boundary
data nor proves global Lorenz attainment; A's resonance/range qualification
remains. No deletion of four Einstein rows is licensed by the count.

Falsifier: a physical boundary at centre/axis in the admitted smooth
Cartesian domain, or a free gauge jump after T's chart identification.
Neither is present under the cited B/T domain assumptions; those inputs
are not independently re-proved. C2 will check vector transmission directly.
No new function, run or contract replacement in C1.

## Combined-run harness diagnosis (before repair)

Run1 command:
`/usr/bin/time -l /Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 4 wolfram/egal_fullgr_complementing.wl > /tmp/grass_complementing_run1.log 2>&1`.
Kernel PID19195, exit1; C2,C6,C3,C4 pass in order, every difference0;
C7 not reached. C5 determinant unevaluated after `ArrayFlatten::match`.
Candidates: a non-triangular mathematical coupling versus a block-shape
assembly fault. The message displays the lower-left block as20x1 while
the metric block is20x20: `Transpose[{Array[metricFluidBoundary,20]}]`
at `egal_fullgr_complementing.wl:147` is a column, not the required row.
This discriminates the harness fault before any determinant is evaluated.
Ruling: retain the equations and all passing checks, remove that transpose,
rerun the combined entry point (registered harness branch, no C6 STOP).
Wall2.02s, wrapper CPU0.07s, time RSS93798400B; watchdog tree0MiB is a
short-run sampling miss, not a measured zero kernel peak; swaps0.
Swap2546.25MiB unchanged. `ps -p 19195 -o pid=,rss=,comm=` returned no rows.

## C2 — metric and vector transmission: PASS

Frozen orthonormal meridional coordinates (x,y), x>0 interior, x<0 vacuum;
take the common factor exp(i eta y), real eta!=0, k=|eta|>0.
G2's invertible trace reversal T reduces the metric row to
`(partial_x^2-k^2)h_ab=0`. Characteristic roots in the convention
exp(i lambda x+i eta y) are lambda=+i k,-i k. All decaying solutions are

```text
h_int=A exp(-k x),  h_ext=B exp(k x),  A,B arbitrary symmetric tensors.
([h],[partial_n h]) = [[-I,I],[k I,k I]] (A,B).
det per component=-2k; det metric=(-2k)^10 !=0.
```

Brackets exterior-interior; partial_n=partial_x on BOTH sides. No reversal
of the exterior normal is inserted into the stated transmission condition.
Both traces zero give B=A and k(B+A)=0, hence A=B=0 component by component.
This proves injectivity of the full metric boundary map, not only a count.
Lorenz restriction cannot add a solution to this zero kernel.

ASSUMED (lane A) vector L1 has the same scalar meridional principal part
on each of its four covector components; Ricci/connections and finite m,omega
are lower order. Its C1 transmission map is the same matrix with I_4:
`det vector=(-2k)^4 !=0`. No local decaying transmitted residual vector.
No conclusion about global outgoing vector resonances or forced range.

Falsifiers checked: a nonzero scalar ODE residual, vanishing transmission
determinant at k>0, or a surviving amplitude after both jumps vanish.
Five exact differences0 (`egal_fullgr_complementing.wl:25-39`).
The k=0 failure is outside the specified eta!=0 boundary test.

Corrected combined command (also the reproduction recipe):
`/usr/bin/time -l /Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 4 wolfram/egal_fullgr_complementing.wl > /tmp/grass_complementing_run2.log 2>&1`.
Exit0: `COMPLEMENTING_IDENTITIES=44 RESULT=PASS VERDICT=(a), rigid cold admitted domain; local frozen test only`.
Every printed scalar/vector/matrix difference is exactly0, no substitutions
of numeric data. Full later-step proofs are recorded in accepted order below.
Wall2.03s, wrapper CPU0.08s, time maxRSS93978624B; watchdog0MiB is a short-run
sampling miss. Kernel `MaxMemoryUsed=97841544B` is Wolfram allocation, NOT
kernel RSS; kernel elapsed0.218384s. No kernel RSS estimate is promoted to a
measurement. Swaps0, machine swap2546.25MiB unchanged; no resource STOP.
No second geometry, function, cache or contract replacement added.

## C6 — nonrotating spherical known answer: PASS before C3-C5

Apply the cited rigid Q at w=0: Q_perp=I/s, s=gamma omega!=0; no new
spherical geometry. The homogeneous boundary symbol for h=0 is
`V''+(N/x)V'-k^2 V=0`. Put nu=(N-1)/2>-1/2. Its regular solution is

```text
R(x)=Gamma(nu+1)(2/k)^nu x^(-nu) I_nu(kx)
    =0F1(;nu+1;k^2 x^2/4), R(0)=1, R'(0)=0.
D(x)=x^(-nu) K_nu(kx) is the unique decaying solution.
lim x^N D'(x)=-2^nu Gamma(nu+1) k^(-nu) !=0.
```

The decaying solution therefore contains the inadmissible singular branch;
one regularity condition removes it, leaving one local regular amplitude
before decay is imposed. This is stronger evidence than an endpoint count.
For N=1 the flux is -1 (log branch). For 0<N<1, D itself is bounded but
its nonzero x^N derivative flux gives the excluded divergent displacement.
The same formula covers all N>0, using nu+1>0, not the false restriction
nu>0. Regular R grows at infinity, so no nonzero regular decaying V.

The full B2 relation, before the high-tangential-frequency dilation, is
`(V1-F_n)/s+(s/g)V0=0`, hence `V1=F_n-s^2 V0/g` and
`Delta p/H=V0+g(V1-F_n)/s^2=0`. Its last equality is exactly checked.
The symbol has V1=0 when h=0 because (s/g)V0 is one order lower; it does
NOT replace that full physical Robin relation by V1=0 at finite frequency.
No second mechanical condition or V0=0 is inferred.

C2 gives metric continuity and normal continuity. The invertible spherical
trace map in `fullgr_surface_trace.md:100-127` identifies these with the
usual polar/axial traces; G4's physical polar4/axial2 endpoint interpretation
in `fullgr_gauge_3.md:7-38` is unchanged. Those two input results are cited,
not re-derived by counting; this check is the additional scalar surface
solution/decay check. Seven exact groups0, script:41-59, run2 PID19723.
Falsifiers checked: mismatch of the nonrotating Q input, a nonzero I/K ODE
residual, vanishing excluded flux for N>0, or nonzero full pressure bracket.
None occurs; C6 STOP not triggered. No new function or contract replacement.

Special-function inputs for C6/C3, distinguished from algebra checked here:
[DLMF 10.25](https://dlmf.nist.gov/10.25) (equation/series),
[10.28.2](https://dlmf.nist.gov/10.28#E2) (Wronskian),
[10.30](https://dlmf.nist.gov/10.30) (small argument),
[10.40](https://dlmf.nist.gov/10.40) (large argument).
No numerical asymptotic fit. C6 checks the exact I/K equations/derivative
recurrence; the flux coefficient is deduced from the cited small-argument
formula and checked algebraically, not claimed as an independent CAS limit.
Continue with [fluid and root condition](fullgr_complementing_2.md),
then [coupling, wrong variants and end report](fullgr_complementing_3.md).
