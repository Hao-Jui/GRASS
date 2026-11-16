# Global Lorenz attainment — 2026-11-15

Lane A, owner-funded; accepted continuation. Start command `git rev-parse HEAD`:
`d56d17cedc854b8a52dabda84068f7aae28a7995`, branch `dev`.
Only `wolfram/egal_fullgr_lorenz_attainment.wl` and this record's chunks may change.
No other full-GR lane is running; other sessions commit to `dev`.
No agents/helpers, branch, worktree, push, HANDOFF or memory edit.

## Plan registered before the first edit

Order A1 -> A2 -> A4 -> A3 -> A5 -> A6 -> A7; one combined kernel, one
generic circular geometry staging, held-source imports, no new functions planned.
One local conventional commit per completed numbered step; explicit paths only.
Exact zero/counterterm bars, general m and complex nonzero omega; no root finding.
Fredholm-dependent existence/range statements: `ASSUMED (Fredholm)`.
Use the stricter supplied wall budget, 4 h; 1200 s per identity, 4 GiB own cap.
Estimate 0.3--1.5 GiB (prior class peak 1438 MiB; new arrays 4/16/64 entries,
expression simplification dominates), one kernel; machine cap 20 GiB.
STOP: A4 fails after A2 passes, memory/swap attributable to this job, or budget.
License/seat: wait 5 min, at most four retries; no symbolic substitute.
Harness failures have the brief's registered repair branch; equations unchanged.

Read contract, IL92 records, m0 formulation/boundary/exterior/limits, G1/G3,
B3/B4, surface T3/verdict, design Q3/Q6 and HANDOFF 2026-11-15 entries.
Standing SF98 refutation and excluded zero-frequency route remain closed.
Contract attack: its Lorenz baseline is a local operator/domain choice, not
a global surjectivity theorem; quotienting a kernel does not prove a range.
No change of field variables or surface formulation is authorised here.

Reuse search (before code):
`rg -n 'vectorOperator|SphericalBessel|SphericalHankel|hankel|Wronskian|covUCov|covH|Green|radial.*vector|vector.*radial' wolfram records/qnm -g '*.wl' -g '*.wls' -g '*.md' -m 5`.
Cross-system search:
`rg -n 'Green|Lorenz|Fredholm|vector.*harmonic|harmonic.*vector|Box.*Ricci' /Users/horay/ptmp/Formosa/wolfram /Users/horay/ptmp/Celephais -g '*.wl' -g '*.wls' -g '*.md' -g '!node_modules' -g '!vendor' -g '!build*' -m 2`.
Reuse owners: selector/checker `egal_m0_general_omega.wl:27,44`, IL setup and
`grad,div` `egal_il92_full_gr.wl:54,55`; connection `egal_six_field.wl:190--194`;
covector derivatives and L1 `egal_fullgr_gauge.wl:142--150`; flux
`egal_m0_general_omega.wl:439`. No production body, second geometry engine,
or new named function is planned. All imported bodies remain read-only.

Already settled, cited instead of rederived: G1 fluid/gauge covariance and
`Delta p/H` invariance (`fullgr_gauge.md:92--116`); `C[Gz]=L1 z`
(`fullgr_gauge_2.md:147--151`); B3 helicity smoothness/B4 branch
(`fullgr_boundary_3.md:5--68,149--201`); local common surface Lorenz jets after
chart identification (`fullgr_surface_trace.md:176--212`, `_2.md:120--138`).
These are `ASSUMED (lane G/B/T)` inputs here, not new global proofs.

Paper scan inspected: IL92 pp.392--395, Eqs.1--32; includes metric perturbations
in the fluid reduction and imposes no global Lorenz range theorem.
`pdftotext -f 1 -l 7 -layout <scan> -` returns bibliographic marks only.
Rendered/read with `/usr/bin/time -l pdftoppm -f 1 -l 4 -scale-to 1700 -png /Users/horay/.celephais/briefs/refs/IpserLindblom1992_ApJ389_392.pdf /tmp/grass_attainment_il92`:
estimate <0.2 GiB, exit0, wall1.77s, CPU1.73s, RSS37650432B, swaps0.
Preflight `sysctl vm.swapusage`: used2546.25MiB; latest Jetsam
`JetsamEvent-2026-11-15-005206.ips`; no WolframKernel/wolframscript at inspection.

## A1 — forced and homogeneous transmission problems

Fixed background/domain: design's rigidly rotating cold barotrope, smooth
zero-density surface, no cusp/interface; all its local IL admission conditions.
Signature -+++, `exp(i omega t+i m phi)`, integer m, complex `omega!=0`.
This record never takes a neutral or zero-frequency limit.
Define `bar h_ab=h_ab-g_ab h/2`, `C_b=nabla^a bar h_ab`,
`L1 z_b=Box z_b+R_b{}^a z_a` inside and `Box z_b` outside (vacuum Ricci=0).
For each admitted physical solution of the UNGAUGED Einstein-fluid equations,
after identifying surface charts, seek ONE covector z with

```text
L1 z = -C     in each region,
[z_b]=[partial_n z_b]=0     at Sigma, same normal on both sides,
z Cartesian-smooth at centre/axis, outgoing-admissible at infinity.
```

Brackets are exterior minus interior. In a common C1 background collar,
continuity of partial_n z and of nabla_n z are equivalent. Allow one-sided
second derivatives; do not prescribe independent second jets or impose z=0
at Sigma. No surface delta source, normal traction, or fluid condition on z.
Geometric matching and B2 regular fluid branch are transported with G1.

Precisely, smooth covector helicities in cylindrical coordinates `(t,varrho,Z,phi)`:
`z_t,z_Z=varrho^|m| f_0(varrho^2,Z)` (two independent functions),
`(z_varrho-i z_phi/varrho)/2=varrho^|m-1| f_+(varrho^2,Z)`,
`(z_varrho+i z_phi/varrho)/2=varrho^|m+1| f_-(varrho^2,Z)`.
At the centre all f are also smooth at Z=0. No extra componentwise Neumann
condition, equatorial parity, singular point source, or independent axis data.
This is the rank-one restriction of B3, `ASSUMED (lane B)`.

At infinity use differentiable asymptotic Cartesian outgoing symbols,
`z_b=e^(-i omega R_*)[a_b(theta,phi)/R+O(R^-2)]`, with the full outgoing
branch/continuation, not a finite-radius Robin condition. Subleading logarithms
allowed where the exact exterior requires them. Gauge differentiation preserves
B4's branch; no incoming homogeneous piece may be added. For damped sign
Im omega>0 use analytic continuation from Im omega<0, as in B4.
The corresponding inhomogeneous source class consists of regular piecewise
sources with the differentiated outgoing symbol behaviour, with the on-shell
vacuum transport restrictions inherited from E[h]=0. An arbitrary independent
`e^(-i omega R_*)/R` source need not have these restrictions.

The source C of an admitted h is Cartesian regular (covariant divergence of
a smooth tensor), piecewise finite at Sigma (finite first jets), with no delta
there because h is continuous after chart identification. Differentiation
preserves its outgoing phase; no incoming source is generated. Thus C is an
admissible inhomogeneous source, not necessarily a member of Range(L1).
This assertion uses differentiated B4 asymptotics, not only a bare leading
1/R estimate; existence of an analytic Fredholm realisation in these classes
is `ASSUMED (Fredholm)`, not supplied by B3/B4 or by the local symbol.

The homogeneous problem is exactly the same domain/traces/branch with C=0.
Its kernel K_(omega,m) is the vector-resonance space; no extra gauge datum
sets its amplitudes to zero. Four value and four normal traces are formal
local Cauchy data, linked globally by endpoint selection and transmission;
they are not eight freely prescribed boundary functions. If a forced solution
exists it is affine modulo K. Overall homogeneous normalisations are free;
uniqueness requires a complement or quotient. No finite global kernel count
is inferred for the rotating PDE.

A1 falsifier: a delta in C after chart identification, an incoming term created
by differentiation, or a missing helicity. Excluded by the cited trace and
smoothness inputs; no independent endpoint theorem is claimed.
Functions added in A1: none. A2 and the registered A4 check precede any A3 verdict.

## A2 — bilinear Green identity: PASS

Run1 command:
`/usr/bin/time -l /Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 4 wolfram/egal_fullgr_lorenz_attainment.wl > /tmp/grass_lorenz_attainment_run1.log 2>&1`.
PID68251, geometry staged once56497B; A2/A4/A3/A5/A6 passed before an A7
harness failure. Exit1, wall4.05s, wrapper CPU2.63s, launcher RSS192053248B,
watchdog peak184MiB, swaps0, machine swap2546.25MiB unchanged. Latest Jetsam
19:35:36 predates this run, largest process `egalerkin_belt_physical`, not
this lane. Before launch it used3.18GiB; no other Wolfram kernel was running.
Kernel time is not inferred from the wrapper CPU accounting.

Exact off-shell identity on the arbitrary circular metric, arbitrary complex
omega and integer m, independently parameterised covectors w,z:

```text
w^b (L1 z)_b - z^b (L1 w)_b = nabla_a J^a,
J^a = w^b nabla^a z_b - z^b nabla^a w_b.
```

`A2_GREEN_GENERIC_CIRCULAR=0`; the Ricci terms cancel by symmetry. No field
equation, fluid inverse, real-frequency restriction or conjugation used.
The sign/index convention is the imported G3 operator, not a new curvature
body. `A2_CIRCULAR_REVERSAL` and `A2_PAIRING_SYMMETRY` are4x4 zeros.

The reduced-frequency dual must be specified carefully. Let `T` pull back by
the circular isometry `(t,phi)->(-t,-phi)`; its covector signs are
`S=diag(-1,1,1,-1)` in `(t,r,theta,phi)`. If W is an outgoing homogeneous
amplitude at `(omega,m)`, the dual spacetime field is
`w_b=S_b{}^c W_c exp(-i omega t-i m phi)`. It solves L1 w=0 and has the
SAME radial factor `exp(-i omega R_*)` as W. It is not the physical outgoing
branch evaluated at frequency -omega. That opposite radial choice would
give a nonzero Wronskian and the wrong cokernel. Equivalently at fixed
`(omega,m)` the complex-symmetric bilinear form has weight `S g^-1`,
with no conjugation; the volume density is `sqrt(-g) dr dtheta dphi` per
unit Killing time. The time/phi phases cancel, so the integrated t/phi
divergences vanish (phi is periodic; no complex-time integration is needed).

Surface: the two oriented fluxes cancel because w,z and their common normal
covariant derivatives match and the background metric/connection match.
C1 suffices, even if second derivatives jump. Centre: Cartesian regularity
gives shrinking-sphere area times bounded current ->0. Axis: use a shrinking
Cartesian cylinder; its area tends to zero and there is no axis source.
Infinity: initially Im omega<0 on real R, or exterior complex scaling
`R=R0+e^(i theta_c) s` with `Re(-i omega e^(i theta_c))<0` and a continuously
chosen mass-log branch. The contour requires analytic exterior continuation;
where that is unavailable use analytic continuation of the convergent
pairing itself, on the same outgoing sheet. Exterior analyticity/scaling or
the equivalent continuation framework belongs to `ASSUMED (Fredholm)`.
For damped sign Im omega>0 this is not an ordinary real-axis convergent
integral. The exact leading outgoing bilinear Wronskian is zero
(`A2_BILINEAR_OUTGOING_FLUX=0`); all full-symbol boundary terms decay on
the contour, and the zero boundary form continues. No positivity asserted.

A2 falsifiers checked: a generic-circular derivative/Ricci remainder, a
nonsymmetric reduced pairing, or nonzero same-phase leading Wronskian.
All are zero; full-domain Fredholm duality is still an explicit assumption.
Functions added in A2: none; L1/derivative/import/checker bodies are reused.

A1 source refinement (same domain): `ASSUMED (lane E/G)` vacuum reduced metric
wave form and `ASSUMED (lane B)` differentiated outgoing expansion imply
`M[h]=O(e^(-i omega R_*) R^-3)` in asymptotic Cartesian components (logarithms
allowed). For an ungauged physical solution, `K(C)=-M[h]`. The leading
null-phase map `c -> k_(a c_b)-eta_ab k.c/2` is injective: the minor
`(tt,tX,tY,XX)` has determinant1/8 for `k=(1,0,0,-1)`.
The script checks that minor exactly. Since omega!=0, successively the R^-1
and R^-2 coefficients of C vanish; C starts at outgoing R^-3. Thus the
physical source has the natural decay of L1 acting on an outgoing 1/R vector.
This addresses the RHS issue; it does not establish Range(L1) at resonances.

## A4 — flat known answer before A3: PASS, every ell

In Minkowski Cartesian components, L1 is four independent scalar
`Delta+omega^2` operators after removing `exp(i omega t)`. For every
nonnegative integer ell the radial equation is
`f''+2 f'/R+[omega^2-ell(ell+1)/R^2]f=0`. Its regular solution is
`j_ell(omega R)` and outgoing solution `h_ell^(2)(omega R)`. Hence

```text
W_R[j_ell(omega R),h_ell^(2)(omega R)] = -i/(omega R^2) != 0.
```

The proof is closed-form for all ell, not a finite ell sample: the elementary
seeds `j0(x)=sin(x)/x`, `h0^(2)(x)=i exp(-i x)/x` solve the ell=0 equation
and have W=-i/x^2. The raising map `f_(ell+1)=ell f_ell/x-f_ell'` intertwines
the equations and preserves this Wronskian. The regular leading coefficient
is multiplied by `1/(2ell+3)` at each step, so cannot disappear; the outgoing
seed and its raised solutions retain exactly the outgoing exponential.
All seven exact seed/ladder/coefficient/jump checks give0 in run1, after A2.
This verifies the [DLMF equations](https://dlmf.nist.gov/10.47.E1),
[Wronskians](https://dlmf.nist.gov/10.50.E1) and
[limiting normalisations](https://dlmf.nist.gov/10.52) in this sign convention.

No nonzero Cartesian component is both regular and outgoing, and completeness
of scalar spherical harmonics excludes a nontrivial regular outgoing vector.
This includes ell=0 and all Cartesian helicities/general m; changing to vector
harmonics cannot create a kernel. No claim about a curved star follows.

The radial Green function is
`G_ell(R,R')=i omega j_ell(omega R_<) h_ell^(2)(omega R_>)`, with unit
radial derivative jump `1/R'^2`. Equivalently
`(Delta+omega^2)[-exp(-i omega |X-X'|)/(4pi |X-X'|)]=delta^3(X-X')`.
Thus the forced solution is
`z_b(X)=Integral exp(-i omega |X-X'|) C_b(X')/(4pi |X-X'|) d^3X'`.
Start on the convergent outgoing sheet (compact sources suffice); continue
for admitted differentiated outgoing physical sources. There is no nonzero
flat vector resonance for omega!=0, so attainment holds in this known-answer
class. The source's physical asymptotic restrictions in A1 are retained;
an arbitrary resonantly forced 1/R source is not silently asserted to produce
a 1/R gauge vector. Zero frequency and singular centre sources are excluded.

A4 falsifier checked: a nonzero ODE/ladder/jump residual or zero nonzero-
frequency regular/outgoing Wronskian. None occurred; registered STOP not hit.
Functions added in A4: none; exact elementary expressions, not a new engine.
