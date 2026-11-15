# Full-GR local surface Lorenz trace — 2026-11-15

Lane T; owner-funded continuation ACCEPTED. Start HEAD
`e01944ca387a0999440c734f34118f938e42c4ee`, branch `dev`.
Only `wolfram/egal_fullgr_surface_trace.wl` and this record's chunks change.
No other full-GR lane is running; other sessions commit to `dev`.
No agents, production code, numerical model, branch, push or HANDOFF edit.

## Registered plan and interpretation

Order T1 -> T5 -> T2 -> T3 -> T4 -> T6, once each in one kernel.
Stage one arbitrary-point Gaussian-normal collar using held-source geometry;
keep general symbolic intrinsic metric for T1, use an intrinsic inertial frame
for the tensorial constraint test. Matching means identities of surface traces,
including their tangential derivatives. T4 asks compatibility beyond the bulk
constraints, not whether arbitrary physical data solve the constraints.
T3 distinguishes prior identification of chart extensions from a common gauge
field with continuous value/normal derivative and piecewise second derivatives.
No claim of global Lorenz attainment or a complementing condition.

Bars: exact zero for each identity, explicit determinant/rank and nonzero
density-jump counterterm. T5 follows T1 before accepting T2–T4; STOP on a valid
T5 failure, 4 GiB RSS cap, attributable swap growth or 3 h wall budget (the
specific brief's 3 h overrides its copied 6 h resource paragraph).
Harness/convention/contract failures follow the brief's registered branches.
Every costly call has a named progress line inside its 1200 s TimeConstrained.
No functions planned; added functions: none.

## Reuse and binding inputs

Search run before edits:
`rg -n 'Lorenz|lorenz|traceReverse|covH|covariant|constraint|gaussian|Riemann|extrinsic' wolfram -g '*.wl' -g '*.wls' -l`;
`rg -n 'constraint|Gauss|Codazzi|gaussian|deltaT|directStress' records/qnm/fullgr_einstein*.md wolfram/egal_fullgr_einstein.wl wolfram/egal_il92_full_gr.wl -m 8`.
Nearest bodies: held `sourceAssignment`/`exact`,
`egal_m0_general_omega.wl:25,42`; connection/variation,
`egal_six_field.wl:188–194`; Ricci/Einstein variation,
`:31–39,701–707,716–719`; covariant h derivative,
`verify_sf_velocity_discriminator.wls:139–141`; stress,
`egal_il92_full_gr.wl:109–112`. Execute these bodies, no second geometry engine.
No shared code is changed and no new callable body is planned.

ASSUMED (lane B): B2 regular branch and finite reconstruction, including
`zeta=-V0/g`, force-dependent V1 and controlled differentiated surface law
`H=h0 x^N[1+o(1)]`, N>0 (`fullgr_boundary_2.md:12–21,54–96`).
ASSUMED (lane B): B5 displaced matching formula, inward normal, [ext-int],
and zero-density `[partial_n K]=0` (`fullgr_boundary_3.md:89–139`).
ASSUMED (lane G): G1 metric/fluid gauge action and invariant pressure bracket
(`fullgr_gauge.md:98–116`), G3 `C[h+L_z g]=C[h]+(Box+Ricci)z`
(`fullgr_gauge_2.md:136–145`). T tests their surface jets, not their bulk proof.
ASSUMED (lane E): Einstein background and reconstructed covariant stress
(`fullgr_einstein_2.md:16–80`); bulk identities not re-derived.
Spherical physical counts are already settled by G4
(`fullgr_gauge_3.md:7–38`); cite them, test only their surface-trace compatibility.
Contract attack: geometric matching does not imply a common coordinate chart;
common smooth gauge cannot remove an initial jump. Bulk constraints remain
required on each side. Counts alone establish neither solvability nor ellipticity.

Resource estimate before launch: inverse/connection jets (4x4, 64 entries),
ten local curvature components and no kernel history, expected <1.5 GiB
(prior class 1438 MiB), cap4 GiB, one own kernel. Preflight swap2570.25 MiB;
latest Jetsam2026-11-15 00:52:06, no current WolframKernel at inspection.
Every invocation through `/usr/bin/time -l
/Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 4`; no .mx needed.
Paper scan pp.393–394 rendered with
`pdftoppm -f 2 -l 3 -scale-to 2000 -png /Users/horay/.celephais/briefs/refs/IpserLindblom1992_ApJ389_392.pdf /tmp/grass_surface_trace_il92`.
Scan comparison and exact results follow after execution.

## T1 — Lorenz normal map: PASS

Write a=h_nn, b_i=h_ni, q_ij=h_ij, k=j^{ij}K_ij. The four exact expressions,
with D intrinsic to Sigma and all contractions with j, are

```
C_n = (partial_n a-j^{ij}partial_n q_ij)/2 + D^i b_i + k a,
C_i = partial_n b_i + k b_i + D^j q_ji - D_i(a+j^{jk}q_jk)/2.
```

Thus the coefficient of `partial_n(a,b_1,b_2,b_3)` is
`diag(1/2,1,1,1)`, determinant1/2, rank4, for every nonsingular timelike
intrinsic metric and arbitrary K. General m enters the tangential derivatives
(`partial_t=i omega`, `partial_phi=i m`), never this map. No frequency division.
The staged inverse is its exact degree2 Taylor jet, certified by the inverse
identity and all first/second derivative product identities. The connection,
covariant derivative and four C differences are exact zeros.
Falsifier checked: a nonzero formula residual or vanishing normal-map
determinant at admissible j,K. Both excluded exactly; no numeric substitution.

Run1 command:
`/usr/bin/time -l /Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 4 wolfram/egal_fullgr_surface_trace.wl > /tmp/grass_surface_trace_run1.log 2>&1`.
PID44633; T1,T5,T2 pass before a T3 import failure. Wall4.05s, wrapper
CPU0.12s, launcher RSS93749248B, watchdog tree187MiB, swaps0; machine swap
2570.25MiB unchanged. Key output `T1_DETERMINANT=1/2 RANK=4 RESULT=PASS`.
This run is preserved here before repairing the harness; unexecuted T3–T6
assertions in the assembled script are not results.

Paper pp.393–394 inspected as images: Eq2 tangent circular u, Eq3 inward
pressure gradient, Eq10 metric force and Eq15–19 fluid conventions agree with
the cited B/G/IL records. The scan does not supply the surface Lorenz theorem.

## T5 — spherical known answer before trusting T2–T4: PASS

Nonrotating surface R>2M, A>0, f=1-2M/R>0, inward `n=-sqrt(f)partial_R`.
Factor the usual scalar/vector/tensor harmonics, ell>=2, |m|<=ell.
Areal polar amplitudes `(H0,H1,H2,p0,p1,K,G)` have collar weights
`(A,-sqrt(f),1,1,-sqrt(f),R^2,R^2)`; axial `(a0,a1,a2)` have
`(1,-sqrt(f),R^2)`. Here h_tR=H1 Y, h_RR=H2 Y/f, and p1/a1 multiply
h_RA. The trace-free tensor harmonic norm has the nonzero factor
`ell(ell+1)(ell-1)(ell+2)`, verified exactly against its factorial form.
For each weight w, common background value/first derivative gives

```
([h], [partial_n h]) = [[w,0],[partial_n w,-sqrt(f)w]] ([F],[partial_R F]).
det = -sqrt(f) w^2 != 0.
```

All ten inverse-transfer residuals are exact2x2 zeros. Consequently a common
C1 metric representative is precisely continuous polar/axial amplitudes and
their needed first radial derivatives at a zero-density spherical surface.
This is the standard tensor trace statement; no claim that RW gauge itself
satisfies Lorenz, or that all these traces are independent physical data.
The physical orders already proved by G4 are reproduced as exact integer
residuals: polar interior4, axial2, polar exterior2, total interior6.
Their endpoint conditions remain those cited in `fullgr_gauge_3.md:16–38`.
T5 does not re-run lane E's deferred bulk spherical field reduction.
Falsifiers checked: singular spherical trace map for R>2M,A>0,ell>=2, or
a mismatch to G4 counts. None; `T5=PASS` precedes T2 in run1. No STOP.

## T2 — jump completion: PASS

With `[a]=[b_i]=[q_ij]=0` as surface traces, their tangential derivatives
match. ASSUMED (lane B) B5 then gives `[partial_n q_ij]=0` from
`2[delta K_ij]=[partial_n q_ij-D_i b_j-D_j b_i-a K_ij]=0`.
T1 reduces the four Lorenz jump equations to
`[C_n]=[partial_n a]/2`, `[C_i]=[partial_n b_i]`.
Hence all ten value and all ten normal-derivative jumps vanish:

```
[h_ab]=0, [partial_n h_ab]=0,  a<=b  (20 scalar trace relations).
```

All30 tangential derivative jumps of the ten values follow by differentiating
the trace identities; together with ten normal derivatives, all40 coordinate
first-derivative components match. The phrase
twenty counts values+normal jets, not every coordinate partial derivative.
The six extrinsic rows plus four Lorenz rows have normal-jet determinant
1/128 and rank10, checked exactly for general symbolic j. No tangential
physical trace or V0 appears as a leftover algebraic condition. They still
must satisfy their original bulk constraints; this is transmission only.
T1 also supplies common absolute Lorenz values by choosing

```
partial_n a = j^{ij}partial_n q_ij-2D^i b_i-2k a,
partial_n b_i = -k b_i-D^j q_ji+D_i(a+j^{jk}q_jk)/2.
```

Falsifier checked: inconsistent or deficient normal jump matrix after B5.
Absent; `T2_NORMAL_RANK=10 TOTAL_VALUE_PLUS_NORMAL_RELATIONS=20 RESULT=PASS`.

## T3 — chart identification and common gauge jets: PASS

Run1 failed before a valid T3 residual. Candidates: wrong surface gauge action,
or a numerical wrapper retained by the held-source gradient import.
Discriminator: every printed obstruction contains the unevaluated
`numeric[{...}]` wrapper, even for the zero vector. Cause: original
`egal_fullgr_surface_trace.wl:23` did not strip the wrapper in
`verify_sf_velocity_discriminator.wls:68`, unlike IL's existing import.
Use the established `HoldPattern[numeric[value_]]:>value` transformation;
keep this harness fix, no mathematical equation or bar changed.
Run2 resumes at T3, stages the collar prerequisites, and skips the already
passed T1/T5/T2 assertions. Command:
`/usr/bin/time -l /Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 4 wolfram/egal_fullgr_surface_trace.wl T3 > /tmp/grass_surface_trace_run2.log 2>&1`.
PID45597, exit0, 29 exact groups through T6; wall10.13s, wrapper CPU0.21s,
launcher RSS93913088B, watchdog233MiB, kernel MaxMemoryUsed157580032B,
swaps0, machine swap2570.25MiB unchanged. No physical failure or T5 STOP.

For covariant z, the surface action is

```
delta_z a = 2partial_n z_n,
delta_z b_i = partial_n z_i+D_i z_n-2K_i^j z_j,
delta_z q_ij = D_i z_j+D_j z_i+2K_ij z_n.
V0 -> V0+g z_n, zeta -> zeta-z_n, tau^i -> tau^i-z^i.
```

A common value and normal derivative of z give identical shifts of a,b on
both sides: `[a]` and `[b]` are invariant. Thus a common z cannot repair
arbitrary existing coordinate jumps. Prior chart identification is necessary:
use a relative extension fixing Sigma (`[z]=0`), with
`[partial_n z_n]=-[a]/2`, `[partial_n z_i]=-[b_i]`. This is an identification
of initially separate chart extensions, not two independent residual gauges.
Its metric action is checked against G1's held Lie body. It leaves induced
metric, extrinsic geometry, V0, zeta and tau unchanged at Sigma; G1 transports
V1 and the force-dependent B2 relation consistently (that bulk covariance is
ASSUMED (lane G), not independently expanded here).

After identification, choose z=partial_n z=0 as entire surface traces, with
`partial_n^2 z_b=-C_b` separately on each side. G1 gives
`delta_z(partial_n a)=2partial_n^2 z_n`,
`delta_z(partial_n b_i)=partial_n^2 z_i`,
`delta_z(partial_n q_ij)=0`, and therefore `delta_z C_b=partial_n^2 z_b`.
The four actual metric shifts and Lorenz map are exact zeros against these
formulas. This preserves V0,V1,zeta,tau and tangential physical data while
setting both C traces to zero. The resulting z is C1 and piecewise C2;
its second normal derivative may jump as the brief permits. A globally C2 z
could not remove an initial nonzero [C]. No global gauge solution is claimed.

For arbitrary common z, the induced/extrinsic displaced-tensor changes cancel
exactly under the displayed zeta/tau shifts; `zeta+V0/g` also has exact0 change.
Falsifiers checked: failure of these cancellations, inability to choose four
second normal jets, or a claim that common first jets remove coordinate
jumps. The cancellations/rank pass; the last claim is explicitly refuted by
`delta_z[a]=delta_z[b_i]=0`. Prior chart identification is part of verdict(a).
