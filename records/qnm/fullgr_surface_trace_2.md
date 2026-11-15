# Normal constraints and density counterexample — 2026-11-15

Continuation of [T1/T5/T2/T3](fullgr_surface_trace.md).

## T4 — normal Einstein compatibility: PASS

Use the existing Ricci/Einstein variation bodies on the same collar, in an
intrinsic inertial frame with arbitrary K, normal K jet, tangential K jets
and intrinsic second metric jets. All ten Ricci components are needed for
the scalar trace; only the four delta G_nb rows are tested. No lane-E bulk
identity or fluid equation is independently re-derived.
Each row's coefficient of all ten `partial_n^2 h_ab` is the zero ten-vector.
After T2, all remaining first and tangential/mixed second jets are common
as differentiated surface-trace identities. Therefore the four jumps are
exactly `{0,0,0,0}` even with arbitrary independent second normal jumps.
For zero density the background second jets needed here are common by B5;
in particular `[partial_n K]=0`. Thus a satisfied interior bulk constraint
has a satisfied exterior trace, with no new physical condition. Arbitrary
tangential data are not claimed to satisfy the bulk constraints themselves.

Here is why the singular Eulerian density does not spoil that argument.
ASSUMED (lane E) covariant stress, with u_n=0 exactly on the background collar:

```
delta T_nn = delta p+p h_nn,
delta T_ni = H(delta u^n+h_ni u^i)u_i+p h_ni.
```

The entire coefficient of delta rho in these four projections is identically
zero, before taking a limit. B2 supplies finite h and reconstructed delta u
on the regular branch. Hence `H=h0 x^N[1+o(1)]`,
`delta p=H(V0+x V1+o(x))`, `p=O(x^(N+1))` give
`delta T_nb=O(x^N)->0` for every N>0. The four symbolic one-sided limits
are exactly zero under N>0. For 0<N<1, `delta rho~N h0 V0 x^(N-1)/g`
may diverge; it is absent from these projections, rather than set to zero.
Its integrable tangential stress/second-normal curvature is allowed, and
does not make a thin layer because the first metric jets are continuous.
The regular branch and finite-force hypotheses remain ASSUMED (lane B).

Falsifiers checked: a nonzero second-normal coefficient, jump residual, normal
density coefficient, or normal-stress limit for any N>0. All excluded exactly.
E_nb=delta G_nb-8 pi delta T_nb is therefore continuous; no extra restriction
on V0 or physical matching data beyond their bulk constraints.

Canonical assembled validation after the import repair/cleanup:
`/usr/bin/time -l /Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 4 wolfram/egal_fullgr_surface_trace.wl > /tmp/grass_surface_trace_final.log 2>&1`.
PID46353 exit0; all68 exact groups, including T5 before T2–T4. Wall10.14s,
CPU9.83s as time reports, time maxRSS268730368B (256.3MiB), sampled tree213MiB,
kernel MaxMemoryUsed157726592B, swaps0. Preflight swap2562.25MiB.
This validates the edited default entry point; it is not another physical case.

## T6 — finite surface density wrong variant: detected

Let p_s=0, H_s=rho_s>0, with vacuum outside and no material surface layer.
Use a local comoving intrinsic frame `j=diag(-1,1,1)`, `u^i=(1,0,0)`.
The background Einstein jump requires

```
S_ij := [partial_n K_ij] = 8 pi rho_s(u_i u_j+j_ij/2),
S_ij = 4 pi rho_s delta_ij, tr_j S = 4 pi rho_s.
```

The existing background curvature body checks exactly that this changes
G_ab by `diag(0,-8 pi rho_s,0,0)` in (n,t,y,phi) order: a genuine density
jump, not an arbitrary choice of K'. B5 now gives
`[delta K_ij]=-zeta S_ij`. Keeping the four coordinate values continuous,
the correct Lorenz-compatible normal derivative jumps are

```
[partial_n h_ij] = -2zeta S_ij,
[partial_n h_nn] = -2zeta tr_j S = -8 pi rho_s zeta,
[partial_n h_ni] = 0.
```

All four diagonal derivative jumps are `-8 pi rho_s zeta` in this frame;
the other six vanish. Both B5 and the four Lorenz jump residuals are zero.
For tangentially constant rho_s and u at this point, with arbitrary zeta and
its three tangential derivatives, the direct normal Einstein jumps are

```
[delta G_nn] = 8 pi rho_s zeta K_tt,
[delta G_nt] = 8 pi rho_s(partial_t zeta+h_nt),
[delta G_ny] = [delta G_nphi] = 0.
```

With hydrostatic `K_tt=g`, material kinematics `delta u^n=partial_t zeta`
and the finite-density material pressure condition `V0=-g zeta`, these equal
`8 pi[delta T_nb]` exactly. That pressure condition is imposed here; the
N>0 regular-singular branch is not silently extended to H_s>0.
Thus normal constraint compatibility survives with *nonhomogeneous* metric
derivative transmission, whereas the zero-density homogeneous rule fails.
If that homogeneous rule is incorrectly retained at rho_s>0, the direct
full constraint residual (including the changed background) is

```
[E_nb]_wrong = 8 pi rho_s(V0,-partial_t zeta,0,0).
```

For generic V0,zeta it is nonzero; forcing it to zero would add the spurious
V0=0 and partial_t zeta=0 conditions. Even when those vanish accidentally,
B5 still requires the displayed shape-dependent derivative jump.
Refutation review: a stress-only omission is not the full constraint jump
at finite density; its h_nt term cancels the changed background Einstein
term. The final script checks this cancellation and the background density
identity explicitly, rather than labelling the stress part as a full residual.
Falsifier checked: zero density counterterm for generic rho_s,zeta, or failure
of the correct Einstein/matter compatibility. Counterterms displayed;
all compatibility differences zero. This does not extend the design to
self-bound stars or derive their full fluid surface problem.

Final command, after adding those two exact density discriminators:
`/usr/bin/time -l /Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 4 wolfram/egal_fullgr_surface_trace.wl > /tmp/grass_surface_trace_density.log 2>&1`.
PID46941 exit0, `SURFACE_TRACE_IDENTITIES=70 RESULT=PASS VERDICT=(a), after chart identification`.
Wall10.13s, wrapper CPU0.23s (not a total-kernel CPU measurement), launcher
RSS93782016B, sampled tree215MiB, kernel MaxMemoryUsed157727616B; swaps0.
Before/after machine swap2562.25MiB, latest Jetsam unchanged. No further run
changes the local decision; no sweep, stronger surface regularity or numeric
mode calculation is needed. Reopen only if the surface hypotheses change.

## Adoptable local verdict — (a)

Given B2's admitted regular branch and B5's geometric matching as identities
of surface traces, identify the chart extensions first. There exists a local
common C1, piecewise C2 gauge jet yielding

```
C_b^int = C_b^ext = 0,
[h_ab] = [partial_n h_ab] = 0  (ten components each),
zeta = -V0/g, V1 fixed by B2; no extra condition on V0.
```

The20 metric trace relations comprise12 geometric,4 coordinate-identification
and4 Lorenz-jump relations; they are not20 independent physical boundary
conditions. Tangential differentiation also matches the other30 coordinate
first derivatives. The four bulk normal constraints transmit automatically;
they are still required on either side. No distributional metric/constraint
source is introduced at this zero-density surface. Common gauge cannot
remove pre-existing coordinate jumps, and must not be used as that argument.

| Step | Verdict | Exact residual or counterterm | Script |
|---|---|---|---|
| T1 | PASS | four C differences0; normal det1/2, rank4 | :73–92 |
| T5 | PASS | ten spherical transfer matrices0; physical orders4/2 | :95–117 |
| T2 | PASS | normal jump det1/128, rank10;20 value/normal relations | :120–135 |
| T3 | PASS after chart identification | gauge/shape/tau differences0; common gauge jump action0 | :137–195 |
| T4 | PASS beyond bulk constraints | four Einstein jumps0, density coefficients0, N>0 stress limits0 | :225–252 |
| T6 | wrong variant detected | `[E_nb]_wrong=8 pi rho_s(V0,-partial_t zeta,0,0)` | :255–296 |

Contract confirmed within scope: (-+++), inward common n, exp(i omega t+i m
phi), Lorenz and B2/B5 compatible locally. No contract equation replaced.
Qualified reading: geometric matching alone does not identify coordinate
traces; a common gauge cannot substitute for that prior identification.
The design's Q3 local gap is settled under its accepted surface-trace reading;
the separate Q3 global attainment statement is untouched.
ASSUMED (lane B): power law/controlled remainder, regular branch, finite
force/velocity, nonzero g,s,D,Qnn, and B5 geometric matching/background K' jump.
ASSUMED (lane G): full bulk fluid covariance and Box+Ricci law; their local
metric/fluid/shape consequences were checked here. G4 physical counts cited.
ASSUMED (lane E): background Einstein equation and IL reconstructed stress.
UNVERIFIED: global forced-vector range/attainment, centre/axis/outgoing gauge,
complementing condition, target-branch/EOS coverage, mode existence/spectrum,
and finite-density fluid formulation. No independent agent audit (prohibited).

## Resources, functions and repository evidence

| Run/log in /tmp | Own kernel PID | Exit | Wall s | Peak RSS evidence |
|---|---:|---:|---:|---|
| grass_surface_trace_run1.log |44633|1, import harness|4.05|tree187MiB; time93749248B|
| grass_surface_trace_run2.log |45597|0, T3 resume|10.13|tree233MiB; time93913088B|
| grass_surface_trace_final.log |46353|0, assembled68|10.14|tree213MiB; time268730368B|
| grass_surface_trace_density.log |46941|0, final70|10.13|tree215MiB; time93782016B|

All used the4GiB watchdog, one own kernel at a time, HistoryLength0, cache
clearing and named progress inside each constrained call. Short-run time
statistics may cover only the launcher; watchdog tree RSS is separately
reported. Largest measured time RSS256.3MiB; no cap or swap-growth STOP.
`ps -p 44633,45597,46353,46941 -o pid,ppid,rss,etime,command` -> header only;
`pgrep -fl WolframKernel` -> no matches. No own process killed; no .mx created.
The initially planned single invocation became four because of the registered
import repair, assembled-entry validation and explicit density discriminators.
Only the last two new density identities changed the refutation evidence;
earlier successful physical checks did not change verdict.

Functions added: **none**. Imported sourceAssignment/exact/verify/grad; search
and nearest existing bodies are in the first record. The inverse Taylor input
jets are certified by product identities; all connection/curvature/stress
operations execute held existing bodies, not a second geometry engine.
Sequential review passes: formula/sign correctness; arbitrary K,j and N>0
edge cases including N<1; common-gauge refusal and density refutation.
Excluded N<=0, characteristic surface, cusp/g=0 and excluded IL poles are
hypothesis failures, not extensions tested by this local theorem.

Local step commits before T6: `aa0938a` T1, `7e818c7` T5, `6d714bf` T2,
`e4ea1f1` T3, `bdbdf34` T4. T6 is the commit containing this completion entry.
Concurrent unrelated commits remained untouched. Start HEAD in chunk1;
actual end HEAD and T6 hash are reported in the lane reply.
Prelanding blob scan command:
`git rev-list --objects origin/dev..HEAD | cut -d' ' -f1 | git cat-file --batch-check | awk '$2=="blob" && $3>1000000'`
-> no output; repeated after T6. No branch, push, vendored edit or HANDOFF edit.
