# Lane E continuation 2 — E3 and E5

2026-11-15; start HEAD `6e0647ca451d3c8548aacdaa25866d23ab3a55db`, branch `dev`.
Only the lane E script and record chunks may change; HANDOFF remains
dispatcher-owned. Other sessions' changes are excluded from every commit.

## Owner ruling and execution plan

The owner has deferred E4 and removed it as an E3 prerequisite. E4 remains
UNVERIFIED; reopen only if E3 fails or a later implementation disagrees with
a spherical general-m reference. No E4 run or instrumentation in this turn.
This supersedes the E35 guard and proposed E4 resumption in chunk 3.

1. E3 once: rebuild the deleted geometry/operator caches through the same
   held source, without repeating E1/E2 regressions. Check four off-shell
   general-m Bianchi components, the background-residual decomposition,
   and four Einstein-fluid conservation components with BG-E1 named.
   Every component prints progress and has a 1200 s TimeConstrained limit.
2. If the generic on-shell check times out, one registered componentwise
   attempt, retaining R19/R30 as symbols for the already verified IL
   combinations. A second timeout stops that identity; completed off-shell
   results survive. No speculative physical changes.
3. E5 once after E3: flip only the force sign in IL27 inside delta T;
   verify the stress change and display a nonzero divergence counterterm.
   Record dependencies/count and lane G's assumption; commit each completed
   numbered step by explicit owned paths. Delete owned caches at the end.

Wall budget 2 h. One owned kernel at a time; no agents, numerics or symbol
analysis. Estimate 1–3 GiB from the inherited tensor class (measured 577 MiB
maximum tree); watchdog 4 GiB and /usr/bin/time -l for every invocation.
Preflight swap used 2578.25 MiB; latest Jetsam remains
`JetsamEvent-2026-11-15-005206.ips`; no Wolfram process at preflight.

## Reuse and harness inspection

Search:
`rg -n 'fullgr_einstein|E35|E3_IL19|OFFSHELL_BIANCHI|divergenceChange|momentum19' wolfram records/qnm -g '*.wl' -g '*.md' -m 5`.
Nearest tensor divergence remains `egal_six_field.wl:721–729`;
IL energy/momentum and scalar combinations remain
`egal_il92_full_gr.wl:120–148,296–305`. No new mathematical function planned.
The three inherited wrappers are listed in chunk 3; no production function.

The initial script lacks an assignment of `azimuthUnitCov`, required by
the imported psi31 expression. Candidate readings: a cache supplies it,
or a prerequisite was omitted. The stage/operator DumpSave inventories
contain no such symbol (`egal_m0_general_omega.wl:111–113`, lane E:120);
the original IL prerequisite is `egal_il92_full_gr.wl:164`. Import that
existing assignment before psi31; no equation changes.

## Results

E3 PASS with the scalar-sign replacement below. E5 PASS, wrong sign rejected;
see [completion and resources](fullgr_einstein_5.md).
E1/E2 inherited PASS; E6 inherited REPORTED.

First E3 invocation: all four off-shell Bianchi and four background-residual
components are exactly zero. Coupled component b=1 is nonzero (not a timeout);
exit 1, PID 88672, wall 366.22 s, watchdog tree peak 1602 MiB, launcher
maximum RSS 93847552 B, reported launcher CPU 5.48 s, 0 swaps. The observed
kernel CPU sample at elapsed 325 s was 326.17 s; launcher CPU accounting
does not capture this kernel's full cost. Full residual is in the 302068 B
log `/tmp/grass-e-cont2-e3.log`; no mathematical verdict before attribution.

Discriminator: compare the imported Eq8/9 matter decomposition, the Eq19
momentum rewrite and the Eq30 scalar rewrite separately, before changing
any formula. Candidate causes: missing/mismatched imported prerequisite;
or failure of the claimed combined identity on the stated background.
Run E3D on the same cache; E1/E2 and off-shell Bianchi are not repeated.

## E3 attribution and exact replacement

E3D: `E3_DIAG_EOS=0`, `E3_DIAG_MOMENTUM_1` through `_4=0`, and
`E3_DIAG_SCALAR=0`. Thus density28 equals density16, momentum is H R19,
and energy is **i R30**. Signature -+++ gives
`q_b{}^c J_c=J_b+u_b(u.J)` and `energy=-u.J`, hence
`J=momentum+u energy`, not the registered minus sign. The original test at
commit `196f41f`, `wolfram/egal_fullgr_einstein.wl:197`, used the wrong
plus sign in `J-H R19+i u R30`. No IL input equation is changed.

Stopped E3D's redundant wrong-sign recombination after the discriminator:
TERM then KILL of owned PID 97971 only, exit137, wall300.00s, CPU304.10s,
time maximum RSS1371291648B, watchdog1122MiB,0 swaps. Before termination,
`ps` showed elapsed288s, CPU289.59s, RSS673136KiB. No completed matter
recombination residual in this invocation; its six zeros above survive.

Corrected E3C tests the direct stress divergence against the reconstructed
R19/30, without re-running the completed Bianchi check. PID467, exit0:
`E3_IL19_IL30_1=0` through `_4=0`; arbitrary m, omega, four metric potentials,
Omega(r,theta), A and independent Q jets retained. `E3_CURRENT_SPLIT` is four
zeros for an arbitrary four-current. Wall20.28s, reported launcher CPU0.34s,
watchdog200MiB, time maximum RSS93962240B,0 swaps.

The exact corrected identity, with BG-E1 applied only as specified below, is

\[
 J_b=H R19_b+i u_bR30,\qquad
 \boxed{\nabla^a E_{ab}=-8\pi H R19_b-8\pi i u_b R30.}
\]

The originally requested plus-scalar-sign target therefore has counterterm
`-16 pi i u_b R30` in div(E). The script also verifies a compact exact
force-free witness: m=0, h=0, constant V=v0, rho=rho0, p=p0, Gamma=gamma0,
and rational metric chart `(gam,rot,ang,warp,mer)=(1,0,0,1,1)` give
`R30=omega (rho0+p0)^2 v0/(p0 gamma0)` and

\[
 J-HR19+i uR30=
 \left(-\frac{2i\omega(\rho_0+p_0)^2v_0}{p_0\Gamma_0},0,0,0\right).
\]

`E3_OLD_SIGN_COUNTERTERM={0,0,0,0}` compares that displayed result exactly;
it is nonzero for nonzero omega,H,v0,K. This witness tests the matter
identity using background fluid Eq3, not an Einstein solution. The general
four-component corrected identity above supplies the BG-E1 consequence.
The corresponding old-sign div(E) counterterm is
`{16 pi i omega (rho0+p0)^2 v0/(p0 gamma0),0,0,0}` after BG-E1 removal of K.
No force-sign or EOS change was needed. One sign correction, successful;
no timeout fallback, E4 resumption or further physical alteration.

Falsifiers checked: nonzero corrected component, nonzero current-split
residual, or a vanishing old-sign witness as a rational expression; all absent.
The originally proposed combined identity is REPLACED, not a pass.

## Dependency statement and count — E3 PASS with replacement

Use the residual definitions in chunk 2. Off shell the target is
`div(delta G)-K[G]=0` and
`div(E)-K[G-8 pi T]=-8 pi J`, including both inverse-metric and connection
variations. **BG-E1** is the exact background Einstein equation
`G_ab=8 pi T_ab` throughout a neighbourhood, including its derivatives;
it removes precisely `K[G-8 pi T]`. It does not set `K[G]` or `K[T]`
separately to zero. Background fluid Eq3, `D_A p=-H a_A`, is a separate
named use in identifying J with IL19/30; IL33 supplies meridional Q symmetry.

For the verified IL24 inverse and IL27 reconstruction, `R19_b=0` on the
three-dimensional rest space (IL record C3–C5). Thus the target becomes

\[
 \nabla^a E_{ab}=-8\pi i u_b R30,\qquad
 q_c{}^b\nabla^a E_{ab}=0,\qquad
 u^b\nabla^a E_{ab}=8\pi i R30.
\]

The three projected relations and the longitudinal relation are the four
differential identities. All ten Einstein equations imply IL30 by the last
relation; this uses no division by omega. Conversely, IL30 supplies four
homogeneous differential relations among the Einstein residuals. No chosen
individual Einstein component follows pointwise from the other rows by
this identity alone; any elimination of metric constraint rows needs a
separate propagation and data argument. In particular, "four identities"
does not mean "any four Einstein rows may be deleted".

This statement uses the open interior chart `H!=0`, `K=p Gamma!=0`,
`s=sigma gamma!=0`, and nonzero rest-space `det(M)=det(Q^-1)`; the metric is
nondegenerate and u is normalized. A four-dimensional Q inverse is neither
assumed nor used. Limits of this chart remain `ASSUMED (lane B)`.

| region | fields | ungauged rows | differential identities | formal rows minus identities |
|---|---:|---:|---:|---:|
|interior|11: ten h plus V|11: ten E plus R30|4|7|
|exterior|10: ten h|10: vacuum E|4|6|

Four gauge functions and four explicit Lorenz rows are `ASSUMED (lane G)`.
With those rows appended the formal counts are `(15-4)=11` inside and
`(14-4)=10` outside. The ungauged formal counts likewise match fields minus
four gauge functions. These are dependency counts, not a proof of row rank,
solvability, ellipticity, gauge attainment, residual-kernel removal, or a
boundary-value problem. No gauge is imposed here; `K_ab[C]` remains lane G's
symbol. No boundary or symbol result is re-derived.

Lane G's assumption at `fullgr_gauge_2.md:154` is CONFIRMED:
on an exact Einstein-fluid background, IL19=0 and IL30=0 imply div(E)=0.
The scalar-sign replacement changes the identity away from the fluid
equations, not this zero-residual consequence. Gauge construction,
constraint enforcement, residual gauge and its data remain
`ASSUMED (lane G)`. Singular-chart extensions, regularity, surface/matching
and outgoing data remain `ASSUMED (lane B)`; none entered the E3 proof.

## E3 commands and resources

Commands, run sequentially from the repository root:
```sh
/usr/bin/time -l /Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 4 wolfram/egal_fullgr_einstein.wl E3 > /tmp/grass-e-cont2-e3.log 2>&1
/usr/bin/time -l /Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 4 wolfram/egal_fullgr_einstein.wl E3D > /tmp/grass-e-cont2-e3d.log 2>&1
/usr/bin/time -l /Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 4 wolfram/egal_fullgr_einstein.wl E3C > /tmp/grass-e-cont2-e3c.log 2>&1
```

The E3D recombination was stopped once the sign discriminator completed;
its final driver retains only the completed EOS/momentum/scalar checks.
All invocations reused one geometry stage (69323B) and one operator cache;
no E1/E2 regression or E4 was repeated. All three runs reported0 swaps;
machine swap stayed2578.25MiB. No licence or seat failure. E3 initial
manual RSS sample2000960KiB exceeds its sampled watchdog peak1602MiB;
the largest observed kernel sample was1954.0625MiB, still below4GiB.
The launcher maximum RSS/CPU can undercount the linked kernel; both
accounting channels are recorded, neither is called a complete tree peak.
