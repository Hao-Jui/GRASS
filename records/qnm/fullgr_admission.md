# Full-GR IL admission of target modes and EOS surfaces

Lane M, owner-funded 2026-11-15; accepted continuation executed on `dev`.
Start HEAD: `f8f3973bcc4a8968438f3bf4ca9156b0da338a9d`.
Only this record and its chunks, `wolfram/egal_fullgr_admission.wl`, and
`records/qnm/fullgr_admission_evidence/` may change. No HANDOFF/memory edit.
Lane C (`brief_fullgr_complementing_sol_20261115.md`, `*fullgr_complementing*`)
may run a concurrent kernel; other sessions edit/build `src/` and commit to
`dev`. Their files and outputs are read-only. No build or GRASS run here.

## Plan before edits

1. M1/M2: one combined exact kernel. Import the established held-source
   selector/checker and vorticity contractions; stage the circular metric
   once, without connection/curvature (antisymmetry cancels connections).
   Separate regular real nulls from poles, including kappa=0; check the
   complex-frequency minimum, Newtonian answer and spherical slow rotation.
2. M3: survey stored file headers/formats and writers. Select at most three
   rigid GR backgrounds, prioritising the verified N=1 neutral model, a
   faster rotator and a realistic table. Missing fields mean skip M4, no run.
3. M4/M5/M6: one disposable Wolfram evaluation kernel, models sequential;
   one derivative-order comparison per model, two EOS tables maximum;
   zero-dragging mutation on one model only. Persist small provenance TSVs.
4. Separate correctness, edge-case and refutation review; local explicit-path
   commits per completed step, no branch/push; <=20 evidence files, <=1 MB.

Stops: failed M2 Newtonian known answer after prerequisites, memory/swap
attributable to this kernel, 4 h wall (began 2026-11-16 02:42 UTC). License/seat:
wait 5 min, at most four retries, then stop symbolic work; never SymPy.
Exact-class estimate <0.5 GiB (small 4D contractions, no curvature history),
cap 4 GiB; one own kernel, 1200 s per section, first run `/usr/bin/time -l`.
Numerical estimate recorded after input sizes are known. Preflight swap used
2546.25 MiB; no Wolfram kernel at inspection. Newest Jetsam 19:35 local is
pre-existing; inspect fresh swap/process state before dispatch.

## Contract attack, reuse and settled items

The contract's unconditional baseline variable list (:28-33) is conditional
on design admission (`fullgr_design.md:36-45`). Excluding omega=0 does not
exclude nonzero real frequencies arbitrarily near it; this lane tests both
one-sided real approaches. It does not certify global modes or boundary
solvability. The m=0 record uses time rate s_old=-i omega_old, with
omega_old=-omega_here, hence s_old=i omega_here; here s=gamma(omega+m Omega).

ASSUMED (lane B): B1's rigid cold Q_mer and pole/type results
(`fullgr_boundary.md:84-165`); B2's surface theorem and differentiated
power-law hypotheses (`fullgr_boundary_2.md:10-21`).
ASSUMED (lane G): coupled meridional symbol loses rank precisely at a real
covector null (`fullgr_gauge_2.md:70-100`). Neither result is re-derived.
No result from lane C is needed or claimed.

Already settled, cite instead of rerun: w=2 IL angular-velocity vector;
real rigid inertial window; nonzero-spherical-frequency slow-rotation branch
admission (B1:96-138); IL22-23 conventions and GRASS map
(`il92_full_gr_2.md:91-106,153-172`); primitive m=0 displacement form has 17
fields and avoids this inversion (`m0_general_omega.md:106-161`,
`m0_general_omega_boundary.md:19-24`). Neutral residuals are not nonzero mode
frequencies (`records/neutral/physical_fmode.md:14-19`). The m=4/5 literature
gap is closed by owner ruling (`HANDOFF.md:1212-1229`); not reopened.
Paper scan pp.394-395 visually checked; Eq22 has no factor 1/2, Eq23 does.

Reuse searches:
`rg -n 'epsilon4|vorticity|generalizedOmega|covUCov|bg =|backgroundRules' wolfram/egal_six_field.wl`
and `rg -n 'FiniteDifference|InterpolatingPolynomial|DerivativeFilter|Differences\[|Interpolation\[' wolfram -g '*.wl' -g '*.wls' -m 5`.
Reuse `egal_m0_general_omega.wl:19-47` selector/exact checker and
`verify_sf_velocity_discriminator.wls:71,77-80` epsilon/vorticity bodies;
metric owner `egal_six_field.wl:853-854`. No new geometry engine.
Functions added/planned: none (imported existing definitions only; disposable
evaluation will use built-ins and straight-line expressions).

## Harness diagnosis before completion

First combined run: PID20315, exit1, wall2.02s, CPU1.21s, launcher peak
264634368 B; watchdog missed the <2s kernel (0 MiB sample), swaps0.
`M1_POLE_ZERO_RESIDUE=2*u`. Candidates: incorrect residue sign in assertion;
incorrect Q eigenvalue order. Discriminator: imported Q is u/s plus a term
regular at zero; the displayed Limit returns +u. Cause: the new assertion
added u instead of subtracting it (`egal_fullgr_admission.wl:38`).
Harness correction only, no admission criterion changed. Review also replaced
two ambiguous postfix pure-function arguments with explicit differences and
made the areal derivative substitution apply before polynomial expansion.
This is the pre-registered harness branch; exact prerequisites still pending.

Second run PID20588: M1 PASS; M2's
regression to B1 stopped on `(Sqrt[r^2 A B C^2]-r C Sqrt[A B])*...`.
Candidates: rigid-vorticity identity failure; checker lost positive-chart
assumptions after simplifying only one side. The displayed factor is zero
under r,A,B,C>0, already registered in `positivity`; cause: the regression
assertion lacked that assumption (`egal_fullgr_admission.wl:73`). Apply
`FullSimplify[...,positivity]` to the difference. No physical identity changed.
Wall2.03s, CPU1.40s, launcher279347200 B, watchdog0 MiB sample, swaps0.

## M1 — exact complex admission and near-real scale

Let kappa>=0 (the sign of a real kappa is immaterial), s=a+i b and |k|=1.
With u=k_parallel^2 in [0,1], B1 gives

```text
Q(k,k) = u/s + (1-u)s/(s^2-kappa^2)
       = (s^2-kappa^2 u)/[s(s^2-kappa^2)].
```

For kappa>0, the regular null set is **b=0, 0<|a|<kappa**. Exact real
quantifier elimination plus logical equivalence check passed, not sampling.
The poles are s=0,+kappa,-kappa; they are not nulls of a defined Q. Their
quadratic-form residues are u,(1-u)/2,(1-u)/2 respectively. A special k can
cancel one residue, not the matrix pole. At kappa=0, Q=I/s: only pole0,
no regular real-covector null at any complex s!=0. Thus nulls UNION poles are
the closed real interval [-kappa,kappa], including its collapsed kappa=0 case.
No nonreal s is excluded by this fluid criterion on the rigid cold chart.

The exact minimum for kappa>0 is

```text
min_|k|=1 |Q(k,k)| = dist(s^2,[0,kappa^2]) / |s(s^2-kappa^2)|,
u_* = Clip[(a^2-b^2)/kappa^2,{0,1}].
```

The squared numerator is a strictly convex quadratic in u (second derivative
2 kappa^4), so projection onto [0,1] proves the global minimum. For fixed
0<|a|<kappa and b->0, it is `2 |b|/(kappa^2-a^2)+O(|b|^3)`.
For a=0, it is exactly `|b|/(kappa^2+b^2)`, leading `|b|/kappa^2`.
At a=+/-kappa the minimum instead tends to 1/kappa while the matrix has a
pole; at kappa=0 the minimum is 1/|s|. These limits are not interchangeable.
Nonreal admission therefore supplies no uniform small-imaginary-part margin
inside the real window. Here b=gamma Im(omega), pointwise.

Command (combined M1/M2):
`/usr/bin/time -l /Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 4 wolfram/egal_fullgr_admission.wl > records/qnm/fullgr_admission_evidence/exact.log 2>&1`.
Final PID22015, exit0, wall4.05s, wrapper CPU0.09s (kernel child CPU not
accounted by this time wrapper), watchdog peak296 MiB, launcher93700096 B,
swaps0; `ADMISSION_EXACT_GROUPS=21 PASS`. Ten M1 exact residual groups zero
plus null-set equivalence; eleven M2 groups zero. No cache written.
Falsifier checked: a nonreal null, extra pole, wrong distance/minimum or wrong
leading coefficient; absent. Nulls of a complex covector are not this test.

## M2 — rigid-rotation geometry and known answers

The single geometry stage uses `A=e^(gama+rho)`,
`B=e^(gama-rho) r^2 sin(theta)^2`, `C=e^(2 alpha)`, `W=ww`,
`Delta=Omega-W`, `v^2=B Delta^2/A`, `gamma=[A(1-v^2)]^(-1/2)`.
Here rho is the GRASS potential, never energy density. Let

```text
J_A = Delta partial_A log(B/A) - (1+v^2) partial_A W.
w^a = gamma^2 sqrt(A B)/(r C) (0,J_theta,-J_r,0),
kappa^2 = gamma^4 A B/C [J_r^2+J_theta^2/r^2].
rho_k^2 = B/[C Omega^2(1-v^2)] [J_r^2+J_theta^2/r^2].
```

This is IL22 evaluated by the existing epsilon/vorticity body, not a second
curl implementation. Normalisation, rigid regression to IL23 and each
displayed equality have exact zero differences (`exact.log`, M2 groups).
The usable regular coordinate expression is

```text
rho_k^2 = exp(gama-rho-2 alpha)/[Omega^2(1-v^2)] * {
 sin(theta)^2 [2 Delta(1-r rho_,r)-(1+v^2)r ww_,r]^2
 +[2 Delta(cos(theta)-sin(theta)rho_,theta)
                  -(1+v^2)sin(theta)ww_,theta]^2 }.
```

It has no inverse r or sin(theta). For smooth central/axis fields and
elementary flatness `gama-rho=2 alpha` there,
`rho_k=2 |1-ww/Omega|` at the centre and along the axis. Generic field
regularity, not arbitrary coordinate jet values at the axis, is assumed.
Omega=0 makes rho_k undefined: do not divide by it; use kappa=0 and M1's
nonzero-s static admission. Finite rotation in flat spacetime gives
`rho_k=2/sqrt(1-Omega^2 r^2 sin(theta)^2)`, verified before taking the
Newtonian limit. `M2_NEWTONIAN_KNOWN_ANSWER=0`, **rho_k -> 2 exactly**.

Slow rigid rotation on a static spherical background, areal radius R and
`ds^2=-e^(2 nu)dt^2+e^(2 lambda)dR^2+R^2 dOmega_2^2`, set
`f(R)=ww/Omega` at first order. The checked closed form is

```text
gamma = e^(-nu) + O(Omega^2),
rho_k^2 = 4(1-f)^2 cos(theta)^2
 + e^(-2 lambda) [2(1-f)(1-R nu')-R f']^2 sin(theta)^2 + O(Omega^2),
kappa = e^(-nu) |Omega| rho_k + O(|Omega|^3).
```

The lapse redshift cancels from kappa/gamma but its radial gradient remains;
the spatial redshift and both frame-dragging factors are displayed. Isotropic
form has square bracket `2(1-f)(1+r alpha'-r nu')-r f'`; the areal map
`R=r e^alpha`, `1+r alpha'=e^(-lambda)` gives exact residual0. No Einstein
equation or new slow-rotation solution is assumed. Resources are the same
PID22015 run already recorded, not a second M2 job.
Falsifiers checked: wrong IL22 factor/orientation, nonzero square-norm or
coordinate-map difference, Newtonian limit other than2; absent.

M3-M6 results follow in the continuation record.
