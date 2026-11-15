# Axisymmetric neutral point at fixed baryon angular-momentum distribution

2026-11-15; derivation only; base `62b0aff560617914e788c62e376a7fe973ef19cc`, `dev`.

Work plan, recorded before the proof-script edit:
1. A: general circular-metric Euler one-form, its linearized curl, local first integral; exact checks and global/zero-rotation discriminators; commit.
2. B: baryon pushforward, conditional converse and relabeling kernel; exact checks including disconnected/critical levels; commit.
3. C: differentiated cold TOV plus derived first-law identity, fixed-N obstruction and dropped-constraint refusal; commit; STOP if C fails.
4. Closure: count and boundary/regularity requirements; compare signed residuals; distinguish formal statements from unmeasured discrete errors; commit.
5. Read-only Fortran reuse/call-site survey, new-function inventory, independent derivation audit and final evidence; commit.

Only this record and `wolfram/egal_m0_neutral.wl` may change. No curvature tensors
are needed, so no shared tensor cache or DumpSave file is created. Each identity
runs once through Formosa's existing RSS watchdog at 4 GiB, with a 600 s limit;
estimated peak 0.4–0.8 GiB (small symbolic expressions, no tensor histories).
`$HistoryLength=0`; first run also uses `/usr/bin/time -l`. No numerical runs.

Standing scope: `docs/neutral_modes_plan.md:20` and `HANDOFF.md:3` lift the older
m=0 deferral for this derivation only. `HANDOFF.md:79` keeps the SF98 six-field
route paused; this lane does not reopen it. F-branch identification remains an
open owner ruling (`docs/neutral_modes_plan.md:266`), including for tangent-only
detection. The older displacement requirement at `docs/neutral_modes_plan.md:254`
is retained as a comparison, not assumed superseded by an unproved reduction.

Functions added now: none (Fortran); proof sections only. Reuse inspection:
`rg -n 'h.u_phi|specific.angular|baryon|dM|first.law|TOV|lineariz|tangent|delta.?omega' wolfram src/neutral src/theory src/core -g '!egal_six_field.wl'`.
Nearest existing symbolic checks: `wolfram/verify_static_tide_limit.wls:28`
(exact zero/assertion idiom), no existing fixed-N(j) proof found by this search.

## A — Euler integrability

Units G=c=1; h=(e+p)/n is specific enthalpy (GRASS stores log h).
For arbitrary circular metric block (a,b,c)=(g_tt,g_tphi,g_phiphi),
D=-a-2 Omega b-Omega^2 c>0, u^t=D^(-1/2), u_phi=u^t(b+Omega c).
Euler is exactly `dE+j dOmega=0`, E=h/u^t, j=h u_phi.
Uniform rotation gives E0=C>0; its variation is
`d(delta E)+j0 d(delta Omega)=0`, with obstruction `dj0 wedge d(delta Omega)`.
On a regular foliation with connected levels, delta Omega=g(j0) locally and
`delta E+P(j0)=delta C`, P'(j)=j g'(j). A global first integral also requires
vanishing periods on a multiply connected domain; global g needs matching
branches and a smooth extension across critical levels.

Unconditional global iff REFUTED: on a connected x-domain,
j0=x^2, delta Omega=x, delta E=-x^3/3 has Euler residual 0 but
delta Omega(x)-delta Omega(-x)=2x. At Omega0=0, j0=0, Euler is only
d(delta E)=0; delta Omega=x remains unrestricted (derivative 1).
These are obstructions to the reduction, not counterexamples to the local
Euler identity. Proposed ruling: retain displacement constraints; use g(j0)
only on a certified regular rotating foliation. No global fixed-N(j) approval.

Command: `/usr/bin/time -l /Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 4 wolfram/egal_m0_neutral.wl A`.
Key output: `EXACT_ZEROS=7 COUNTERTERMS=2`, `IDENTITY_A=PASS`, exit 0;
counterterms `2*x`, `1`; kernel PID 14208; `pgrep -fl WolframKernel` empty.
2.03 s wall, 0.10 s CPU, maximum RSS 93,978,624 bytes, 0 swaps.
The wrapper's 2 s sampling reports 0 MiB for this sub-second kernel; that is
an unresolved sampling limitation, not a measured zero-memory kernel.
