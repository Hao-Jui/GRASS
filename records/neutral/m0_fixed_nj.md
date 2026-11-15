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

## B — Baryon pushforward and relabelings

Let mu=beta d^3x=n u^t sqrt(-g) d^3x on an axisymmetric t-slice.
Local constraints: `delta beta=-div(beta xi)`, `delta j=-xi.grad j0`.
For every smooth f, the exact identity is
`delta[beta f(j)]+div[beta xi f(j0)]=0`.
With no baryon flux through the material boundary it implies delta N(J)=0,
where `delta N(J)=integral[Theta(J-j0) delta beta-beta delta_D(J-j0) delta j]`.
This includes total baryon conservation at J above the support.

Converse: on each regular connected fiber use coordinates (q=j0,s), with beta
including their Jacobian. Set xi^q=-delta j and solve
`partial_s(beta xi^s)=-delta beta+partial_q(beta delta j)`.
The component integral of this right side must vanish for periodic fibers or
zero endpoint flux; delta N=0 supplies it only when fibers are connected (or
N is separately constrained on every component). Smooth bounded xi must extend
across critical levels and density-zero endpoints; the integral condition alone
does not prove this. These are extra conditions, not consequences of A.
Counterexample: two components have delta beta=+/- (1-2q), delta j=0,
0<q<1 and periodic 0<s<1. Aggregate delta N=0 and each total delta N=0,
but component fiber obstruction is +/- (1-2q).

At j0 identically 0, the weak derivative is
`Theta(J) delta Ntotal-delta_D(J) integral(beta delta j)`.
beta=1, delta beta=0, delta j=x-1/2 on 0<x<1 gives zero weak derivative,
yet Delta j=delta j cannot vanish for any xi. The classical cumulative function
is generally not differentiable at its atom J=0; do not use that derivative.
Thus the unrestricted fixed-N(j) linearization does not recover the local
constraint at zero rotation. Continue C with the displacement form.

Relabeling null space for (mu,j): `div(beta eta)=0`, `eta.grad j0=0`, zero
normal boundary flux; quotient these directions. On regular fibers,
beta eta^s=c(q), eta^q=0 (c=0 if endpoint flux requires it); arbitrary
axisymmetric eta^phi preserves mu,j. Cold circulation further requires
`dj0 wedge d eta^phi=0`, hence eta^phi=chi(j0) locally.
For the physical displacement `xi^phi=t delta Omega+chi(j0)`,
`Delta[d(h u_i dx^i)]=t dj0 wedge d(delta Omega)=0` by A.
Secular azimuthal label drift is compatible with stationary Eulerian fields.
This distinguishes the full isentropic vorticity restriction in
[GSW (2013), Eq.114](https://arxiv.org/pdf/1309.0177) from their
Eqs.118–119, which impose Delta j=0 for azimuthal trivials.

Density zero does not force divergent dN/dj: beta=d, jmax-j=d+z^2 gives
`dN/dj=integral_-sqrt(gap)^sqrt(gap) (gap-z^2) dz=4 gap^(3/2)/3 -> 0`.
Its inverse is `3/(4 gap^(3/2))`; genuine coarea divergence needs additional
critical-level geometry. This refutes the brief's unconditional surface premise.

Command: `/usr/bin/time -l /Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 4 wolfram/egal_m0_neutral.wl B`.
Key output: `EXACT_ZEROS=11 COUNTERTERMS=3`, `IDENTITY_B=PASS`, exit 0;
counterterms `1-2*q`, `x-1/2`, `3/(4*gap^(3/2))`; kernel PID 14771.
2.03 s wall, 0.07 s CPU, maximum RSS 93,847,552 bytes, 0 swaps;
wrapper sampled peak 0 MiB (same short-run limitation); pgrep empty.

## C — Nonrotating radial known answer

PASS for the displacement form in the radial sector of a smooth cold TOV
family locally parameterized by e_c, with fixed EOS, lapse at infinity and
regular material surface. This does not prove nonspherical static uniqueness.
In areal radius, K=(m+4 pi r^3 p)/[r(r-2m)],
`m'=4 pi r^2 e(p)`, `p'=-(e+p)K`, `nu'=K`.
The script differentiates all three rows, including
K_m=(1+8 pi r^2 p)/(r-2m)^2, K_p=4 pi r^2/(r-2m).
Differentiating the family gives a homogeneous tangent at every e_c before
the baryon constraint; central delta e_c fixes its nonzero amplitude.

The first law is derived, not merely substituted: let A=(1-2m/r)^(-1/2),
L=exp(nu), mu_inf=L(e+p)/n>0. Cold dn/n=de/(e+p) and TOV give
`mu_inf'=0`, `(LA)'=4 pi r(e+p) LA^3`, and exactly
`mu_inf delta(4 pi r^2 n A)=(LA delta m)'`.
Center regularity removes the lower term; exterior matching gives LA(R)=1.
Moving-surface terms also cancel at p(R)=0, so delta M=mu_inf delta N.
Local uniqueness of the regular spherical ODE family, modulo lapse gauge,
makes every radial equilibrium tangent proportional to partial_e_c.
Thus nontrivial constrained radial tangent iff N_c=0 iff M_c=0.
Dropping delta N=0 admits that tangent at EVERY e_c; its refused baryon
residual is `N_c delta e_c`, not identically zero. The first simple maximum
connected to a stable radial seed identifies F; higher extrema need branch
tracking. This qualification preserves `docs/neutral_modes_plan.md:266`.
At a simple maximum N_c=M_c/mu_inf changes sign; no simple-crossing claim
is made for degenerate extrema. No numerical EOS or mode was measured.

Command: `/usr/bin/time -l /Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 4 wolfram/egal_m0_neutral.wl C`.
Key output: `EXACT_ZEROS=11 COUNTERTERMS=1`, `IDENTITY_C=PASS`, exit 0;
counterterm `amplitude*nc`; kernel PID 16324. 2.02 s wall, 0.07 s CPU,
maximum RSS 93,798,400 bytes, 0 swaps; wrapper sampled 0 MiB as above.

## Closure and recommendation

| Form | Unknowns | Equations and qualifications |
| --- | --- | --- |
| Displacement | 4 metric potentials, delta h, delta Omega, xi^r, xi^theta: 8 fields | 4 equilibrium Einstein rows, 2 Euler components, local baryon row, Delta j row: 8; quotient relabelings and fix coordinate gauge |
| Integral, regular rotating foliation only | 4 metric fields, delta h; 1D g(j); constant delta C | 4 metric rows, first-integral row; distribution-shape constraint plus total N; critical levels/endpoint compatibility remain essential |
| Neutral detection | physical kernel amplitude, background sequence parameter | one normalization and one signed compatibility residual; count alone proves neither Fredholm closure nor ellipticity |

Axis: smooth scalar fields in cylindrical radius varpi^2, xi^varpi=O(varpi),
j0 and delta j=O(varpi^2); elementary flatness delta alpha=(delta gama-delta rho)/2.
Impose center regularity and the chosen equatorial parity. A regular g has a
smooth endpoint extension; dividing by j0 or grad j0 is inadmissible there.
Material surface: bounded xi and delta H+xi.grad H0=0, H=log h-H_surface;
use the conservative baryon row without dividing by density. No surface baryon
flux; match the metric and its appropriate normal data to the vacuum solution.
The coarea density `dN/dj=integral_level beta/|grad j0|` requires its Jacobian;
its vanishing or singularity must be diagnosed, not inferred from density alone.
Infinity: decaying asymptotically flat metric perturbations, fixed lapse and
nonrotating frame, no imposed external tide; fluid fields only on the star.
Do not eliminate the local Delta j row at Omega0=0; C concerns the radial sector.

Recommend displacement for regularity and zero-rotation consistency. A sign
test cannot distinguish exactly equivalent regular forms: both can use an
oriented bordered residual. For `[L b; q^T 0] [u; beta]=[0;1]`, a simple kernel
with left null v has `beta'=-v^T L' u/(v^T b)`, q^T u=1. It crosses only when
both numerator and borders are nonzero, with orientation continued along the
branch. A singular value or residual norm only touches zero and cannot qualify.
Background-order truncation and a rotating sign crossing are UNMEASURED; neither
constraint form is certified against those bars. No discrete operator exists
for this lane to measure. Reopen that comparison only after a common discrete
residual exists; the cheapest useful observation is one radial simple-crossing
comparison, then one F-identified rotating crossing. No sweep is proposed.
The constant-J turning point is a secular criterion, not the rotating dynamical
neutral curve: [FIS (1988)](https://adsabs.harvard.edu/pdf/1988ApJ...325..722F),
[Takami et al. (2011)](https://arxiv.org/pdf/1105.3069). Neither identifies this
lane's rotating kernel as F. The independent derivation audit agrees with A–C
and these scope limits; no production equation was changed.
