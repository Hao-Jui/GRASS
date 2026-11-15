# Axisymmetric neutral point at fixed baryon angular-momentum distribution

2026-11-15; derivation only; base `62b0aff560617914e788c62e376a7fe973ef19cc`, `dev`; standing/source citations refer to this base.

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

Let mu=beta d^3x=n u^t sqrt(-g) d^3x on an axisymmetric t-slice,
extended by zero; delta beta includes moving-support variation. For the brief's
density-zero surface, its simpler interior formula has no surface delta term.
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
The symbolic converse check verifies the specified flux relation; global
existence and smooth endpoint extension remain hypotheses.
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
The symbolic root check verifies this first-law reduction; TOV-family local
uniqueness and nonzero central normalization are hypotheses, not CAS proofs.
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

## Read-only Fortran survey

Verdict: a common discrete tangent is feasible in principle, not supplied today.
Differentiate the unrelaxed residual of the background map with consistent
surface/r_e coordinates and fresh probe caches, not the iteration histories.
No Fortran, CMake, tests, parameters, docs or HANDOFF edits belong to this lane.

| Existing owner/body | Reuse or parameterization; evidence |
| --- | --- |
| `spin_integration_mod` | Call `get_all_targets` at `src/theory/spin_integration_mod.f90:427`: precompute, source, project/integrate, reconstruct at :444/:447/:450/:453. Keep Green bodies at :283/:323 and reconstruction :390 common; parameterize sources/probes rather than copy them. Alpha is separate at :474, axis condition :552. GR has rho/gama/alpha/ww; target_sphi is a scalar field, not alpha. |
| `spin_updates_mod` | `update_equatorial_radius` :24 uses h_center and r_ratio (:60/:41); use its geometry consistently, without fixing the perturbation to a prescribed shape. `update_angular_velocity` :87 forces zero rotation within 1e-3 of r_ratio=1 (:107), uniform Omg (:127), or two preset laws (:128). It must accept a general perturbative local response; differentiating the uniform assignment alone forbids the required freedom. |
| Fluid/EOS | Call/parameterize `barotropic_enthalpy` at `src/theory/spin_updates_mod.f90:15`, `update_eos_and_velocity` :245, and the existing EOS loop :316. Rotation primitive is added at :297/:303; generalize its owner instead of adding another Bernoulli body. H is log h (`src/core/eos_mod.f90:85`); use exp(H) for j. EOS derivatives must follow `interp_eos_dual` :329 / `hermite_eval_dual` :276, not the independent raw-table estimator :400. |
| `rotation_law_mod` | `src/theory/rotational_law_mod.f90:28` and :61 are prescribed const_j/Uryu residuals; :69 computes F=u^t u_phi, not h u_phi. `intF` :73 is the Uryu primitive, not arbitrary g(j0). Parameterize rotation/Bernoulli evaluation in these owners only where the regular-foliation reduction applies; displacement constraints stay in src/neutral. |
| Relaxation/JVP | `src/theory/spin_relaxation_mod.f90:33` holds histories; :301 is mixing and :325 Anderson. These are convergence devices. `src/theory/relaxation_mod.f90:378` already computes a finite-difference JVP; expose/parameterize it (private by :78/:81), do not copy it. Its callers are :269/:356; `jfnk_solve` :178 has no src/tests caller in the exact search below. FD error and switching surfaces remain unmeasured. |
| Packing/probe state | `pack_relaxation_fields` / `unpack_relaxation_fields` at `src/theory/relaxation_mod.f90:120`/:147 pack 3 metric fields plus optional scalar (:116/:143), not the 4 GR potentials. Extend the common route. `src/theory/rotation_solver_mod.f90:92`/:111/:172 rescales fields/Omega, :186 writes output; extract a returning raw-residual adapter without calling the full converged/output driver for each JVP. |
| Baryons/quadrature | Move/parameterize existing baryon-density assembly `src/core/analysis_mod.f90:92`, geometry weights :117 and n0 conversion :409, then call `src/tool/toolkit_mod.f90:292` for integration. Include their derivatives and moving support. No duplicate mass integrator. |
| Linear algebra/branch | Call LAPACK interfaces `src/tool/lapack_interfaces_mod.f90:64` (DGESV), :92 (SVD). `find_projected_mode` at `src/neutral/nonaxisymmetric/f_mode_continuation_mod.f90:13` has constraint projection and physical overlap (:141); move/parameterize reusable overlap only after specifying this mode's norm. Its generalized trial eigenproblem (:127) does not establish the m=0 operator. |

Complete exact-symbol call-site inspection for the named equilibrium bodies:
`rotation_solver_mod.f90:81/:89/:93/:97/:107` calls the radius/rotation/EOS/
target/alpha bodies; no other src/tests caller found. Bernoulli callers are
`spin_updates_mod.f90:282/:287` and `stationary_f_mode_mod.f90:426`.
Anderson callers: `spin_relaxation_mod.f90:325/:326/:327/:345`.
Preset-law callbacks: `spin_updates_mod.f90:143/:156/:177/:194/:214/:236`,
`rotational_law_mod.f90:138/:156`; intF caller `spin_updates_mod.f90:303`.
Search commands (the exact-symbol inspection included all these names, no LSP):
`rg -n 'call (get_all_targets|update_alpha_potential|update_equatorial_radius|update_angular_velocity|update_eos_and_velocity)' src tests` -> exactly the five rotation_solver call sites above.
`rg -n '\bcall[[:space:]]+jfnk_solve\b' src tests -g '*.f90'` -> no matches, exit 1.
`rg -n -i 'lagrang|circulation|push.?forward|fixed.?n.?j|bordered|delta.*j|jacobian.*(action|vector)|apply_jacobian' src Legacy_branches -g '*.f90' -g '*.F90' -g '*.cpp' -g '*.hpp' -g '*.h'`.
`rg -n -i 'subroutine.*(equilibrium.*residual|axisymmetric|displacement|circulation|fixed.*nj)|function.*(equilibrium.*residual|axisymmetric|displacement|circulation|fixed.*nj)|delta.*j|pushforward|bordered' src Legacy_branches wolfram -g '*.f90' -g '*.F90' -g '*.wl' -g '*.wls' -g '!egal_six_field.wl' -g '!egal_m0_neutral.wl'`.
These operation searches found no existing local ring-constraint or constrained
m=0 residual body. Nearest momentum proof is `wolfram/verify_uryu_momentum_inversion.wls:12`, an algebraic F inversion, not transport of h u_phi.

Later-lane new-function inventory (provisional names, Fortran only):
| New body | Why the nearest existing body cannot serve unchanged |
| --- | --- |
| `evaluate_axisymmetric_equilibrium_residual` | Adapter calling the common metric/hydro owners above; `rotation_solver_mod.f90:27` converges prescribed-law neighbours and has output side effects (:186), rather than returning a frozen-state constrained residual. No copied source, Green, EOS or JVP operation. |
| `evaluate_ring_conservation` | Local conservative delta baryon / Delta j rows, quotient and boundary conditions; nearest `energy_projection_mod.f90:57`/:76/:79 divides by m Omega and projects an m>0 velocity formulation. It cannot represent these regular local constraints. Call common derivative/quadrature owners. |
| `solve_axisymmetric_neutral` | Normalized bordered compatibility solve and physical branch data; nearest `stationary_f_mode_mod.f90:55` solves the distinct SF trial system, whose point preparation refuses m=0 (`stationary_metric_mod.f90:42`). Reuse LAPACK and eligible overlap code, no second solver algebra body. |
Parameterize existing `evaluate_neutral_constraint` (`src/neutral/neutral_constraint_mod.f90:59`), not a parallel dispatch. Extend existing EOS/packing/JVP APIs as above. No new function is authorized or implemented by this lane; no production Python or C++.

Disposition: STOP the unrestricted fixed-N(j)/global-g reduction; retain the
qualified displacement formulation. A local identity and B forward/conditional
converse pass; unconditional equivalences fail; radial C passes. All independent
steps are complete. Implementation needs owner resolution of F identification
and the unmeasured closure/sign/truncation bars, not another symbolic repetition.

Final checks: `git diff --check` clean; this record meets the 250-line cap;
`pgrep -x WolframKernel` and `ps -p 14208,14771,16324 -o pid=,comm=` empty.
Time-reported maximum RSS A/B/C: 89.63/89.50/89.45 MiB; watchdog sampling
cannot resolve these sub-second peaks. All three jobs report 0 swaps; machine
swap use unchanged at 2618.25 MiB. No symbolic harness failure or rerun.
Concurrent owner commits `4aacc3c`, `6f745ea`, `526cd66` changed HANDOFF;
this lane's commits touch only the two authorized deliverables. No new Fortran
function, branch, worktree, push, generated cache, or enduring raw output.
`git rev-list --objects origin/dev..HEAD | cut -d' ' -f1 | git cat-file --batch-check | awk '$2=="blob" && $3>1000000'` -> no hits.
