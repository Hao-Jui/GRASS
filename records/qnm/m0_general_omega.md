# General-frequency axisymmetric stellar perturbations

2026-11-15; derivation only; branch `dev`.
Start HEAD: `526cd6618160b59fdd514a86e012c423cd3e3e06`.
Owner continuation accepts execution; outgoing complex-frequency exterior only.
Source home for a later implementation: `src/qnm/quasiradial/`.

## Plan and scope, before the proof-script edit

1. Full ten-component metric perturbation in background-covariant Lorenz
   gauge; retain angular velocity, meridional displacement and thermodynamics.
   Derive equations, Bianchi dependencies, metric symbol and residual gauge.
   Stop if metric/constraint elliptic closure is unavailable (at most 3 gauges).
2. Spherical known answers: radial Chandrasekhar operator and polar/axial
   systems, including exceptional l=1. Stop if the radial identity fails.
   One generic rotating Euler/Bianchi sign mutation must be rejected.
3. Zero-frequency constrained limit against the LOCAL displacement equations
   in `records/neutral/m0_fixed_nj.md`; keep secular azimuthal displacement
   and distinguish relabelings from stationary physical currents.
4. Characteristic and boundary counts, outgoing exterior, small-frequency
   radiation order, frequency polynomial and adjoint boundary form.
5. Read-only reuse survey, proposed new-function inventory, independent
   derivation audit and final resources/commit record.

One local conventional commit per completed step; only this record, continuation
chunks (each <=250 lines), and `wolfram/egal_m0_general_omega.wl` may change.
No HANDOFF edit: this explicit lane restriction supersedes the global handoff
instruction. No production functions added; no Fortran, build or numerical runs.
Every claimed identity needs an exact zero or a displayed counterterm.
Unverified global existence will be labelled; counts alone cannot prove it.

Every symbolic run uses Formosa's existing watchdog at 6 GiB, one own kernel,
1200 s per identity, `$HistoryLength=0`, section cache clearing. Estimated
peak 2--4 GiB for full metric tensor algebra, <1 GiB for reduced identities;
first run of each class under `/usr/bin/time -l`. Background geometry/curvature
will be staged once using the existing `egal_six_field.wl` bodies and DumpSave
pattern (:209, :702); no second curvature engine. Generated caches are temporary
and untracked, not deliverables. Wall budget <=8 h from 17:48 UTC.
License blockage: wait 5 min and retry twice, then stop symbolic checks.

Standing conflicts read: `HANDOFF.md:123--181` pauses SF98 (71--74), with
noninjective ten-row radial symbol, no elliptic row selection; not reopened.
`records/neutral/m0_fixed_nj.md:36--57,64--107` refutes unconditional global
g(j0)/fixed-N(j) equivalence. Use local displacement constraints; invoke that
reduction only on regular connected fibers with smooth endpoint extension.
`docs/neutral_modes_plan.md:258--267` retains displacement, velocity and metric
fields, local Delta j, relabelings and F-branch continuation; retained here.

Reuse searches before new bodies:
`rg -n 'curvature|bianchi|contract|DumpSave|Riemann|ricciBackground' wolfram/egal_six_field.wl`;
`rg --files -uu | rg '(curvature|geometry|\\.mx|\\.zst|egal)'`.
No staged `.mx` survives in this checkout. Existing connection and curvature
formulas will be executed from their source, parameterised by the full metric
perturbation rather than copied. Nearest restricted body: six-field geometry
at `wolfram/egal_six_field.wl:162--214` (stationary six-field tensor); that
restriction cannot represent the ten time-dependent fields of this lane.

Preflight: swap 2618.25 MiB; newest Jetsam event 2026-11-15 00:52 local
(largest process clangd); no actual WolframKernel at inspection. Existing swap
allocation alone is not evidence of current thrashing. Parallel CLI source
lookup exit 4, insufficient account credit; web fallback used, no paid job.

Harness diagnosis before correction: stage attempt exit 2,
`SOURCE_ASSIGNMENT=FAIL backgroundRules count=2`; candidates were a duplicated
geometry definition versus a name reused in another section. Discriminator
`rg -n '^backgroundRules\\s*=' wolfram/egal_six_field.wl` found :182 (geometry)
and :984 (spherical pullback). Cause: unscoped importer in the new script;
scope extraction to the named source section. Equations unchanged. First
attempt 2.02 s wall, 0.98 s CPU, 189890560 B RSS, 0 swaps; PID 31306 exited.

## 1. Formulation and metric closure

Units G=c=1, signature -+++, R_ab=partial_c Gamma^c_ab-partial_b Gamma^c_ac
+Gamma^c_cd Gamma^d_ab-Gamma^c_bd Gamma^d_ac. Use A,B=r,theta and a,b=t,r,theta,phi.
Background `ds2=-A dt2+B(dphi-w dt)2+C(dr2+r2 dtheta2)`,
A=exp(gamma+rho), B=exp(gamma-rho) r2 sin2(theta), C=exp(2 alpha).
All four potentials are background data, not a restriction on the perturbation.
u^a=U(1,0,0,Omega), D=A-B(Omega-w)^2>0, U=D^(-1/2).
Cold thermodynamics: e+p=n h, de=h dn, dp=n dh; h>0 is specific enthalpy,
not GRASS's stored log h. Assume smooth causal barotrope, 0<dp/de<=1 in
the open fluid, n,e,p->0 continuously at a smooth material surface; no density
jump/phase transition, no mass-shedding cusp. Interfaces require extra matching
conditions, specified in the boundary continuation. No numerical EOS chosen.

Write s=-i omega. Ten complex symmetric metric amplitudes k_ab(r,theta),
including tr,t-theta,r-theta,r-phi,theta-phi: all survive. Define
k=g^ab k_ab, bar{k}_ab=k_ab-g_ab k/2, C_b=nabla^a bar{k}_ab.
Gauge: background-covariant Lorenz, C_b=0. Exact metric operator:

    V^a_bc = 1/2 g^ad (nabla_b k_dc+nabla_c k_db-nabla_d k_bc)
    delta R_ab = nabla_c V^c_ab-nabla_b V^c_ac
    delta R = g^ab delta R_ab-k^ab R_ab
    delta G_ab = delta R_ab-k_ab R/2-g_ab delta R/2
    Q_ab = delta G_ab-8 pi delta T_ab
    M_ab = Q_ab-[nabla_(a C_b)-g_ab nabla^c C_c/2] = 0   (all a<=b)
    C_b = 0                                                (all b)

These finite covariant formulas specify every coefficient of the ten rows;
nabla_t on amplitudes includes s and connection terms; partial_phi=0.
Do not replace nabla_phi by zero on tensors. Background connection and curvature
come from the four potentials. Lorenz/Hilbert is also used for full rotating
stellar time evolution by [Krueger & Kokkotas (2020)](https://arxiv.org/abs/2008.04127),
Eq.10; this record derives its frequency-domain symbol rather than importing
their time-domain boundary prescription (which excludes m=0).

Seven fluid amplitudes on the material interior: xi^A, v^A (coordinate velocity),
delta Omega, delta n, delta h. In vacuum retain the ten metric fields and
Lorenz equations with delta T=0; fluid unknowns are defined only in the star.
No azimuthal displacement is an operator unknown.
Let Huu=k_ab u^a u^b and define (algebraically, without solving a fluid row)

    delta U/U = Huu/2+U u_phi delta Omega
    delta u^a = (delta U, U v^r, U v^theta, Omega delta U+U delta Omega)
    delta u_a = g_ab delta u^b+k_ab u^b
    delta e=h delta n, delta p=n delta h
    delta T_ab=(delta e+delta p)u_a u_b
                +(e+p)(delta u_a u_b+u_a delta u_b)+delta p g_ab+p k_ab
    q_a=h u_a, j=q_phi, E=h/U
    delta q_a=delta h u_a+h delta u_a, delta j=delta q_phi
    delta E=delta h/U-E delta U/U
    beta=n U sqrt(-g)
    delta beta=U sqrt(-g) delta n+beta(delta U/U+k/2)

Complete fluid rows:

    v^A-s xi^A=0                                               (2)
    delta beta+partial_A(beta xi^A)=0                           (1)
    delta j+xi^A partial_A j=0                                  (1)
    s delta q_A+partial_A delta E+j partial_A delta Omega
                      +delta j partial_A Omega=0               (2)
    n delta h-p_n delta n=0, p_n=(dp/dn)_equilibrium             (1)

Uniform rotation removes the last term of the meridional rows. A general
barotropic rotation law changes Omega(r,theta), dE+j dOmega=0, and adds that
term; DO NOT impose the equilibrium law on delta Omega. Angular momentum is
advected, not instantaneously reset to an equilibrium rotation prescription.
If a separate adiabatic index is specified, replace p_n by Gamma1 p/n in the
LAGRANGIAN relation `Delta p=(Gamma1 p/n) Delta n`, or equivalently
`n Delta p=Gamma1 p Delta n`; Eulerian form includes xi.grad p and xi.grad n.
Then the cold barotropic canonical Euler reduction must also retain the entropy/
composition force; simply changing delta p=c_s^2 delta e is insufficient.
Equivalently use the primitive row
`delta[(e+p)u^a nabla_a u_b+(delta_b^a+u_b u^a)partial_a p]=0`
with `n Delta p=Gamma1 p Delta n` and `Delta e=h Delta n`; this locates the
independent adiabatic derivative without assuming Eulerian barotropy.

No inversion of omega, Omega, n, p, c_s^2, j, grad j, or g_phiphi is used.
Keep the multiplicative EOS row at the density-zero endpoint; no division by n.
U and h are finite nonzero background factors. Spherical coordinate singularities
at centre/axis are removed by smooth Cartesian tensor components, not evaluated
as inverse r or sin(theta) at their zeros. Surface degeneracy remains a free
boundary problem, not a uniformly elliptic fluid claim.

Provenance/count: all ten Einstein components, three independent canonical
Euler components `u^a(dq)_ab=0`, one baryon equation, normalization and EOS.
The t Euler row is redundant with phi since u^b E_b=0. The phi row is
`U[s delta j+v^A partial_A j]=U s Delta j`; continuity is s times the local
baryon row after v=s xi. Thus retaining the integrated constraints is equivalent
for s!=0 and fixes their otherwise free stationary integration constants.
There are 17 fields, 10 reduced Einstein +4 Lorenz +7 fluid rows, with four
differential identities, NOT 17 unconstrained reduced rows. Enforce C=0 explicitly.

Off shell the checked geometry identity is

    nabla^a delta G_ab-k^ac nabla_c G_ab
      -g^ac(V^d_ca G_db+V^d_cb G_ad)=0.

On an exact Einstein-fluid background,
`nabla^a Q_ab=-8 pi[n delta E_b+h u_b delta B]`,
delta E_b=delta[u^a(dq)_ab], delta B=delta[nabla_a(n u^a)].
The matter product-rule identity is `nabla^a T_ab=n E_b+h u_b B`.
Consequently M=0 plus the retained fluid rows gives
`(Box C_b+R_b^a C_a)/2=0`; this subsidiary equation does NOT set C to zero at
its vector resonances. Residual Lorenz gauge has four fields z^a satisfying
`Box z_b+R_b^a z_a=0`, k_ab -> k_ab+2 nabla_(a z_b), with the corresponding
fluid Lie change. Fix or quotient it, including at residual-gauge resonances.

For a real nonzero meridional covector (k_r,k_theta),
`P=(k_r^2+k_theta^2/r^2)/C>0`, independent of g^phiphi and any ergosurface.
Metric reduced symbol is `-P bar{k}/2`, determinant `-P^10/1024` on symmetric
components. Four Lorenz rows have rank 4: radial minor `k_r^4/(2 C^4)`.
The subsidiary/gauge vector has the same elliptic scalar principal symbol.
This supplies metric/constraint elliptic closure; only one gauge tried.
It does not certify a global Fredholm coupled fluid problem or invertibility at
an eigenfrequency. SF98's noninjective radial symbol is absent because no six-field
algebraic gauge restriction is made. The old rotating rcond=9.798115308684795e-18
(`records/neutral/six_field_continuation2_rotation.md:79`) is not a measurement of
this operator; no conditioning claim follows from ellipticity.

Falsifiers checked: nonzero Bianchi defect, a zero radial metric determinant,
or loss of the four Lorenz ranks; all absent exactly. Independent read-only
audit agrees on normalization/Euler and requires the explicit C=0 rows and
residual gauge quotient; these cautions are incorporated above.

Commands (each `/usr/bin/time -l`, Formosa watchdog -m 6, this proof script):
`... wolfram/egal_m0_general_omega.wl stage`, `bianchi`, `symbol`, `fluid`.
Stage: connection symmetry 64 zeros, 17137-byte cache, exit 0, PID 31510,
2.03 s wall, 0.94 s CPU, 188792832 B maximum RSS.
Bianchi: `BIANCHI_1=0` through `BIANCHI_4=0`, exit 0, PID 31659,
2.02 s wall, 0.08 s CPU, 93847552 B maximum RSS.
Symbol: three exact zeros, determinant and rank minor above, exit 0, PID 32570,
2.02 s wall, 0.08 s CPU, 93978624 B maximum RSS.
Fluid: five exact zeros (normalization, energy variation, two meridional rows,
four-component cold matter decomposition); dragging-sign mutation REJECTED.
Mutation counterterm is `2 n s U B [w U delta h+h w delta U+h U delta w]`,
not identically zero. It flips ONLY the -h U B w contribution to the angular
transport row; the same background/stress/other Euler rows are kept fixed.
This is the requested generic-rotation Euler/Bianchi discriminator, run once.
Fluid: exit 0, PID 32995, 2.03 s wall, 0.07 s CPU, 93831168 B maximum RSS.
All successful and failed section runs so far report 0 swaps.

Second harness diagnosis: Bianchi selector exit 2, `ricciVariation count=0`.
Candidates: missing source assignment versus evaluated pattern. Source has both
cached and derived assignments at :32--40; only the latter contains the held
connectionVariation symbol. Loading the cache evaluated the selector's bare
symbol. HoldPattern fixes the selector; equations unchanged. Failed PID 31558,
2.03 s wall, 0.07 s CPU, 93863936 B RSS; corrected identity above passed once.
The watchdog's 2 s polling reports 0 MiB for these short kernels; time(1)'s RSS
is recorded instead, not interpreted as a zero-memory kernel.

Exact step-1 commands (each exit 0 on the successful run recorded above):

    /usr/bin/time -l /Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 6 wolfram/egal_m0_general_omega.wl stage
    /usr/bin/time -l /Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 6 wolfram/egal_m0_general_omega.wl bianchi
    /usr/bin/time -l /Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 6 wolfram/egal_m0_general_omega.wl symbol
    /usr/bin/time -l /Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 6 wolfram/egal_m0_general_omega.wl fluid

Continuations: [spherical and stationary limits](m0_general_omega_limits.md),
[characteristics and boundaries](m0_general_omega_boundary.md),
[outgoing asymptotics and exterior limitation](m0_general_omega_exterior.md),
[Fortran reuse, function inventory and resources](m0_general_omega_survey.md).
