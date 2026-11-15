# Rotating six-field solution count — 2026-11-15
Continuation 2: [analytic-class ruling and remaining work](rotating_count_continuation2.md); the smooth-class gap below is retained but no longer a stop.

## Accepted plan (06:45 UTC; base fbc6be8)

Authority: brief_grass_rotcount_sol_20261115.md, dispatcher reply ACCEPTED
as proposed. First turn was read-only. Four-hour budget ends 10:45 UTC.
Analysis only; no production change landed; never edit src/para_panel.f90.

1. Preserve the obsolete runner, adapt its repository path, rebuild absent
   W2/W4/W6/W7 stages once under ignored wolfram/stage/. Reuse thereafter.
2. R1: ten-row derivative support, Douglis–Nirenberg (DN) weights, principal
   symbols and characteristics for S_B and S_P; at most one justified extra set.
3. R2: rr normal form, signs/domain, static reduction and Eq.85 modification;
   distinguish what it explains from unproved causes of measured failures.
4. R3: residual gauge equations and regular/decaying dimension, fluid-invariant
   subset, static check. Independent agent audits nontrivial derivations.
5. R4: all-angular-sector centre/infinity/axis counts, with full-operator
   refusal checks, then assert the established static reductions.
6. R5: field/boundary closure tables, unknown/row counts. Global kernel
   assessment separate from local counts; mark proved/argued/unverified.
7. GR requires exit0 and PASS for all five scripts plus static reductions.
   Only then one scratch Step N, changing archived patch boundary rows only:
   N1, eps_bar=.3, m3, 201x12, one thread; rcond>=1e-12. If accepted, one
   leading-trial backsubstitution and requested residual/field reports.
   If singular, one near-null diagnostic, no second closure. Restore sources.
8. Commit per step, update HANDOFF newest-first, record commands/PASS/resources;
   evidence <=300 files/5MB, no blob>1MB; no branch/push/other worktree/network.

Each R identity: 600s wall, Formosa/developer/wolfram_run.sh -m 6,
$HistoryLength=0. Estimate <=2GiB symbolic (bounded jet/6x6 matrices, disabled
history; previous stages <=.8GiB), hard cap6GiB; stage costs previously2–65s.
Step N estimate .28GB/1.3s, build <2GiB/~23s with -j2/PID lock. Initial
swap3501.50MiB, no WolframKernel, no fresh Jetsam report found.
Stop immediately on unclosed identity/wall/licence/RSS/swap; no SymPy.

Reuse search: `rg -n -i 'Lie|gauge.*vector|weighted.*symbol|Douglis|Nirenberg|Derivative.*order|indicialSystem|smoothSubspace|symbol = Table' wolfram records -g '!*.log' -g '!*.diff'`.
Nearest bodies: verify_six_field_coupled_symbol.wls:17 (symbol),
verify_six_field_boundary.wls:82/123 (indicialSystem/smoothSubspace),
six_field_ordinary_jets.wl:2/4 (jets/fieldRules), existing W6 divergence and
six_field_static_pullback.wl:2 (coordinate chain). No new named functions
planned; new proofs use top-level algebra and these shared bodies.

Runner path diagnosis: candidates obsolete absolute repo versus missing guard.
`test -f` returns1 for old GRASS-sixfield-20261114 guard,0 for current guard;
responsible path records/neutral/six_field_evidence/run_wolfram.sh:6.
Keep original in rotating_count_evidence/run_wolfram.sh.original; new runner
uses the current repository and the same equations, watchdog, wall and guard.

## R1 — order structure (PASS)

Command: `bash records/neutral/rotating_count_evidence/rebuild_stages.sh`;
STAGE_REBUILD=PASS. Nineteen staged jobs, all exit0/PASS; no re-derivation later.
Static count rebuilt unchanged: STATIC_ALL_L_RW_MASTER=PASS and
SIX_FIELD_STATIC_SOLUTION_COUNT=PASS. This retains its original m2/scalar
scope; it is not yet the requested rotating all-l count.

Command: `bash records/neutral/rotating_count_evidence/run_wolfram.sh records/neutral/rotating_count_evidence/r1_orders.log wolfram/verify_rotating_count_orders.wls`.
Key output: `ROTATING_COUNT_R1=PASS exact derivative orders; optimal DN duals
and all-weight nonellipticity`; exit0,2.02s wall,.87s reported CPU,
peak tree188720KiB,swap3501.50MiB unchanged.

The log contains every radial/angular/total order for ten rows x six fields.
DN convention order(P_ij)<=s_i+t_j. S_B: s=(2,2,2,2,2,2),
t=(0,0,-1,0,0,0), structural assignment maximum11; S_P: s=(2,...,2),
t=(0,...,0), maximum12. Each diagonal matching attains the bound using only
positive-order entries. Both exact weighted determinants are identically0.
These are valid order weights but neither set is DN regular or elliptic.

All-weight proof: every feasible dual has total weight >= assignment maximum.
A nonzero determinant requires a tight matching. At the optimum its value is
the same top homogeneous part of the formal determinant for every dual; above
the optimum no tight matching exists. Thus changing weights cannot rescue
either raw set. Euler elimination changes only value terms and cannot alter
these positive-order certificates. Independent read-only derivation audit
agreed. Falsifiers checked: violated weight bound, larger structural matching,
nonzero weighted determinant; none occurred.

Row directions, not a coupled well-posedness theorem: rr first radial in k
with angular second derivative; tr/rphi second angular in Lhat/ahat;
ttheta second radial in Mhat. S_B rtheta is a mixed constraint; theta-phi
first angular in k, coupled to mixed ahat derivatives. Sign of rr in R2.
The DN symbols have every covector characteristic; no independent scalar
evolution interpretation is proved. No third set selected.

Scope correction to inherited shorthand: W4's alternative scalar determinant
has a y^2 factor (verify_six_field_coupled_symbol.wls:53), hence vanishes at
y=0,x!=0. Its absence of oblique real rays is not standard ellipticity on
all nonzero real covectors. No equation or measured result has changed.

## R2 — rr normal form (coefficient identities PASS; coupled claim unproved)

Command: `bash records/neutral/rotating_count_evidence/run_wolfram.sh records/neutral/rotating_count_evidence/r2_rr.log wolfram/verify_rotating_count_rr.wls`.
Output `ROTATING_COUNT_R2=PASS exact rr normal form; static outward diffusion;
Eq85 leaves k self coefficients unchanged`, plus SIX_FIELD_EQ85_CHAIN=PASS;
exit0,4.05s wall,2.33s reported CPU,peak tree215424KiB,swap unchanged.

Writing A=exp(2nu),B=exp(2psi),C=exp(2alpha), the exact Ricci coefficients are
b=nu_r+psi_r+alpha_r+1/r for k_r, -1/r^2 for k_thetatheta,
-(nu_theta+psi_theta+alpha_theta)/r^2 for k_theta, and
C*(1/B-omega^2/A) for m^2*k. Matter elimination adds no derivative of k and
no m^2*k term (Euler RHS and Huu have no k; its stress contribution is
zeroth-order and independent of m). Where b!=0, k_r has diffusion coefficient
D=1/(r^2*b) and m^2 coefficient -C*g^phiphi/b. Thus scalar forward diffusion
is outward for b>0, inward for b<0; b=0 prevents radial normal form.
The general rotating sign is conditional on these actual background
coefficients; neither timelike fluid nor this algebra proves a global b>0.
No universal coupled well-posed direction is proved.

Static TOV pullback gives b=(2-3M/R+4piR^2p)/(r*sqrt(F)),F=1-2M/R.
For R>2M,M>=0,p>=0 this is positive; D=sqrt(F)/
[r*(2-3M/R+4piR^2p)]. Outward is scalar forward diffusion and inward is
backward diffusion. The flat k-only row gives 2q+lambda=0 for every l,
lambda=l(l+1). This isolated-row branch is singular at centre and decays at
infinity; it is not claimed to solve the other five rows.

Eq85 changes only forcing by second derivatives of h,p. Its exact physical-r
rewrite is -h_rr+2 J_s(h_r+p_r),J_s=-2(1-s)/r_e, replacing h_rr+2p_rr.
It leaves b,D and the m^2*k coefficient unchanged; it is an approximation.
Falsifiers checked: coefficient differences, TOV sign, flat indicial equation,
compactified chain. All exact0/true.

The normal form does NOT explain any of the three measured complete-system
failures (collocated rr accuracy, marched P conditioning, worsening Eq85
accuracy). Static backward scalar diffusion during outward marching is
excluded as an explanation; coupled closure, forcing and discretisation remain
unproved candidates. Collocation is not intrinsically forbidden for a forward
parabolic self-row with admissible initial/angular data; independently fixing
its terminal value generally overdetermines that row. This is not a certificate
of admissibility for either coupled set. No extra measurement is justified.

|job group|wall s|reported CPU s|max tree KiB|swap MiB|
|---|---:|---:|---:|---:|
|19 shared stages|115.39 total;70.89 max|8.30 total|1329024|3501.50 unchanged|
|R1|2.02|.87|188720|3501.50 unchanged|
|R2|4.05|2.33|215424|3501.50 unchanged|

Stage maximum exceeds the prior .8GiB measurement, within the registered
2GiB estimate and6GiB cap. CPU values are those reported by /usr/bin/time;
the process-tree RSS guard includes the spawned kernel. No kernels remained.

## R3 — residual gauge (partial identities PASS; STOP, exit3)

Command: `bash records/neutral/rotating_count_evidence/run_wolfram.sh records/neutral/rotating_count_evidence/r3_gauge.log wolfram/verify_rotating_count_gauge.wls`.
Gives R3_GAUGE_EQUATIONS=PASS,R3_REDUCED_GAUGE=PASS,
R3_CENTRE_DEGENERACY=PASS,R3_STATIC_COMPLETENESS=PASS,R3_FLUID=PASS;
then `ROTATING_COUNT_R3=STOP global C-infinity regular/decaying gauge
dimension unproved` and exit3. Wall6.10s,reported CPU.14s,
peak tree394544KiB,swap3501.50MiB unchanged. Not a wall/licence/resource stop.
No algebraic assertion failed; the requested global dimension was not proved.

For eta=exp(imphi)*(T,R,Theta,P), set Z=P-omega*T,
D=psi-alpha-log(r), A=exp(2nu),B=exp(2psi),C=exp(2alpha).
The exact four gauge-preservation equations are:

1. R_theta+r^2*Theta_r=0.
2. Z_theta+omega_theta*T+im*r^2*C/B*Theta=0.
3. A*T=omega*B*Z+i*B*(R*omega_r+Theta*omega_theta)/m.
4. im*Z=Theta_theta-D_r*R-D_theta*Theta.

These use the plus-Lie convention; script:11–31 checks the full tensor.
Eliminating T,Z and R_theta yields the exact equation in script:36–47 and
the log. Its Theta_r coefficient is r^2*D_r, script:39–43.
At a smooth isotropic centre D=log(sin(theta))+r^2*d2(theta)+O(r^4), so the
coefficient is 2*d2(theta)*r^3+O(r^5); it vanishes identically in the static
spherical limit. This is not regular-singular Frobenius radial evolution.

The model exp(-c/r^2),c>0, solves r^3*f_r=2c*f and has every Taylor
coefficient zero at centre (derivatives0..6 and differential equation checked;
general derivative is polynomial in1/r times the same exponential).
It discriminates a Taylor-only uniqueness argument, NOT an exhibited gauge
on an Einstein-fluid background. Neither existence nor absence of such smooth
sectors in the full gauge system has been established. Independent read-only
audit derived the same four equations and identified the same gap.

Static check, all integer m>=2: omega=0,D=log sin(theta). Then T=0,
imP=Theta_theta-cot(theta)*Theta. X=Theta/sin(theta) satisfies
(sin(theta)*X_theta)_theta-m^2*X/sin(theta)=0. Smooth-axis roots for Theta
are1+/-m, selecting1+m; the axis flux vanishes. The positive angular energy
forces X=0 (apply separately to real/imaginary parts), then P=0 and
R_theta=0; smooth m>=2 axis regularity removes R. Kernel dimension0 at
every radius, with no angular cutoff. The script asserts the exact angular
and energy identities; it does not assert a rotating analogue.

Fluid check, on-shell uniformly rotating barotrope with e+p>0:
deltaU_gauge=-im*Omega*u^t*(u_a*eta^a),script:80–95. Thus at Omega!=0 the
U=0 gauge subset requires u.eta=0; unchanged fluid is sufficient but not
necessary. A gauge with changing fluid can still be a metric null vector if
it preserves U and the Euler elimination is unique. Conversely unchanged
delta u^a forces eta=0 throughout rotating fluid interior. Vacuum extension
is a separate global question; do NOT impose the fluid U formula as an extra
vacuum equation. Complete gauge space and U-preserving subset both unproved.

Falsifiers checked: the full Lie/gauge differences, elimination coefficient,
static angular energy, velocity Lie and U transformation; all exact0.
Falsifier of rotating dimension0 would be a nonzero smooth decaying solution
of the full gauge equations (including U constraint where appropriate);
neither such solution nor a theorem excluding it was obtained.

## Stop (c): GR incomplete; no Step N

The missing identity is global smooth uniqueness/dimension for the degenerate
rotating gauge boundary problem, including the U-preserving fluid subset and
matching to vacuum. A sign/coercivity or unique-continuation argument is
needed. No extra gauge-fixing condition is justified without identifying an
actual residual family. This is a proof gap, not a mathematical assertion of
nonuniqueness and not an attribution of the measured matrix singularity.

R1 coefficient/DN identities proved. R2 coefficient/static-direction identities
proved, rotating direction conditional; no coupled well-posedness theorem.
R3 partial identities above proved; global dimension unverified. R4/R5 not
executed after the registered stop. Existing m2 static scalar count reproduced
unchanged during staging; requested rotating all-l counts remain unverified.
Global homogeneous METRIC kernel remains unverified independently of local
counts and of the gauge kernel. No set recommended; neither set declared
inadmissible solely because its raw DN determinant vanishes.

|candidate|centre data|outer data|axis data|equator|square/trivial kernel|
|---|---|---|---|---|---|
|S_B|not certified|not certified|full closure not certified|W1 parity known|unverified|
|S_P|not certified|not certified|full closure not certified|W1 parity known|unverified|

No R5 per-field closure table can be certified. W1 parity alone: h,p,k,Lhat,
ahat even; Mhat odd. These facts do not settle row replacement counts.
Step N command NOT executed; no new rcond,band residual,ten-component RMS,
field differences or near-null diagnostic. Historical9.8e-18 not remeasured.
No build, production patch, selector, two-field change, panel edit or numeric run.

Reopening condition: prove the named smooth global gauge statement or supply
a full-background counterexample, then finish R4/R5 before GR/Step N.
Extra finite Taylor/angular cutoffs have zero payoff for excluding flat
smooth sectors: every Taylor coefficient of such a sector is zero. A1.3s
condition test now would not settle the continuum gauge question and violates
GR ordering; no repeat/sweep proposed. The 4h allowance is not a reason to
run a diagnostic that changes no admissible decision.

Functions added by this lane: NONE (top-level proof drivers only). Existing
jets/fieldRules,static pullback,Eq85 helper are reused. R3's Lie variation is
mathematically distinct from W2's connection variation; no duplicate Ricci,
Euler, differential-chain, solver or production body. Search and nearest
bodies recorded in the accepted plan. Three new .wls files only; no R4/R5
placeholder scripts pretending to pass GR.

Final checks 07:02UTC: `git diff --exit-code fbc6be8 -- src tests CMakeLists.txt` exits0.
`git rev-list --objects fbc6be8..HEAD | cut -d' ' -f1 | git cat-file --batch-check | awk '$2=="blob" && $3>1000000'`: no hits through ebe66c5.
`git diff --check fbc6be8..HEAD -- '*.wls' '*.sh' '*.md'`: exit0; detached HEAD,clean tree.
`pgrep WolframKernel` and `pgrep -fl 'test_|physical_f_mode'`: both empty.
Evidence25files/43797bytes,max4494bytes; ignored stage1692KiB retained for reuse.
Commits: faabe3b accepted plan,4ac3d93 R1,5b1e6e2 R2,ebe66c5 R3 stop;
this final hygiene note follows separately. No output cleanup or production rollback needed.
