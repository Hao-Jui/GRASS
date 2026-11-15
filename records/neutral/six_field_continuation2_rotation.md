# Continuation 2: rotating integration, 2026-11-15

Plan before rotating edits: retain candidate B after its static G2 pass; derive
its rotating symbol and Bianchi chart, verify field-specific angular matrices,
extend the existing band assembly and projection through optional six-field
arguments, add the accepted panel selector, then measure one 201x12 solve.
No second band, Ricci, Euler, differentiation or projection implementation.
Existing callers: solve_stationary_metric in solve_stationary_f_mode and
solve_static_tide; project_stationary_trials only solve_stationary_f_mode;
prepare_stationary_grid the two solvers; field_jets all in this module.

G3: `ctest --test-dir build -R 'neutral|physical_f_mode|static_tide'
--output-on-failure`, one thread, c2_g3.log: 14/14 PASS,39.63s wall,
39.03s CPU,848281600B RSS, no swap growth. Mode md5 restored exactly:
1aa93a23cb912ee25b15b9dc7aa37c8a. C1 fix remains field loop outside a,b
in stationary_response; no numerical coefficient/reference/tolerance edit.

Rotating B rows(tt,rtheta,thetaphi,tr,ttheta,rphi), fields(h,p,k,L,M,a).
verify_six_field_constraint_symbol.wls delegates to existing W4 construction:
SIX_FIELD_CONSTRAINT_SYMBOL=PASS (c2_rotating_symbol.log); second-order
symbol determinant is zero, mixed-order equations rather than six elliptic
equations. h has elliptic self part, p mixed radial-angular, k angular first,
L angular second, M radial second, a angular second; all remain coupled.
verify_six_field_constraint_bianchi.wls delegates to existing W6 divergence:
SIX_FIELD_BIANCHI=PASS (c2_rotating_bianchi.log), unused tphi,rr,thth,phph.
Propagation is differential and conditional on matter conservation/boundary
compatibility, not algebraic uniqueness or zero residual for arbitrary trial U.
The chart excludes ergosurfaces and the axis; no claim beyond that domain.
Both scripts registered600s,estimate<1GiB,6GiB watchdog; measured<0.3GiB,
no swap growth. Shared scripts retain their default row selections.

Proposed collocation: six equations at each interior radial/Gauss node;
zero centre/infinity values, axis/equator through W5 angular factors.
Fields h,p,k,L use even sin^m; a even sin^(m+2); M odd cos(theta)sin^(m+2).
No extra outer k unknown/rr row in B. n=6(ns-2)nmu; actual seven-point
neutral radial reach5 gives half-band B=36nmu-1. The original backward k_r
fallback in rr has no target in this constraint set; do not invent a fallback.
Conditioning of the coupled rotating band remains to be measured.

Independent audit (design_refutation): simultaneous L=M=0 at finite r_last
removes both leading vacuum vector branches. Verified exact boundary trace
determinant -(2m+3)/[(m+1)(m+2)] in
verify_six_field_vector_boundary_trace.wls (registered600s,<0.3GiB).
The current last node r_last~1e9*r_e approximates compactified infinity;
zero there is an approximation, not exact finite-radius decaying data.
W5 establishes necessary asymptotics, not a global rotating uniqueness theorem.
This limitation must accompany any result from this discretisation.

Pre-run estimates (15 trials, include extra six-field jets; GiB):
|grid|unknowns|half-band|LU factors|total|
|---|---:|---:|---:|---:|
|201x12|14328|431|.138|.263|
|401x20|47880|719|.770|1.393|
|801x40|191760|1439|6.169|10.719: refused; not launched|
First201x12 neutral job estimated<.5GiB. Cubic band work scaling is
n*B^2; relative201x12 costs1,9.3,149.2. Measured time replaces baseline.
verify_six_field_angular_matrices.wls: SIX_FIELD_ODD_ANGULAR_MATRICES=PASS,
c2_angular_matrices.log. Angular weights reuse prepare_stationary_grid's
existing weighted barycentric construction, with product rule for odd M.
No new production callable; solve_stationary_metric, project_stationary_trials,
prepare_stationary_grid are extended in place. Physical mode optionally stores
all six fields; the two-field output format is unchanged. Panel selector is
the exact accepted neutral_metric_model line, driver namelist and neutral
configuration echo include it. After these extensions the relativistic
fixture remains md5 1aa93a23cb912ee25b15b9dc7aa37c8a
(c2_rotation_identity.log,5.6s,~.75GiB). This is an identity check, not a
second counted G3 suite. Build14.24s wall/28.69s CPU,<.5GiB,no swap.

## Rotating conditioning stop

Command (first class, /usr/bin/time -l through existing resource guard):
`env OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
bash records/neutral/static_tide_evidence/run_guard.sh
records/neutral/six_field_evidence/c2_rotating_first.log
build/tests/physical_f_mode_driver
records/neutral/six_field_evidence/c2_rotating_first.nml`.
N1,epsilon_bar=.3,m3,axis ratio .8,201x12,j4,k2,one thread.
`neutral metric unknowns=14328, half-band=431, estimated GiB=.253271`;
`neutral metric rcond=9.798115308684795e-18`;
`PHYSICAL_STATUS 4 Singular fixed-background metric operator`.
1.31s wall,1.22s CPU,277151744B max RSS,swap3501.50MiB unchanged.
This is a factor/condition test, NOT a successful six-field solve time or T3.
No back-substitution, mode, acceptance residuals, unused-component RMS,
critical TW/Omega, or G4 comparison exists for this failed rotating operator.
The required reciprocal condition bar1e-12 is missed by~1.02e5.

Registered conditioning stop applies. The sole accepted fallback changes k_r
in rr, absent from B; no second condition estimate can be supplied for that
undefined operation. This limitation was recorded before the B trials, not
chosen after observing the result. No substituted fallback, third equation
set, scaling/tolerance/grid change, repeated solve, or m4/5 job was attempted.
The queued Continuation3 paper-P comparison is not executed within this
Continuation2 report (two candidates exhausted). Paper theta-theta remains
UNTESTED; tested failures are original phiphi and candidate A angular trace.

Failure hypotheses: (1) incomplete coupled boundary closure/finite-endpoint
Dirichlet approximation; (2) coupled constraint/gauge near-null directions;
(3) six-field assembly integration error. No discriminating measurement
establishes one as the cause. Full W2 local response and Euler-gradient tests
pass, but cannot exclude assembly/boundary errors. Falsifier of the stopping
verdict would be this same scaled band's rcond>=1e-12; checked, false.
There is no evidence for failure of the continuum six-field equations.

Proposed next formulation, NOT authorised/tried: retain independent outer h,M
data; make outer p,k,L,a unknowns constrained by their B rows. First establish
the full mixed-order centre/infinity solution count, including angular
kernels and residual gauge modes; W5's finite leading sectors are insufficient.
Independent audit identifies this as a candidate, not a proved cure.
Do not rerun the rejected all-Dirichlet band without a changed mathematical
boundary formulation and dispatcher ruling. Existing rr fallback has zero
applicable rows, so its payoff is zero for B.

Failed integration archived c2_rotating_rejected.diff (apply to ed7b44f).
Prototype production files and CI selector restored to ed7b44f, retaining the
passing static B and C1 fix. The driver NML is evidence for the archived patch,
not runnable against the retained unselected two-field neutral path.
Retained tests extend existing sample_fields/sample_velocity to check full
Euler velocity gradients by centred differences m2..5 on a curved background;
181 assertions pass (c2_full_gradient.log), including G1 unchanged at
1.5750062092206045e-14. No new Fortran callable or duplicate solver body.
Wolfram ordinary jets and areal pullback helpers were MOVED from W5/W7 into
shared includes, not copied; count script reuses both and the staged W2/W6
operators. Search `rg -n 'jets\[|fieldRules\[|radialDerivative\[|jet\[' wolfram`
finds the former W5/W7 owners and their shared replacements. New masterQ
coefficient in the count proof is matched exactly to the full W2->RW operator,
not a second solver implementation (STATIC_ALL_L_RW_MASTER=PASS).

## Final continuation gates

|gate|status/evidence|
|---|---|
|GW|PASS W1-W7; new static count, rotating B symbol/Bianchi, angular identities PASS|
|G1|PASS max1.5750062092206045e-14; full-gradient extensions181/181|
|G2|PASS B k2=.07385193326094283,relative-.000525197128; A FAIL-.001970958925|
|G3|PASS14/14 and md5 1aa93a23cb912ee25b15b9dc7aa37c8a|
|conditioning|STOP rotating B rcond9.798115308684795e-18; rr fallback inapplicable|
|G4/T3|NOT RUN; no rotating six-field critical point|
|G5|NOT RUN; conditioning stop precedes full-suite gate|

Paper disagreements: established Eq91 two omega terms; Sec5 rtheta versus
Sec6/AppendixA6 rphi; Eq24 Euler1/2 coefficient; independent Cartesian M/a
axis powers differ from the scalar sin^m ansatz. Candidate B uses rtheta and
thetaphi as scalar constraints, unlike the paper's theta-theta p/rr k pairing.
P21 calls rr and theta-theta elliptic; W4 gives tt and theta-theta self elliptic
parts, while rr is parabolic/mixed. This printed naming error is distinct
from the still-untested paper-P boundary/discretisation comparison.

Unverified: full rotating mixed-order solution count, sufficient boundary
closure, G4, G5, paper-P comparison, C-infinity/global failed-set uniqueness.
No claim that static passing constraints establish rotating invertibility.

Cleanup: stale prototype build15204KiB,library1028KiB,generated EOS2052KiB,
Res240KiB,C1 before-mode3404KiB,other raw equilibrium outputs428KiB removed
(21.83MiB total allocated). Retained known-good neutral mode files and ignored
Wolfram stage1.73MiB. Rebuild with build_release.sh, then static
`build/tests/test_static_tide six-field`; G3 command above. Local ignored
src/para_panel.f90 untouched,md5 328c152b891408b72dde688b5b092c63.
`pgrep -fl 'WolframKernel|test_|physical_f_mode'` returned no process.
No branch,push,second worktree,network/install or other-tree edit.
Final evidence118files/1349548B,none>1MB; base-span blob scan
`git rev-list --objects dd3bb06..HEAD | cut -d' ' -f1 |
git cat-file --batch-check | awk '$2=="blob" && $3>1000000'`: no hits.
Worktree clean,HEAD detached. Diff whitespace check excludes verbatim .log/.diff
evidence; code/docs/scripts pass. Raw logs and applicable patch context retained.
Continuation commits: c22d0c3(C1),15288cf(C2i),81a467a(C2ii),1ac80eb(stage),
b7b38b2(refutation),24333ac(count),968c034(A failure),ed7b44f(B pass),
then the final conditioning-stop record commit (see git log).
