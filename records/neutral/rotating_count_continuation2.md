# Rotating count continuation 2 — analytic class, 2026-11-15

Authority: Continuation2 at the end of brief_grass_rotcount_sol_20261115.md,
read07:04UTC, four-hour budget ends11:04UTC. Inherited5e542ad,clean/detached.
R1/R2 accepted proved. Prior C-infinity gauge gap retained, NOT a stop.
Every count in this continuation is in the **analytic class**; smooth flat
sectors are excluded by owner ruling, not refuted mathematically.

Plan before edits:
1. R3b (600s,<=2GiB estimate,6GiB watchdog): reuse staged exact gauge equations;
   leading coefficient at every possible Taylor order has the static angular
   kernel0 for m>=2. Verify arbitrary-order reduction and infinity matching;
   distinguish local analytic proof from any continuation assumptions.
2. R4 (600s,<=2GiB estimate,6GiB watchdog): reuse W2/W5 flat operators and
   Cartesian smoothness machinery; obtain all-angular analytic local counts
   for S_B and S_P, with static assertions. No angular cutoff alone as proof.
3. R5 (600s,<=2GiB estimate,6GiB watchdog): assess S_B,S_P and the ONE added
   option, weighted least squares of all ten rows. Test injective DN symbol,
   distinguish common kernel from trial-U incompatibility, write boundary
   tables/counts, mark proved/argued/unverified, recommend if justified.
4. GR then one scratch N on the same N1,epsbar.3,m3,201x12 fixture. For six
   rows preserve brief's rcond>=1e-12 bar. For LS use banded normal equations
   (twice original half-band), require sqrt-rcond>=1e-6 (normal rcond>=1e-12),
   then one leading-trial solve/ten residuals. If singular, one near-null
   vector diagnostic then stop. No tuning/second closure/physical mode run.
5. Source restored after evidence patch; no production landing or panel edit.
   Local commits per step, dated HANDOFF, <=250-line chunks, evidence caps.

Resource estimate: symbolic bounded jets/coefficient matrices <=2GiB per job,
first/new classes through /usr/bin/time and6GiB watchdog; reuse stage1692KiB
without geometry re-derivation. Initial swap3501.50MiB,no kernels/solver jobs.
New numeric LS estimate will be written before dispatch; dense prohibited
above4GiB. Build -j2 with PID lock; one BLAS/OpenMP thread. No network/install.

Reuse first: `rg -n 'indicialSystem|smoothSubspace|flatRules|ricciFlat|dgbtrf|dgbcon|dgbmv|dpbtrf|dgbtrs|solve_stationary_metric' wolfram src tests records/neutral/six_field_evidence -g '!*.log'`.
Nearest owners W5:23–28 flat substitution,:82/123 indicial/filter;
R3 exact gauge association wolfram/stage/rotating_count_gauge.wl;
shared jets,static pullback; common band assembly stationary_f_mode_mod:732.
No new production function. Any symbolic or scratch helper added later must
have its mathematical difference/nearest existing body recorded here.
Independent read-only derivation advisors cover gauge/all-order count,
local branch count and LS closure; only parent launches jobs/edits.

## R3b — analytic class

Script `wolfram/verify_rotating_count_gauge_analytic.wls`; command:
`bash records/neutral/rotating_count_evidence/run_wolfram.sh records/neutral/rotating_count_evidence/r3b_gauge_analytic_final.log wolfram/verify_rotating_count_gauge_analytic.wls`.
`R3B_ARBITRARY_ORDER=PASS`; `R3B_ALL_ORDERS=PASS`; `R3B_INFINITY=PASS`;
`ROTATING_COUNT_R3B=PASS`, exit0. Original log retained before the audit
clarified the surface assumption; final script rerun because that claim changed.
First run6.08s wall,0.13s wrapper CPU,266512KiB peak tree,swap3501.50 unchanged.

**Proved, analytic class:** centre gauge germ dimension0, including its U=0
subset, for every m>=2 and all angular/Taylor orders. Arbitrary weighted
degree q gives the static angular operator; its positive energy removes
Theta/Z; axis smoothness removes the radial constant; the algebraic row
removes T. Rotating corrections start two powers higher, so no first
nonzero convergent Taylor coefficient exists. Infinity: same invertible
angular pair excludes every power/Frobenius gauge germ, at every exponent.
This is not a finite angular cutoff. Static zero-gauge check inherited R3.

**Conditional global count, analytic class:** dimension0 if the zero germ
continues uniquely through interior, surface and vacuum. Sufficient:
analyticity across the surface, or convergent one-sided surface Taylor series
with all jets matched. Analyticity only in open interior/exterior regions
and finite matching does NOT suffice. Owner's centre/axis analyticity alone
does not prove global continuation; that assumption and arbitrary decaying
tails remain unverified. This global gap is kept separate from local counts.
Independent derivation audit agreed with the arbitrary-degree induction
and required this stronger transmission qualification.

New functions: none (script-level identities only). Existing exact Lie body
is reused from staged R3; new arbitrary-degree coefficient extraction is
mathematically distinct from R3's smooth flat-sector model.

## R4 — analytic class; partial identities, explicit stop(c)

Script `wolfram/verify_rotating_count_local.wls`; command:
`bash records/neutral/rotating_count_evidence/run_wolfram.sh records/neutral/rotating_count_evidence/r4_local_final.log wolfram/verify_rotating_count_local.wls`.
Wall600s bound,estimate2GiB,cap6GiB. Final8.10s wall,6.51s wrapper CPU,
267680KiB peak tree,swap3501.50 unchanged. Exit3 is intentional, not a timeout:
`ROTATING_COUNT_R4=STOP analytic class rotating convergent branch counts unproved`.
All preceding local identity PASS lines are retained, never promoted to GR.

Reuse: parameterised W5's existing flat-substitution body with a six-line,
namespaced optional export hook at verify_six_field_boundary.wls:32.
No geometric/curvature intermediate was re-derived. Ordinary W5 path is
unchanged; hook path exercised. Shared jets and W6 full divergence reused.
New functions: none; script-level arbitrary-angular identities differ from
W5's finite indicial sectors and from the static h/p/k-only operator.

Harness failure and diagnosis: candidates were a wrong vector ansatz versus
an unreduced third harmonic derivative. Original line67 applied only the
second-derivative rule; failed tr retained Y''' while ttheta vanished at
the roots. Adding the differentiated harmonic rule (existing static-count
route) made every row vanish, identifying the cause at
rotating_count_evidence/r4_local_harmonic.original:67. Original retained;
failed log r4_local_bianchi.log and corrected log r4_local_bianchi_fixed.log.
Equations, inputs and bars unchanged; one correction, no speculative retry.

**Proved identities, analytic class leading operator, all angular degrees:**
`R4_B_ALL_ANGULAR=PASS`: flat solved B rows leave diagonal Ricci(A,B,C).
W6 gives C=A+B, (sin(theta)*A)'=0, q*B=0. Analytic-axis regularity removes A;
q!=0 removes B,C. The q=0 spatial integration sector is excluded by analytic
centre regularity m>=2 and by metric decay, but is relevant to range/forcing.
`R4_SCALAR_BRANCH=PASS`: explicit (h,p,k,a)=(Y,-Y,-Y,0), powers l,-l-1,
every l=m,m+2,... . `R4_VECTOR_BRANCH=PASS`: explicit Lhat=r^q*sin*Y'/(im),
Mhat=-q*r^(q+1)*sin^2*Y/(im), q=j,-j-1, every j=m+1,m+3,... .
Each family supplies one regular and one decaying flat leading branch in
the analytic class; this is NOT a count of full rotating analytic solutions.
`R4_STATIC_REDUCTION=PASS`: new general-m scalar B determinant and inherited
static matrix both give q*(lambda-q-q^2). Existing analytic-class static
regular scalar count1 per l is preserved, not re-measured numerically.

`R4_P_RESIDUAL_INDICIAL=PASS`: exact W6 residual reduction for P gives
J''+3*cot(theta)*J'-[q(q+1)+2+(m^2-1)csc^2(theta)]J=0.
The Gegenbauer interpretation J=sin^(m-1)*C_n^(m+1/2)(cos(theta)), odd n>=1,
j=m+n, yields q=-1/2 +/- i*sqrt(j(j+1)-1/4). Both residual branches decay;
neither is centre-analytic. The exact differential reduction is proved;
spectral completeness and a metric lift are argued, NOT certified here.
Thus no claim that P has only the physical exterior branches.

**Argued flat classification:** tt fixes a harmonic scalar; after subtracting
its explicit spatial particular solution, vanishing three-dimensional Ricci
is pure spatial gauge, removed by static gauge completeness. For the vector,
curlcurl(v)=0 implies curl(v)=grad(psi), harmonic psi; v_phi=0 removes the
gradient ambiguity at m!=0. This explains the physical flat leading counts;
it is separate from rotating matter compatibility and analytic convergence.

**The remaining gap is analytic existence, not the ruled-out smooth-flat
question.** Leading homogeneous kernels alone neither solve every higher
recurrence compatibility nor prove convergence. R3's actual radial term is
2*r^3*(beta2-alpha2)*Theta_r+... . `R4_CONVERGENCE_DISCRIMINATOR=PASS` checks
r^3*f_r=a*f+r^m: unique formal coefficients
c_n=-2^n*Pochhammer(m/2,n)/a^(n+1), ratio c_(n+1)/c_n=(m+2n)/a, hence radius0
for a!=0,m>0. This model is NOT a physical counterexample; it refutes the
proposed inference from formal rank to convergent analytic branches.
No majorant estimate or physical structural cancellation was established.
Independent analytic-count advisor identified the same irregular-term gap.
Its finite polynomial source-dimension arguments were NOT substituted for
an all-order convergent proof. Analytic-class rotating branch dimensions,
free constants and admissible boundary-row counts remain unverified.
Stop(c): GR incomplete; no Step N, build, numerical test or scratch source edit.

## R5 — independent ten-row symbol result; closure unfinished

Script `wolfram/verify_rotating_count_ten_symbol.wls`; final command:
`bash records/neutral/rotating_count_evidence/run_wolfram.sh records/neutral/rotating_count_evidence/r5_ten_symbol_final.log wolfram/verify_rotating_count_ten_symbol.wls`.
This independent R1 extension was run before the R4 stop; no new symbolic
run after stop. `R5_TEN_ALL_WEIGHTS=PASS`, `ROTATING_COUNT_TEN_SYMBOL=PASS`,exit0.
Estimate2GiB,cap6GiB;2.03s wall,0.97s wrapper CPU,188560KiB peak tree on
the preceding radial-minor run; final resource line retained in final log.

**Proved:** for EVERY one of210 six-row minors, maximum radial assignment
degree Dr is strictly below maximum total assignment degree D. Each D is
attained by an all-positive genuine-derivative matching, avoiding fictitious
value/absent entries. For any admissible rectangular DN weights, the minor's
weight sum W_I>=D>Dr. A nonzero pure-radial principal determinant monomial
would require W_I<=Dr. Contradiction. Hence all maximal principal minors
vanish at (xi_r!=0,xi_theta=0), for every DN assignment: generic rotating
ten-row operator is NOT injectively/overdetermined DN elliptic. This also
extends R1 to every six-row subset; inherited R1 alone covered B/P only.
Independent audit checked shifts, absent entries and rectangular minors.
Scope: original rows/fields, generic rotating support; differential row
transformations and operators whose entire background specialization deletes
support require their own analysis. Pointwise zeros cannot restore rank.

Displayed admissible weights t=(1,1,0,0,0,1),
s=(1,2,2,1,2,1,1,2,1,1); script stores the complete10x6 symbol.
Flat r=1,theta=pi/2 Gram determinant has m^2*y^6*(x^2+y^2)^5 times the
printed positive polynomial/64; ranks4 radial,6 angular. Universal result
is rank<6, NOT rank4. Nonellipticity alone proves neither a global kernel
nor impossibility of a mixed/parabolic boundary formulation.

**Algebraic fact, global kernel assessed separately:** on a FIXED admissible
boundary domain and positive weights, <h,A*WAh>=||W^(1/2)Ah||^2 gives
ker(A*WA)=ker(A), the common ten-row kernel. R3b excludes analytic gauge
germs only; global gauge continuation and genuine homogeneous solutions
remain unverified. No rotating nonresonance/coercivity theorem supplied.
For inconsistent trial U, normal equations impose A*W(Ah-f)=0: a
weight-dependent best residual, not ten exact Einstein equations and not
matter continuity. Row equilibration becomes part of this objective.

No closure recommended; B/P and all-ten LS remain uncertified. The table
below is necessary/argued regularity in the analytic class, NOT an admissible
discrete closure or a square/unique claim. Boundary row retention unresolved.

|Field|Centre|Outer edge|Axis built in|Equator built in|
|---|---|---|---|---|
|h|O(r^m),value0|decay; rows undecided|sin^m|even|
|p|O(r^m),value0|decay; rows undecided|sin^m|even|
|k|O(r^m),value0; k-p=O(r^(m+2))|decay; rows undecided|sin^m|even|
|Lhat|O(r^(m+1)),value0|decay; rows undecided|sin^m|even|
|Mhat|O(r^(m+2)),value0|decay; rows undecided|sin^(m+2)|odd|
|ahat|O(r^(m+1)),value0|decay; rows undecided|sin^(m+2)|even|

Cartesian divisibility motivates the general-degree factors; independent
advisor supplied the polynomial proof, not a certified rotating recurrence.
At finite outer radius, decay is not equivalent to six zero field values.
No per-field independent data count follows from the table.

Only hypothetical archived-index arithmetic:6*199*12=14328 unknowns,
10*199*12=23880 residual rows, normal matrix14328 square algebraically.
That old endpoint map is NOT endorsed as an R5 domain. For N's prospective
banded LS, halfband862 gives G+LU494258688bytes=.460GiB; estimated total
.52GiB, while dense A+right singular vectors4.078GiB already exceeds4GiB.
Read-only assembly audit reused stationary_f_mode_mod:783–874 and field_jets;
no new solver/function/build. sqrt(rcond1(G)) would be a condition proxy,
not exactly sigma_min/sigma_max. N was NOT run, so no condition/singular
values/residuals/field differences or near-null vector exist for this lane.

Reopening condition/payoff: a proved all-order recurrence compatibility and
convergence/structural-cancellation bound would turn the necessary leading
families into analytic-class counts and permit an R5 domain. Global gauge
transmission and genuine-kernel assumptions must remain explicit. Only then
would one N test change the recommendation; running N now would test an
unregistered closure, so its measured cost has zero payoff for the GR gap.
No threshold search, second closure or tuning proposed. New functions:none.

## Final resource/verification record

|Final job|Wall s|Reported CPU s|Peak tree KiB|Exit|
|---|---:|---:|---:|---:|
|R3b analytic gauge|6.09|0.14|267232|0|
|R4 local identities/convergence refusal|8.10|6.51|267680|3 intentional STOP|
|R5 ten-row symbol|2.02|0.08|198320|0|

Reported CPU is /usr/bin/time's process accounting; attached kernel CPU
may not be included. Every job6GiB/600s guarded,swap3501.50MiB unchanged.
No licence block, RSS stop, wall timeout or numerical job. Earlier exploratory
logs retained because they show the single caused harness failure/diagnosis.
All functions added:none; W5 parameterisation is the existing-owner reuse.
Commits:6df7e25 plan,d5e6856 R3b,8d81af1 R4 partial,0f21fb4 ten-row proof.
HANDOFF updated newest-first; final hygiene/evidence/blob checks follow.
Final hygiene PASS: production diff/blob scan empty; pgrep kernel/solver empty.
Evidence36files75985bytes,max5412bytes; record chunks250/236 lines; no deletion.
