# Six-field neutral metric — 2026-11-14
Latest result: [Continuation 4](six_field_continuation4.md); earlier gates below are historical.
## Accepted plan (base dd3bb06)

Dispatcher acceptance: ~/.celephais/briefs/brief_grass_sixfield_sol_20261114.md,
"Dispatcher reply to acceptance", 2026-11-14. No edits/runs before acceptance.

1. Derive W1 phases, W3 full Euler forcing, W2 ten Einstein components,
   W4 derivative/pairing classification, W5 boundary conditions, W6 Bianchi
   consistency and W7 two-field/static limits in Wolfram. Each identity file
   has a 600 s wall limit; every invocation uses Formosa's watchdog with -m 6.
   $HistoryLength=0; common heavy intermediates staged once under the ignored
   wolfram/stage/. Independent equation audit before solver changes.
2. GW requires zero exit and explicit PASS for every identity. Licence blockage
   stops the lane. A failed identity is diagnosed, never bypassed.
3. After GW, extend the existing Fortran path. Selector in CI panel only:
   character(len=16) :: neutral_metric_model = 'two_field'
   A CMake parameter-source override will compile against the tracked CI panel
   without creating/editing src/para_panel.f90 (absent on acceptance).
4. W4/W5 determine final pairing/boundary rows. Provisional six interior rows
   per node plus open outer k and an rr row; centred seven-point radial
   derivatives, parity/regularity angular bases. The ONE fallback replaces
   only k_r in rr by backward first-order differencing. Require rcond>=1e-12;
   squareness alone is not a nonsingularity claim.
5. Execute T1/G1, T2/G2, G3, T3/G4, G5 in that order. Existing two-field
   arithmetic, references, tolerance bars, projection, surface constraints,
   eigenproblem, overlap and enrichment acceptance remain unchanged.
6. Record commands/PASS lines/resources/disagreements; update HANDOFF newest
   first; local conventional commits per step, no branch/push/second worktree.

Reuse search (read-only acceptance):
`rg -n '\b(linearized_ricci|stationary_response|prepare_stationary_point|prepare_stationary_grid|solve_stationary_metric|field_jets|project_energy_conservation|find_projected_mode)\b' src tests wolfram`
and operation searches for tensor bases, boundary rows, Euler RHS and derivative
matrices across those directories. New production callables planned: NONE.
Existing owners (all stationary_f_mode_mod unless named): prepare_stationary_grid
:428; solve_stationary_metric :701; field_jets :832; project_stationary_trials
:255; stationary_metric_mod stationary_response :179, product rule :237-248,
Euler LU :163, forcing :273-276/:301-303, linearized_ricci :334;
energy_projection_mod :11; f_mode_continuation_mod :13. Tests extend existing
test_stationary_metric/test_static_tide/physical_f_mode_driver bodies.

| Grid | Unknowns | Half/full band | LU GiB | RSS allowance GiB | Assumed seconds/solve |
|---|---:|---:|---:|---:|---:|
|201x12|14340|503/1007|.161|.75|231|
|401x20|47900|839/1679|.899|2.15|2150|
|801x40|191800|1679/3359|7.199|13.25|34471; REFUSED|

Assumptions: n=[6(ns-2)+1]nmu; conservative B=42nmu-1 with outer-row reach6;
8n(5B+2)+6000np+256np*nt+24ns^2 from existing :109 plus 224np*nt for extra
field values/jets; nt<=45, plus .4 GiB measured-overhead allowance. Time is
unmeasured n B^2 scaling from two-field 801x12 (25 s; n=19176,B=143), not a
measurement. Replace with first measured 201x12 result. Development/gates201x12;
401x12 once for G4 only if measured prediction <=1200 s/solve and <=3 GiB.
Any job predicted >8 GiB requires a ruling. One thread; first job/class under
/usr/bin/time -l; stop at10 GiB RSS or swap growth. Wolfram cap6 GiB.
Initial swap3501.50 MiB; newest Jetsam2026-11-13-232837; no existing WolframKernel.

| Gate | Bar | Status |
|---|---|---|
|GW|Every W1-W7 file exit0, explicit PASS|not run|
|G1|T1 ten components, >=5 points,m2..5;relative<=1e-10,floor1e-12|not run|
|G2|401 static k2 versus .0738907404656207,relative<=1e-3|not run|
|G3|focused ctest unchanged; mode md5 1aa93a23cb912ee25b15b9dc7aa37c8a|not run|
|G4|m3 six/two differences TW<=1%,Omega<=.5%;m4/5 report|not run|
|G5|full ctest once,all pass|not run|

Registered stops: GW identity/licence failure; singular/rcond<1e-12 after one
fallback; G2 failure (per-equation residuals); G3 mismatch (first differing
line/bisection); G4 m3 failure (no tuning); predicted>8 GiB; RSS/swap stop.
Harness-only diagnosed build/path/timeout/Wolfram syntax fixes are authorised
without altering equations/inputs/bars. No rotating tidal path, off-node surface
cure, m4/5 discrepancy investigation, l!=m,m0,scalar-tensor work.

SF Table1,p49,N1,epsilon_bar_c=.3,101x7 (reference only): full/truncated
TW,Omega: m3(.0463,.282)/(.0459,.281);m4(.0346,.248)/(.0347,.248);
m5(.0283,.226)/(.0283,.226). Established disagreements cited, not re-derived:
verify_sf_full_gauge.wls Eq91 tt and tphi signs; Sec5 rtheta versus Sec6 rphi.
Current analysis_mod:318 already uses ./Res/1dprofile.dat; the archived static
path patch is stale and will not be applied.

## W1 real-domain harness diagnosis

First command: `bash records/neutral/six_field_evidence/run_wolfram.sh records/neutral/six_field_evidence/w1_phases.log wolfram/verify_six_field_phases.wls`.
It exits1 with unevaluated Im[Csc[theta]]/Im[Csc[theta]^2], while reflection
is exactly zero. Candidates: wrong phase versus missing real-domain expansion.
Discriminator verify_six_field_real_domain.wls gives INTERIOR_EXACT={0,0};
REAL_DOMAIN={0,0}; SIX_FIELD_REAL_DOMAIN=PASS,exit0. This identifies the assertion
at verify_six_field_phases.wls:15, not an equation failure. Apply ComplexExpand
on 0<theta<Pi. Original source retained by fcea180. No tensor/inputs/bar change.
First failed run2.02s wall,.88s CPU,189415424B RSS; discriminator2.02s,.07s,
93847552B. Both zero swap growth; no WolframKernel left. The Formosa watchdog's
zero short-job peak is not used as an RSS measurement; /usr/bin/time supplies it.

## W1-W4 staged derivation (2026-11-14)

Commands use `bash records/neutral/six_field_evidence/run_wolfram.sh LOG SCRIPT`
throughout; each identity has the accepted600 s wall and6 GiB watchdog.
W1 corrected: verify_six_field_phases.wls, w1_phases_corrected.log,
SIX_FIELD_PHASE_REFLECTION=PASS, exit0. Real h,p,k; L=i Lhat,
M=i Mhat/sin(theta), a=i ahat/sin(theta)^2. Mhat is equator-odd;
h,p,k,Lhat,ahat even. Axis factors are reserved for W5.
W3: verify_six_field_euler.wls, w3_euler.log, SIX_FIELD_EULER=PASS,
exit0. Full forcing is Ur-sigma*ut*(Lhat-ahat*B*(Omega-omega)/sin²theta)
and Utheta-sigma*ut*Mhat/sin(theta). Huu=-2ut²[A*h-B*p*(Omega-omega)²],
trace=2(h+k+2p). Existing truncated assumptions: stationary_metric_mod:219-257
(basis), :273-276 (Euler forcing), :301-303 (forcing derivatives).

W2 geometry: derive_six_field_geometry.wls, w2_geometry.log,
SIX_FIELD_GEOMETRY=PASS; connection stage11940B, created once, never re-derived.
Ten derive_six_field_e_COMPONENT.wls wrappers with six_field_component.wl export
all ten equations under wolfram/stage/. Logs w2_COMPONENT.log each exit0 with
SIX_FIELD_COMPONENT_COMPONENT=PASS. These lines certify explicit expressions
and mapped jets, not independent physical correctness; W7 remains required.
Export ordering: 4 background,6 field,U functions, each (value,r,theta,rr,rtheta,
thetatheta), then r,theta,m,Omega,e,p,cs² (73 inputs). Euler LinearSolve remains
inactive until numerical jets are supplied, avoiding a second inverse body.
Independent read-only audit found no algebraic sign/index error; vacuum and
static source branches still require domain discriminators before GW.

W4: verify_six_field_principal.wls, w4_principal.log,
CLASSIFICATION_CHECKS={True,True,True,True,True,True,True};
SIX_FIELD_PRINCIPAL=PASS, exit0. Pairing tt:h and thth:p elliptic self-parts;
rr:k has k_r and k_thetatheta but no k_rr (parabolic); tr:Lhat and rphi:ahat
have angular second derivatives but no radial second derivatives; ttheta:Mhat
has radial second derivative but no angular second derivative. Full coupling
and every first/second derivative support are printed, retained in that log.
rtheta has no ahat_thetatheta; rphi does. Thus Sec5's rtheta sixth equation
disagrees with the derived a equation and Sec6/Appendix A6. Boundary rows and
measured matrix conditioning remain unverified; self-parts alone prove neither.

Resource evidence: W1/W3 and component exports2.02-2.03 s wall, wrapper CPU
.07-.91 s, maximum child-process RSS94-189 MB; W4 6.07 s wall,.14 s wrapper
CPU,watchdog peak253 MiB (outer guard266 MiB). No swap growth (3501.50 MiB).
No Fortran/CMake/panel edits, builds or numerical solver runs yet. GW pending.

## Independent identities and domain checks

W2 source-domain discriminator (verify_six_field_source_domain.wls;
w2_source_domain.log) reproduced original vacuum Indeterminate and zero static
Euler determinant. Candidates were a bad stress variation versus missing code
domain branches. stationary_metric_mod:265 bypasses fluid at e+p<=0; :268-271
uses normalization instead of the singular Euler inverse at zero rotation.
six_field_component.wl now exports those two branches. It reloads existing
Ricci stages, rather than re-deriving them. All ten w2_COMPONENT_domains.log
exit0; corrected source discriminator gives BRANCHED_VACUUM_MINUS_RICCI=0,
SIX_FIELD_SOURCE_DOMAIN=PASS (w2_source_domain_corrected.log).
The original unbranched expression is retained in each staged association.

W3 independent check parameterises verify_sf_velocity_discriminator.wls;
new verify_six_field_covariant_euler.wls selects six nonzero amplitudes while
reusing directEulerFor and the SF/canonical systems. w3_covariant_euler.log:
flat/curved x m2..5, all direct-Euler, normalization, real-phase assertions
PASS; SIX_FIELD_COVARIANT_EULER=PASS. Default tensor branch statements unchanged.

W4 independent refutation uses verify_six_field_coupled_symbol.wls, cached
coefficients only. w4_coupled_symbol.log shows full/vector second-order
determinants0. Original scalar(tt,thth,rr) determinant is
-y²(A+B*omega²)(y-rx)(y+rx)(y²+r²x²)/(C*r⁴), A=e²nu,B=e²psi,C=e²alpha.
It has real oblique characteristic rays. Self-part labels alone were
insufficient. Alternative(tt,phph,rr) determinant is
exp(2nu+2psi-4alpha)*y²*(y²+r²x²)²/r⁶ (w4_alternative_symbol_corrected.log),
asserted exactly. Selected pairing now tt:h,phph:p,rr:k,tr:Lhat,tth:Mhat,
rph:ahat, under the pre-registered W4 branch. This also differs from the paper's
theta-theta scalar choice. The vector principal block remains singular; the
mixed-order constraint and measured conditioning remain necessary.
Alternative first run's expected expression was newline-terminated after Exp;
verify_six_field_symbol_input.wls proves parser HoldComplete has two expressions,
while the one-line determinant difference is0. Syntax fix inserts multiplication;
original source is retained in a541b7c, no equations changed.

W6 verify_six_field_curvature_bianchi.wls reuses W2 delta Ricci and stages only
new zeroth-order curvature once. w6_curvature_bianchi.log: all four
CURVATURE_BIANCHI_i=0; SIX_FIELD_CURVATURE_BIANCHI=PASS for arbitrary off-shell
background. verify_six_field_matter_bianchi.wls (w6_matter_bianchi_corrected.log)
asserts perfect-fluid divergence decomposition and stages the explicit off-shell
correction, including Z=(g*h:Q-h*TrQ)/2 in delta H=F+Z. On-shell matter defect
after Euler is u_b*C, where C=du^r*e_r+du^theta*e_theta+i*sigma*de+
(e+p)*(div du+i*sigma*Tr h/2). It need not vanish for a trial U.
Its initial strict Expand equality failed on1466 leaves; diagnostic
w6_matter_diagnostic.log gives Simplify={0,0,0,0}. Normalise that assertion with
Simplify (original a541b7c); no formula change. Final MATTER_DECOMPOSITION=0,
SIX_FIELD_MATTER_BIANCHI=PASS. verify_six_field_bianchi.wls includes finite solved
residual forcing, not just the six exactly-zero equations. w6_bianchi_selected.log:
SIX_FIELD_BIANCHI=PASS. Four unused components are tphi,rtheta,thetatheta,thetaphi;
these are differential propagation relations with compatible boundary data,
not a unique algebraic reconstruction. Chart needs m!=0,r>0,g^phiphi!=0 and
excludes the axis; ergosurface chart change remains unimplemented/unverified.

W7a verify_six_field_truncation.wls (w7_truncation.log): tensor jets0/1/2
and Euler RHS reduce exactly with p=k=-h,M=a=0. Generic Ricci/source use the
same inputs: SIX_FIELD_TRUNCATION=PASS. This is mathematical identity; numerical
rounding and output identity remain G1/G3 work.
W7b optional stage-only hook reuses verify_static_tide_limit.wls with Y22 and
skips its already-established stellar integrations. derive_six_field_rw_reference.wls
gives BACKGROUND=PASS,SIX_FIELD_RW_REFERENCE=PASS (w7_rw_reference.log).
verify_six_field_static_limit.wls pulls back using R'=R/r*sqrt(1-2M/R),
nu_iso=nu_areal/2,alpha=log(R/r),psi=log(R sin theta), H0=-2h,H2=2k,K=2p.
All ten STATIC_RW_COMPONENT=0; SIX_FIELD_STATIC_LIMIT=PASS (w7_static_limit.log).

W5 partial: axis Cartesian tests pass m2..5. Independently smooth bases use
sin^m for h,p,k,Lhat, and sin^(m+2) for Mhat,ahat; Mhat remains equator-odd.
Scalar radial roots m,-m-1 and axis roots +/-m pass. Centre checks remain pending.
First harness fault: Position selected head0, not a matrix element. Exact-rank4
discriminator w5_pivots.log excludes rank loss; Heads->False fixes :90.
Second fault: Solve emitted ConditionalExpression[2,real r/theta], rejected by
IntegerQ before assumptions were applied. w5_roots.log proves Refine recovers2
only under justified assumptions; :94 now refines roots. Originals in2bf2e7d.
The known q=m scalar mode independently annihilates all ten equations; the
full centre filter and boundary count are not yet certified. GW stays pending.

All these jobs2.02-8.11 s wall; wrapper CPU .07-1.12 s; watchdog peaks<=260 MiB,
outer guard<=294 MiB, swap unchanged3501.50 MiB. Detailed per-run lines in logs.

## GW completion

W5 corrected proper script w5_boundary_refined.log exits0 with
SIX_FIELD_AXIS_CARTESIAN=PASS,SIX_FIELD_SCALAR_INDICIAL=PASS,
SIX_FIELD_CENTRE_INFINITY_INDICIAL=PASS,SIX_FIELD_BOUNDARY=PASS.
Finite leading scalar sector: centre q=m,(h,p,k,a)=(-1,1,1,0);
exterior q=-m-1 same ratios. Vector sector L=r^q sin^m*(L0+L2*cos²theta),
Mhat=M0*r^(q+1)*sin^(m+2)*cos(theta): centre q=m+1,
(L0,L2,M0)=(1/(m+1),-1,1); exterior q=-m-2,
(-1/(m+2),(m+1)/(m+2),1). Thus all fields vanish at centre for m>=2;
neutral exterior selects decay, excluding growing branches. Equator Mhat=0,
other normal derivatives0. The finite sectors certify leading conditions,
not completeness of every higher angular mode or global matrix invertibility.
W5 wall14.20s,watchdog peak354 MiB,outer guard371 MiB; no swap growth.
Independent reviewer found no second intrinsic centre-filter bug; the proper
script passes after root Refine without changing equations or assertions.
Transient diagnostic wrapper moved beside its log as .wls.original because
its injection point has been removed from the final identity script.

GW: W1-W7 required identities all exit0 with stated PASS lines. No licence,
RSS,swap or wall stop. `pgrep WolframKernel` empty. No solver code/build/numerical
run before this point. Coupled principal degeneracy remains a conditioning
test, not a claim of nonsingularity. Implementation follows the accepted square
collocation and its ONE fallback; any rcond<1e-12 after fallback stops.

Implementation sequence before first solver edit: extend stationary_response
basis/RHS in an optional full-fields branch; preserve existing statements for
two-field. Generalise common field/equation assembly and per-field angular
jets/boundary rows. Expose selector through CI panel and accepted CMake path
override. Run pointwise T1 first, static three-field T2 next, G3 then T3/G5.
No production callable additions planned: reuse the bodies listed above.


Implementation and initial stop: [chunk 2](six_field_implementation.md).
Continuation 2: [static diagnosis](six_field_continuation2.md), [rotation](six_field_continuation2_rotation.md).

Continuation 3: [paper pairing](six_field_continuation3.md).
