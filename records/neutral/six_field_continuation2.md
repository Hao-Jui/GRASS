# Six-field continuation 2 — 2026-11-14

Authority: brief Continuation 2, accepted without a new design round; three-hour
budget starts 2026-11-15 05:09 UTC. G2 remains 1e-3, G3 remains byte identity.

Plan before edits:
1. C1 reproduce the reported header mismatch in Release/one thread. Candidate
   causes: the new innermost field loop changes product-rule optimisation;
   adding point%mu changes preparation/storage optimisation. Move only the
   field loop outside the original a,b loops as the first discriminator.
   Require md5 1aa93a23cb912ee25b15b9dc7aa37c8a before C2.
2. C2(i) reuse archived failed assembly and landed static solution; evaluate
   every assembled row on that solution, separating interior and boundary rows.
3. C2(ii) project failed p and k+h on existing angular trial factors; distinguish
   higher angular content from surface/outer boundary localisation.
4. C2(iii) one Wolfram solution-count identity, 600 s wall, 6 GiB cap, using
   staged geometry. Count the failed set and at most two candidate sets before
   admitting any candidate numerical solve. Independent derivation audit.
5. Follow the continuation branch: one assembly correction/G2 retry if proved;
   otherwise at most two admitted cures, then continue gates or stop. No tuning.

Reuse search: rg stationary_response|linearized_ricci in src/tests/wolfram;
all production response callers are in stationary_f_mode_mod (183,221,346,
648,755,758,791); tests call the same response. Existing product rule is
stationary_metric_mod:312-327, Ricci:431, common band assembly:
stationary_f_mode_mod:701-830. No second body of these operations is planned.
Build estimate <2 GiB; relativistic fixture <0.9 GiB; static diagnosis <0.2 GiB;
symbolic count <0.6 GiB, hard cap6 GiB. Guard first/new job classes and all
numerical runs; one thread; build lock. Initial swap3501.50 MiB.

C1 complete: before, guarded `ctest --test-dir build -R
'^physical_f_mode_relativistic$' --output-on-failure` reproduces md5
3a679c3b26ad52b69102ef82ad404a33. Responsible statement in 73a12fe:
stationary_metric_mod.f90:235, `do metric_field = 1, field_count`, inserted
inside the original a,b loops. Moving that statement outside those loops
(now :233) is the sole production edit; point%mu and all arithmetic statements
remain unchanged. The same command now gives md5
1aa93a23cb912ee25b15b9dc7aa37c8a. Diff contains only the reported Einstein
header. Thus loop nesting, rather than the added member, changes the default
compiled evaluation rounding. No claim about the compiler's exact instruction
selection. Falsifier checked: checksum after only this move. Pointwise test
also passes after the move (`c1_pointwise.log`), no reference/tolerance edits.
Logs c1_{build_before,before,build_loop,loop,pointwise}.log. Fixture before/after:
5.38/5.45 s wall,5.34/5.07 s CPU,801374208/799440896 B max RSS;
swap3501.50 MiB unchanged. No production function added.

C2(i), before any failed-solution angular analysis: applied the archived failed
assembly and added optional reference-vector evaluation in its existing band
body (no factorisation or new assembly). Command, one thread/guarded:
`build/tests/test_static_tide reference-rows`. Reference is the landed401
h,K solution on the same fixture, p=K/2,k=-h. Every6704 assembled row is in
six_field_evidence/c2i_rows.tsv. b1=tt,b2=phph (outer:rtheta),b3=rr;
zones1=bulk,2=|r/r_e-1|<.03,3=last6interior nodes,4=outer row.

|row/zone|absolute RMS|max absolute|max componentwise backward residual|
|---|---:|---:|---:|
|tt/bulk|6.38e-12|3.41e-11|7.12e-16|
|phph/bulk|3.59e-5|4.47e-4|3.93e-5|
|rr/bulk|1.28e-3|2.13e-2|1.08e-5|
|tt/surface|8.08e-12|2.80e-11|5.22e-16|
|phph/surface|5.65e-4|2.24e-3|1.24e-7|
|rr/surface|1.53e-3|4.40e-3|9.25e-9|
|tt/outer stencil|5.19e-12|1.21e-11|3.71e-16|
|phph/outer stencil|7.00e-6|1.30e-5|3.35e-10|
|rr/outer stencil|1.40e-9|2.71e-9|9.79e-15|
|rtheta/outer row|2.28e-12|5.32e-12|7.06e-17|

The landed discrete solution does not solve rr/phph to roundoff, so this
does not establish exact non-uniqueness. Direct evaluation with field_jets
and stationary_response matches these residuals: max band-minus-direct
(tt,phph,rr)=(1.63e-11,6.91e-12,7.37e-11). Thus no large band assembly or outer
row error is isolated; the nonzero rr/phph defects already occur in the
discrete point equations. Largest backward residual is at the first interior
radial node i2. Claim that C2(i) alone proves non-uniqueness is refuted.
Needed next discriminator: angular content, then continuum solution count.
Logs c2i_{reference_rows_corrected,direct}.log; final .45s wall,~83 MiB,
no swap growth. Harness crash was discriminated against BLAS dimensions:
REFERENCE_ALLOCATED rows/s/mu=T/F/T. Diagnostic early return omitted result%s,
consumed at test_static_tide:207. Setting result%s=s on that branch fixes it;
no equation/input/bar changed. Original crash and allocation logs retained.

C2(ii) only after (i): `build/tests/test_static_tide angular-content`, guarded,
one thread; the archived failed solution is reproduced bit for bit:
k2=.07356370253282299,rcond1.897190114802869e-10. No cure tried.
Test-only report_angular_content reuses make_trial_functions:12 (l=2,4,...16)
and LAPACK dgesv, not a new Legendre or linear-solve body. Eight angular nodes
give an exact interpolating trial-factor decomposition (max reconstruction
4.44e-16); high means sum of l>=4 terms, norms use the existing Gauss weights.
Raw coefficients at every radius: c2ii_angular.tsv. Zone sums below are
unweighted sums over radial nodes, not physical volume norms.

|field/zone|norm|higher-l norm|
|---|---:|---:|
|p/first7 interior nodes|.0210630|.00209041|
|p/remaining bulk|3.83352|.00241712|
|p/surface i198..204|.581581|.000229579|
|p/last7 nodes|2.08230|.000138677|
|k+h/first7 interior nodes|.0422380|.00177949|
|k+h/remaining bulk|.0489729|.00324859|
|k+h/surface i198..204|.00566144|.000449434|
|k+h/last7 nodes|.00252337|.000189223|

The p maximum angular fraction .793574 occurs at i29,s=.07 (small p, near
centre), not at surface/outer boundary. Bulk high-l fractions p=.0008324,
k+h=.05725 in the earlier zone1 convention; k+h is predominantly l2 and is
distributed through the interior. Therefore the proposed angular pollution
exists but is not established as the dominant cause of the static error.
Neither a pure surface nor outer boundary layer explains these data.
Logs c2ii_{angular,localisation}.log, reduction recipe c2ii_localisation.awk;
awk's reserved index name was diagnosed by a one-line parser refusal and
renamed radial_index, with no arithmetic change. Static .44s,~83 MiB,no swap.
Independent C2(i) audit agrees that rcond1.9e-10 prevents turning small
backward residuals into a forward-error/uniqueness verdict.

C2(iii): verify_six_field_static_solution_count.wls, registered600s/6GiB,
one identity using cached W2/W6/W7 operators; c2iii_all_l.log exits0.
`STATIC_ALL_L_RW_MASTER=PASS`: exact W2 tt pullback, after the arbitrary-angular
constraints k=-h,p_r=-h_r-2nu_r*h, equals
exp(nu)*(2M/R-1)/2 times the all-l RW master, nonzero outside a horizon.

Failed set analytic centre count: at degree q=2n, Cartesian-smooth homogeneous
tensor is 2P_q delta_ij+2Q_(q-2)x_i x_j, with h=H_q. Its angular factors span
sin² times every even polynomial of degree<=q-2 for h,p, and <=q-4 for k-p.
For h=0, top p=k coefficient is q(1-q), nonzero. Descending p,k angular degree
d has determinant (d+1)(d+2)(d+3-q)(d+4+q), nonzero q>=d+4. Hence no homogeneous
spatial kernel and exactly one free harmonic h amplitude at every even q>=2.
Ranks at q2..12 independently cross-check nullity1, not the proof itself.
This is an analytic formal centre count, not a C-infinity/global uniqueness
theorem for the failed noncovariant set; nonanalytic solutions flat at the
centre are not excluded. Assembly supplies h_out,(h+k)_out,E_rtheta_out and
zero centre point values. Only h_out is independent on the physical solution;
zero point values alone do not implement the Cartesian Taylor relations.
Neither the count nor C2(i) identifies a proved unique cause of the G2 failure.

Refutation preserved in b7b38b2/c2iii_count.log: a leading-determinant q=d+3
root was hypothesised to give p=r³sin²,k=2p,h=0. Full W2 phph instead leaves
4r³sin²; independent W7 areal phph gives the same. Thus that proposed extra
branch is false, and is not used to justify any cure. The full operator,
rather than a leading determinant, discriminated this mathematical failure.

Candidate A static admission: tt,rr,angular trace. Cached W6 divergence plus
arbitrary-angular W2 gradient/Hessian identities imply lambda*J=0 and
(lambda-2)*Q=0 for residual rA and angular traceless amplitudes. Every smooth
m2 harmonic has lambda=l(l+1)>=6, hence all static constraints vanish. A's
indicial determinant is 2(lambda-2)lambda(lambda-q-q²), so there is one
regular branch per even l>=2. This covers arbitrary angular data, not a cutoff.
Candidate B admission: tt,rtheta,thetaphi. Unrestricted theta-phi kernel is
C(r)sin(theta), excluded by m2 axis smoothness O(sin²). Rtheta has a theta
integration constant removed by that axis condition; centre smoothness removes
p's radial integration function. Its indicial determinant is
q(lambda-q-q²), with the q0 branch excluded by the centre condition.

Both candidates reduce exactly to the same all-l RW problem. Wolfram derives
positive g=nuPrime*sqrt(F)*exp(-nu/2),F=1-2M/R, satisfying L_1 g=0. For H=g*w,
L_l H/g=w''+(A+2g'/g)w'-(lambda-2)/(R²F)w. The positive integrating-factor
energy with w_out=0 and centre flux~R^(2l+1)->0 excludes a zero mode, hence
each candidate has one unique solution for prescribed h_out. Assumptions:
F>0,M+4pi R³p>0,r>0,physical regular TOV, stationary static barotropic source;
zero-density N1 surface has continuous g,g',w,w' between star and vacuum.
Static continuity is zero and Euler conservation is the W6 source condition;
no arbitrary rotating trial-U constraint-closure claim. Independent audits
agree; they required the all-l master bridge, added and asserted above.

Pre-register candidate trial1=A, no other change to fixture/stencils/surface
weight/bars; existing rr k_r fallback remains applicable only if rcond fails.
Static rows tt,trace,rr; k_out=-h_out and p_out free with outer rtheta row.
Rotating extension retains tr for L,t-theta for M,r-phi for a and uses the
same scalar trace. New rotating W4 determinant, c2iii_trace_symbol.log:
y²(y²+r²x²)*[(2A+Bomega²)y²-Bomega²r²x²]/(C²r⁶), A=e^(2nu),B=e^(2psi),C=e^(2alpha).
It has real oblique rays when omega!=0; no coupled ellipticity/uniqueness
claim. Vector/full second-order determinants remain0. A's static admission
does not certify the rotating block; conditioning/propagation remain required.
Candidate B, if needed, retains those vector rows but replaces scalar rows
with tt,rtheta,thetaphi; rotating derivative/boundary count must be revisited,
and the rr-specific fallback would have no target. At most two trials.

Reuse: ordinary jets/fieldRules moved from W5 to six_field_ordinary_jets.wl;
isotropic pullback jet/radialDerivative moved from W7 to
six_field_static_pullback.wl, both loaded by their old and new callers.
Search `rg jets|fieldRules|radialDerivative wolfram` located the nearest bodies;
no second derivative-chain/divergence/curvature body. New script's assert is
a local failure reporter. Longest derivation64.77s,peak tree~785MiB,no swap.

Candidate A sole G2 trial: `build/tests/test_static_tide angular-trace` under
the guard, Release/one thread, c2a_static.log. k2=.07374510485123234,
relative-.0019709589249024 (bar.001 FAIL); second match .07635502211140843;
y_surface76.6371. rcond3.433962118443306e-11>1e-12, so no fallback.
Band residual1.135375146075047e-14; max|k+h|/max|h|=.17152601.
Angular h/K deviations8.10e-12/2.08e-7. Solved tt/rr RMS1.17e-11/2.01e-11;
angular trace cancels diagonal RMS. Unused rtheta=.0471824,rphi=.105503,
thth/phph=.931833 each,thetaphi=.787543. Improving angular purity did not
make the static answer acceptable or the radial constraint small. No tuning.

Candidate B is the second and final admitted trial: same three-field unknowns,
stencils and boundary rows, scalar equations tt,rtheta,thetaphi (imaginary
phase for theta-phi); the outer free-p row is still rtheta. Its exact static
constraint closes k=-h throughout. If conditioning fails, the rr k_r fallback
has no target and no new fallback is authorised. Static count/global uniqueness
already pass, with independent audit. Rotating extension keeps tr,t-theta,rphi
for L,M,a but needs its own mixed-order/boundary analysis before integration.

Candidate B G2 PASS, c2b_static.log: k2=.07385193326094283,
relative-.000525197127993704 <.001; second match .07386452237155645;
rcond5.447500535911092e-7,band residual1.931344320587041e-14,
max|k+h|/max|h|1.792538762643723e-15. Independent h,p,k were solved; theta-phi
enforces the static constraint rather than imposing k=-h in the interior.
Solved tt/rtheta/thetaphi RMS1.29e-11/5.91e-13/5.8e-15;
unused rr=.000181679,thth/phph=.000724367,rphi3.19e-13. This recovers the
landed known-answer discretisation while retaining an independently solved k.
No fallback/tuning. Static .49s wall,~70MiB,no swap.

Kept only B in production; complete diagnostic instrumentation and both failed
sets archived c2_complete_diagnostic.diff, rebuilding via git apply to c22d0c3.
Minimal extension uses response_kind4 for static(h,p,k), same shared assembly,
Euler LU, Ricci and field_jets; no production callable added. `six-field` test
argument selects B at401. Clean-up verification c2b_clean_static.log passes
the same bar/equations after removal of diagnostic paths; this is not another
candidate trial. Common-operation call-site search is in the turn output:
solve_static_tide only tests/test_static_tide; solve_stationary_metric callers
remain solve_stationary_f_mode and solve_static_tide. Default jet_map product
statement restored verbatim in shared band body; no copied assembly.
Next required branch is G3, including the exact C1 checksum, before rotation.
