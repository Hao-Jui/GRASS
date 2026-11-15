# Six-field implementation and initial G2 stop

Continues [derivation record](six_field.md).

## G1 pointwise identity

Extended stationary_response with optional full_fields(6,6), field order
h,p,k,Lhat,Mhat,ahat; reused the one product-rule body, node Euler LU and
linearized_ricci. No production function added. All call sites searched with
`rg -n 'call stationary_response|subroutine stationary_response' src tests`;
nearest existing body stationary_metric_mod:179. Full gradient forcing includes
both sigma and u derivatives (2*grad_log_ut); independent review found no
sign/index error. Existing default floating-point expressions/order retained,
with one loop iteration. Bitwise output identity is still unverified until G3.
Accepted CMake parameter-panel path override avoids creating src/para_panel.f90;
the local panel remains absent. No selector added yet.

export_six_field_pointwise.wls reads W2 stages; five smooth points x m2..5,
including rotating vacuum,40-digit evaluation. Original parser error was a
missing ArcCos bracket at :31, not a reference identity; original d319bab.
Syntax returned exit0 without PASS, so explicit PASS is mandatory. Fixture
layout then corrected before numerical testing: q(4,6) needs transposed row
flattening; fields(6,6) needs field-major6-jet columns. Final
t1_reference_export_layout.log: SIX_FIELD_POINTWISE_EXPORT=PASS cases20,
components200. Numeric reference tests/neutral/six_field_points.dat, rebuild
command in that log; no copied paper equations.

Build: `bash records/neutral/static_tide_evidence/run_guard.sh records/neutral/six_field_evidence/build_t1.log bash records/neutral/six_field_evidence/build_release.sh`.
Release,-j2,build lock held,panel override CI.20.92s wall,40.63s CPU,
watchdog tree391MiB,child peak196329472B,no swap growth. Build script reused
existing RSS guard; new code only adds the required shared build lock.
Gate: `OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 ctest --test-dir build -R '^test_stationary_metric$' --output-on-failure`
under the same timed guard (g1_pointwise.log/detail.log). PASS169 checks,
0 failures; all200 components max relative difference1.5750062092206045e-14
with absolute1e-12 floor (denominator max(|reference|,.01)), bar1e-10.
.11s wall,.01s CPU,12206080B peak RSS,swap unchanged. G1 PASS.
Default Wolfram velocity output is byte-identical before the watchdog footer
to records/neutral/sf_velocity_discriminator.log (diff exit0); this verifies
the default symbolic fixture only, not G3 production identity.

## Static three-field assembly design before T2

Extend solve_stationary_metric in place (response_kind5 static,4 neutral),
with independent h,p,k and equations tt,phph,rr. At the existing finite i_out,
hold h=sin²theta and k=-h, leave p free, impose outer rtheta. This is the
outer rtheta/thphi pair with k eliminated by the exact angular constraint,
not an arbitrary second k datum. verify_six_field_static_boundary.wls reuses
the staged areal operator: thphi=i cos(theta)sin(theta)(H0-H2); rtheta gives
K'=H'+H nu'. w7_static_boundary.log: SIX_FIELD_STATIC_BOUNDARY=PASS.
Independent review confirms this boundary count is square, compatible with
RW; neither this nor W5 proves conditioning. No p=0 forced-tide boundary.
Unknown count[3(ns-2)+1]nmu, ns=i_out281,nmu8 at SDIV401: n6704,B167,
band/factor workspace44.9MB; points/background and .4GiB allowance predict
<.6GiB total. One-thread job; same N1 fixture and half-weight source. If
condition<1e-12, ONE backward k_r fallback; report both estimates, then stop.
Static output additionally reports k+h and all16 per-equation residuals.
The default two-field assembly shares the same body and retains its expressions;
G3 remains unverified. First neutral six-field solve and selector not run yet.

## G2 failure and registered stop (2026-11-14)

Command: `bash records/neutral/static_tide_evidence/run_guard.sh records/neutral/six_field_evidence/g2_static_three_field.log env OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 build/tests/test_static_tide six-field`.
Fixture setup: timed ctest `-R '^(neutral_polytrope_table|create_output_dirs)$'`
(t2_fixture.log). Build_t2.log: Release,-j2,lock held;5.17s wall,10.78s CPU,
212287488B max child RSS,392MiB tree peak,zero swap growth.
Static job: .52s wall,.42s CPU,71335936B max RSS; no swap growth3501.50MiB.
No resource limit approached. Header still said fields=h,K; the active path
was independent(h,p,k), as shown by patch and STATIC_INDEPENDENT_RCOND.

Measured n6704,B167,rcond1.897190114802869e-10 (>1e-12); one factorization.
Fallback NOT attempted: conditioning passed, so the fallback branch did not
apply. Second printed estimate0 means not run. Band residual1.517170548131276e-14.
k2(1)=.07356370253282299,reference=.0738907404656207;
relative error=-.004425966375988355 (-.4425966376%),bar .1%: FAIL by4.426x.
k2(2)=.07338356520124853,y_surface=.8646795296731563.
max|k+h|/max|h|=.03735594381089999;
h angular deviation=.0007236291419351307,2p deviation=.7935736854955379.

All sixteen absolute Einstein RMS components, rows/columns(t,r,theta,phi):

| |t|r|theta|phi|
|---|---:|---:|---:|---:|
|t|1.170596152629498e-11|0|0|0|
|r|0|3.144933413606606e-11|.4934786126193453|1.432371377489234|
|theta|0|.4934786126193454|7.203652408815210|2.866851426304836|
|phi|0|1.432371377489234|2.866851426304836|1.595334306488205e-11|

The solved tt,rr,phiphi rows are small while unused constraints are large.
This localises the failure to the assembled static boundary problem; it does
not establish a unique cause. Candidates: insufficient coupled angular/
boundary constraint closure versus a field/equation/index mapping error in
assembly. W7's exact all-ten static equality and G1's1.58e-14 local comparison
support the local tensor/source operator, but do not test the assembled BVP.
No tuning, extra grid, alternate equation choice, or repeat G2 was attempted.
The registered G2 stop takes precedence over completing the remaining gates.

Failed assembly/test edits preserved in
six_field_evidence/t2_failed_assembly.diff; both production/test files restored
to green HEAD63266b3. The patch is evidence, not a landed solver. Its exact
reproduction is `git apply records/neutral/six_field_evidence/t2_failed_assembly.diff`,
then the recorded build and G2 commands, only after a new dispatcher ruling.
No selector, neutral band integration, projection change or rotating benchmark
landed. Verified full-field response and pointwise fixture remain committed.
W5/static-boundary comments now explicitly distinguish necessary identities
from sufficient coupled boundary conditions; no mathematical assertion changed.

|Gate|Final state|Evidence/limit|
|---|---|---|
|GW|PASS identities|W1-W7 logs above; boundary sufficiency not proved|
|G1|PASS|200 comparisons,1.5750062092206045e-14 vs1e-10|
|G2|FAIL,STOP|relative k2 error.0044259664 vs.001|
|G3|NOT RUN|two-field mode checksum/ctest identity unverified|
|G4|NOT RUN|no rotating six-field solve or benchmark|
|G5|NOT RUN|registered G2 stop; no full-suite claim|

No new production callable: stationary_response extended; generic Ricci,
Euler LU and product-rule body reused. CMake override is a path choice, not
a model selector. Wolfram helper bodies unique to the new regularity analysis:
axisCartesian/axisSmoothQ,indicialSystem,gravityCartesian/vectorCartesian,
cartesianToSpherical,smoothSubspace; adapters fail/assert/zeroQ/jets/fieldRules.
Search `rg -n 'NullSpace|PolynomialReduce|RowReduce|indicial|Cartesian' wolfram -g '*.wls' -g '*.wl' -g '!stage/**'`
found no earlier corresponding body. W5 consumes staged geometry/W2 Ricci;
nearest existing metric-Series derivation is verify_static_tide_limit.wls.
The static reference and Euler audit parameterise their existing bodies,
rather than adding second curvature/Euler inversion implementations.

Paper disagreements retained: Eq91's two omega terms (established gauge
verification); Sec5 rtheta versus Sec6/AppendixA6 rphi; independent smooth
Mhat/ahat need additional sin² restriction beyond a bare sin^m factor; W4's
selected phiphi p row differs from paper thth. The last choice missed G2 in
the tested scalar reduction and is not a validated solver recommendation.
No new claim about published Table1 accuracy, m4/5 gap, or rotating tides.
The pre-existing SF Eq24 force coefficient disagreement is also retained:
the uu.grad(h) term needs1/2, versus printed1; the H.grad ln(h_specific) term
retains1 (sf_velocity_audit.md,verify_sf_velocity_discriminator.wls). W3's
full-h audit confirms the corrected force against direct covariant Euler;
it does not establish an erratum or alternate author convention.
Reopen only after dispatcher authorises a static constraint-closure diagnosis;
cheapest deciding observation is an exact discrete residual/constraint relation
on the same401 grid, not an unmotivated resolution sweep. No such run proposed
or performed under this stopped brief.

Final hygiene: removed this lane's stale build tree(14868KiB),bin/libgrass.a
(1038776B),Cont/checkTOV.dat(261000B),Cont/moment_tail.dat(221200B),and generated
EOS table(see t2_fixture.log rebuild recipe). These raw outputs have no enduring
value after the recorded stop; the compiled binary included the archived,
reverted implementation. Kept staged Wolfram intermediates(1808KiB,ignored)
to honour derive-once reuse. Evidence63 files,320KiB before final documentation;
pointwise tracked reference31135B,failed assembly patch18545B. No blob>1MB
allowed. `pgrep WolframKernel` and `pgrep -fl 'test_|physical_f_mode'` both empty;
src/para_panel.f90 remains absent. No branch,push,network,install or second tree.
Final detached-span blob scan: `git rev-list --objects dd3bb06..HEAD | cut -d' ' -f1 | git cat-file --batch-check | awk '$2=="blob" && $3>1000000'`
returns no hits; explicit check BLOB_SCAN=PASS. Working tree clean after commit.
