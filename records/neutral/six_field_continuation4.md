# Continuation 4: paper approximation Eq. 85, 2026-11-15

Authority: dispatcher Continuation4, read06:23UTC; three-hour budget09:23UTC.
Initial detached HEAD592fdf4, clean; ignored local panel untouched.

Plan before edits:
1. Reuse c3_rejected_p.diff (common band assembly, no duplicate solver).
   Add only a 201-point test-driver selection; run P+Eq85 ONCE201.
   Label every switched result paper approximation Eq. 85; its static
   matching coefficient is an admission diagnostic, never a Love number.
   Reuse measured401 relative error-.008261073784319395. Admission requires
   |error401|<=.01 and |error401|<|error201|. No other static run.
2. If admitted, derive rotating rr replacement in one Wolfram file,
   pre-registered600s wall,6GiB cap, estimate<.3GiB; reuse staged W2 jets.
   Independent derivation audit, written mixed-order boundary count, then
   one201x12 N1 epsbar.3 m3 factor/condition test. Eq85 is an approximation.
3. If rcond>=1e-12, retain selector neutral_metric_model='two_field' default
   and follow T3/G4; otherwise only four-field(h,p,k,L), same condition test.
   If both refuse, archive rejected changes and retain previous green tree.
4. Every branch ends with G3 focused tests and exact mode md5, G5 full suite
   each once on retained tree; record, newest-first HANDOFF, local commits.

Reuse search: rg paper_model/paper-eq85/report_reference_rows in the archived
C3 diff and current test_static_tide; nearest solve_static_tide:507,
solve_stationary_metric:732, prepare_stationary_grid:429, field_jets:878.
No new Fortran callable planned; adapt existing test reporter if needed.
All solver/Euler/projection/continuation operations keep their common bodies.

Resource estimates: build<2GiB with -j2/PID lock; static201<.10GiB,
static401 not repeated; rotating201 six-field n14364 half-band503, LU.161GiB,
estimated total<.5GiB; four-field n9576 half-band335,total<.3GiB.
All jobs one thread and existing time/RSS/swap guard. Swap3501.50MiB,
no Jetsam log found before dispatch. No job predicted>8GiB is authorised.

## Admission measurement and decision

Reproduction (from592fdf4, disposable comparison, no retained source edit):
`git apply records/neutral/six_field_evidence/c4_admission_rejected.diff`
`bash records/neutral/six_field_evidence/build_release.sh`
`(cd eos/Polytrope && ../../build/tests/neutral_polytrope_table ../../tests/neutral/N1_polytrope.nml)`
`env OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 bash records/neutral/static_tide_evidence/run_guard.sh records/neutral/six_field_evidence/c4_p_eq85_201.log build/tests/test_static_tide paper-eq85-201`
The authorised201 job ran ONCE;401 was not repeated. One initial EOS launcher
path had an extra `../` and returned127 before running; corrected to above.
No equation/input/tolerance change. Both values below are labelled
**paper approximation Eq. 85** and are admission matching coefficients,
never Love-number predictions. Reference coefficient .0738907404656207.

|SDIV|first matching coefficient|relative error|rcond|evidence|
|---:|---:|---:|---:|---|
|201|.07344181503589668|-.006075530261236084|4.406486613119171e-7|c4_p_eq85_201.log:15–16|
|401, inherited|.07328032360665622|-.008261073784319395|1.109993250552745e-7|c3_p_eq85.log:14–15|

At201 second matching coefficient .07304619225029427,y_surface .8753327352499212;
max|k+h|/max|h| .03849284579593798,angular deviations h/2p
.0001085226811203403/.03350804238132759,band residual6.805141024003863e-15.
Actual16 Einstein RMS, ordinary field jets (not switched rr coefficients):

| |t|r|theta|phi|
|---|---:|---:|---:|---:|
|t|2.999859475372232e-12|0|0|0|
|r|0|.3100331741455800|.05709052503559307|.1133192922840471|
|theta|0|.05709052503559300|3.461157116130951e-12|.09904333349891760|
|phi|0|.1133192922840471|.09904333349891760|.2383023126052895|

401 absolute error .008261073784319395 <= .01, but
.008261073784319395 > .006075530261236084: strict decrease FALSE.
Absolute error increased once (201 to401); no convergence/plateau claim.
Tidal1e-3 fails at both grids; that bar and retained static B are unchanged.
Admission FAIL, C4step1 directs step4. No rotating identity, condition test,
four-field variant, selector or T3/G4 authorised by this result.
Independent read-only reviewer design_refutation checked both log values
and brief:244–245,254–257; same branch decision, no edits/runs.
Falsifier of non-admission: error401<error201; checked, false.
This is a measured rejection of admission, not a diagnosis of its cause.

Rejected P code archived in c4_admission_rejected.diff; source/tests restored
to592fdf4. `git diff --exit-code df5cbfc -- src tests` exits0. This preserves
verified full six-field pointwise response, static B, and two-field arithmetic.
No neutral_metric_model line added. Static B remains the only validated
three-field static solver; no Eq85 switch in retained production code.

No new C4 Fortran callable retained. The archived report_reference_rows helper
reuses C2i's dgbmv diagnostic/reporting operation; nearest existing archived
C3 reporter in c3_rejected_p.diff, found by the reuse search above. The new
201 argument changes only that existing test driver. No new Wolfram function
or run in C4; rotating identity is conditional on failed admission.

G3 retained-tree command (one invocation after final source restoration):
`env OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 bash records/neutral/static_tide_evidence/run_guard.sh records/neutral/six_field_evidence/c4_g3.log ctest --test-dir build -R 'neutral|physical_f_mode|static_tide' --output-on-failure`
Key line `100% tests passed, 0 tests failed out of 14`;40.07s wall,
39.30s CPU,847511552B maximum RSS,843456KiB observed process-tree peak.
`md5 Cont/neutral_relativistic.dat` =>1aa93a23cb912ee25b15b9dc7aa37c8a;
`src/para_panel.f90` =>328c152b891408b72dde688b5b092c63 (untouched).
Both checksums saved c4_identity.log. No reference/tolerance edit.

## Retained-tree gates and limits

G5 command, ONE full-suite invocation after G3:
`env OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 bash records/neutral/static_tide_evidence/run_guard.sh records/neutral/six_field_evidence/c4_g5.log ctest --test-dir build --output-on-failure`
`100% tests passed, 0 tests failed out of 38`;45.28s wall,43.48s CPU,
847626240B RSS. Mode and ignored panel MD5s rechecked after G5, unchanged.
G3 once plus G5 once naturally executes the focused tests within G5 as well.

|Gate|retained result|key evidence|
|---|---|---|
|GW|PASS, inherited W1–W7|six_field.md:214; no new conditional rotating identity|
|G1/T1|PASS, inherited|g1_pointwise_detail.log:10 max1.5750062092206045e-14|
|G2/T2 static B|PASS, inherited|c2b_clean_static.log:14–15 k2 .07385193326094283, relative-.000525197127993704|
|C4 admission|FAIL|401 error .826107% exceeds201 .607553%; paper approximation Eq. 85|
|G3|PASS, once|c4_g3.log:31, exact md5 in c4_identity.log|
|G4/T3|NOT RUN|failed admission sends directly to C4step4|
|G5|PASS, once|c4_g5.log:79,38/38|

|C4 job|estimate GiB|wall s|CPU s|RSS B|tree peak KiB|
|---|---:|---:|---:|---:|---:|
|Release initial build,-j2|<2|22.98|44.28|214302720|427008|
|paper approximation Eq. 85,static201|<.10|.30|.21|39534592|39008|
|Release retained rebuild,-j2|<2|5.56|11.57|208404480|420480|
|G3 one thread|<1|40.07|39.30|847511552|843456|
|G5 one thread|<1|45.28|43.48|847626240|840464|

All jobs /usr/bin/time -l via guard; swap3501.50MiB throughout, zero growth.
No memory/wall stop. No WolframKernel/test_static_tide/physical_f_mode_driver
process remains (`pgrep -fl` exits1). No Wolfram run needed in rejected branch.

Paper disagreements unchanged: Eq91 two omega terms; Sec5 rtheta versus
Sec6/AppendixA6 rphi; Eq24 metric-gradient force coefficient printed1 versus
derived1/2 (other enthalpy coefficient1 unchanged); independent Mhat/ahat
smoothness adds sin²; p21 elliptic naming should be tt/thth rather than rr/thth.
Eq85 now explicitly an approximation, not an identity of general perturbations.
No new erratum/author-code claim. Original failed phphi/static trace equation
choices remain rejected numerical choices, not paper misprints.

Full-lane callable inventory/search/nearest bodies: implementation.md:116–125,
continuation2.md:177–182, continuation3.md Eq85 helper paragraph. These files
are named six_field_implementation.md, six_field_continuation2.md and
six_field_continuation3.md. New production Fortran callable count remains ZERO;
stationary_response, prepare_stationary_grid, solve_static_tide and the shared
solve_stationary_metric were extended in place. No second Ricci, Euler LU,
band assembly, differentiation, projection or continuation body.
Retained test helper added earlier: check_six_field_reference at
tests/neutral/test_stationary_metric.f90:117; nearest existing component-check
body check_conformal_identity:161. Search `rg -n 'read\(.*reference|reference row read|Wolfram reference|check_conformal_identity' tests src -g '*.f90'`
finds no previous independent six-field ten-component table reader. This
helper reads the W2-exported jets/components; the conformal analytic reference
does not supply that mathematically different reference. Shared point/response
and assertion bodies are called, not copied. No new C4 test helper landed.
C1 responsible statement `do metric_field = 1, field_count` originally inside
a,b loops at73a12fe stationary_metric_mod:235; c22d0c3 moves it outside at:233.
The original product-rule accumulation order then reproduces exact bytes.

Commits: e9474e4 records C4 admission and G3, final completion commit records
G5/resources/cleanup. Earlier retained functionality remains 0a661ea,ed7b44f,
with C1 c22d0c3; derivations through075e7d2. Full log dd3bb06..HEAD is local.
No branch/push/second worktree, no owner-tree or local-panel edit.

Cleanup after final checks: removed build14964KiB,library1012KiB,generated EOS
2052KiB,TOV260KiB,tail132KiB,properties8KiB,velocity28KiB,Res364KiB;
total18820KiB (18.38MiB). Rebuild recipe above/CTest fixture reproduces them.
Kept cited evidence, staged Wolfram intermediates1776KiB (derive once), and
existing neutral mode files including exact-byte reference output.
Evidence135 files,2597216B,max751807B; no >1MB blob in dd3bb06..HEAD using
`git rev-list --objects dd3bb06..HEAD | cut -d' ' -f1 | git cat-file --batch-check | awk '$2=="blob" && $3>1000000'`.
Records each<=250lines; source/tests/Wolfram/Markdown span diff --check clean.
Whole-span diff --check flags whitespace in preserved raw logs and archived
patch context (including C4), not retained solver source; evidence unmodified.
Final source/tests identical df5cbfc; final working tree clean.
No rotating six/four-field mode, threshold, G4 bound, boundary sufficiency,
or rotating Eq85 identity verified. No new static convergence claim.
Reopen only with owner ruling changing admission/formulation; repeating this
pair costs a solve and changes no permitted decision. No extra run proposed.
