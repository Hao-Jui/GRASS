# Static quadrupolar tide — 2026-11-14

Accepted design and execution plan (base e87e283):
1. Preserve a Release base driver in build-base; every build/run uses the same
   uncommitted analysis_mod profile-path patch, removed before every commit.
2. Extract the common grid and band assembly/solve without changing neutral
   arithmetic. Extend the existing metric response with K and a static fluid
   branch; linearized_ricci remains unchanged. Extract the analysis_mod closed
   form preserving its operation order; TOV and analysis call that one body.
3. Add solve_static_tide and the exact exterior match. Background: direct sphere
   then converged rotation_solver, GR, r_ratio=1, SHOOT_FIX2_RP, Omega=0.
   Eight positive Gauss rays, m=2; EOS neutral_N1_K100; epsilon_bar=0.144384.
   tt+r-theta, h=K=0 at centre, h=sin(theta)^2 at outer vacuum node;
   r-theta closes K there. Fallback once: tt+rr, same outer closure.
4. Test 201 then 401, fixed EOS/density/rays, two vacuum matching nodes.
   G1 relative k2 error <=1e-3 versus 0.0738907404656207. G2 surface y relative
   errors <=3e-3 versus 0.8134693704969433 (tied) and 0.8659280276021700 (h,K).
   G3 matching-radius relative difference <=3e-4. Report all component RMS,
   angular deviation, band residual, resources, tied k2, moment_inertia y once.
5. G1-G3 pass: G5 neutral/physical ctest once plus one byte comparison of the
   relativistic mode against base; G6 full ctest once, no reference/tolerance
   edits. If converging G1 miss, 801 once; nonconvergence/G2 miss stops.
   Singular pair: one registered alternative, report both condition estimates.
   Byte mismatch stops at first differing line; two failed fixes stop.
6. Record evidence, newest-first HANDOFF, commit locally per step; no push,
   branch, second worktree, panel changes, network or installs.

Reuse search: rg for prepare_stationary_point, stationary_response,
linearized_ricci, solve_stationary_f_mode, field_jets, TOV, dgbtrf/dgbtrs;
rg -i for static/tidal/Love/exterior matching and Legendre operations in src,
tests, records and wolfram. Existing callers recorded in evidence/reuse.log.
Functions planned: prepare_stationary_grid (stationary_f_mode_mod:96-155),
solve_stationary_metric (same:195-267), solve_static_tide (same:38),
k2_from_surface_y (analysis_mod:306-310; existing duplicate sphere_mod:197-200),
match_static_tide_exterior (verify_static_tide_limit.wls:62; plgndr at
toolkit_mod:373 refuses exterior x>1 and provides no Q solution).
K tensor/static fluid extend stationary_response:191-287; geometry reused from
prepare_stationary_point:23. field_jets:532 is reused in place, never duplicated.
Test program test_static_tide reuses the test_tov_love setup:20-28.

Resource estimates: tidal <0.6 GiB, base/build <1 GiB, test suite ~1 GiB.
Serial builds -j 2; one BLAS/OpenMP thread; first tidal job /usr/bin/time -l.
Hard stop: RSS 10 GiB or any swap growth. Initial swap used 3525.50 MiB;
newest Jetsam report 2026-11-13-232837 (before this session).

Harness diagnosis: first test stopped before 401 at spin_workspace_mod:133;
radial_quad_weights retains its 201 allocation (allocate_workspace:47 only
allocates if absent; deallocate_workspace:106-123 retains quadrature weights).
Candidate field reallocation excluded: initialize_theory:226 calls
allocate_fields:265, which deallocates fields first. Test now explicitly clears
retained quadrature arrays between grids; no shared background code changed.
CTest also requires the final zero-failure summary because legacy STOP returns 0.
First job: tidal.log, 201 completed, 401 not reached; not a gate result.
Resources: 0.49 s wall, 0.24 s total CPU, 29,753,344 bytes peak RSS, zero swap growth.

## Verdict: stopped under branch (c), G2 outside its window

No numerical implementation accepted or landed. The complete tested prototype
is preserved in static_tide_evidence/prototype.diff; production sources and test
registration restored. Functions above exist only in that patch, not in HEAD.
No 801, G5, G6, alternative equation pair, symbolic run or independent derivation
audit performed. The tt+r-theta band systems were nonsingular: row-scaled
1-norm rcond 6.5831397e-7 (201), 3.2875525e-7 (401), estimated by D G B C O N.

Definitive command (one completed 201/401 instrument; exit 8):
`OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 bash records/neutral/static_tide_evidence/run_guard.sh records/neutral/static_tide_evidence/tidal_harness_fixed.log ctest --test-dir build -R '^test_static_tide$' -V`
Key output: `static_tide: 20 passed, 3 failed`; fixture setup passed. The first
aborted instrument is retained separately as tidal.log; its apparent CTest pass
was false because of the zero-status STOP, not an acceptance result.

| Gate | Measurement / outcome |
|---|---|
| G1 | 201 k2=.0783597264835573 (+6.04810%); 401 .0760745135897230 (+2.95541%), FAIL against 0.1%; observed error order 1.03312 |
| G2 | 401 y(h,K)=.862917936595419 (0.3476% low); tied .810375280296933 (0.3804% low), both FAIL against 0.3% |
| G3 | 401 second k2=.0760871324430784; relative difference 1.65875e-4, PASS against 3e-4 |
| G4 | Reported below and full 4x4 component RMS in definitive log:90-94 |
| G5 | Not run: branch (c) reached first; no byte-identity claim |
| G6 | Not run: branch (c); no integration-reference or tolerance change |

401 G4: angular max relative RMS deviations h=3.87486e-14, K=5.11203e-9;
band residual 1.52961e-14. Coordinate-scaled Einstein RMS diagonals (tt,rr,
theta-theta,phi-phi) = (1.08201e-11,.00700763,.00597727,.00597727).
Off diagonals: tr=t-theta=t-phi=0; r-theta=4.99737e-13,
r-phi=2.95504e-13, theta-phi=8.19908e-16; transpose entries in log.
201 diagonals = (2.80351e-12,.0143559,.0122251,.0122251), band 9.67373e-15;
angular h=1.51263e-14, K=1.74145e-9; all remaining components in log:70-73.

Surface y comparison (same model; sphere third TOV pass): TOV=.865993818177667;
201 h,K=.859791661266121, tied=.807240840626173; 401 as in G2.
Wolfram y_exact=.865928027602170, y_tied=.813469370496943.
moment_inertia once at 401: y=.872791593685866 (0.792625% high), report only.
Tied k2 using exact matching, report only: 201 (.0871592469690663,.0927171493997936),
401 (.0847823958064605,.0903308523788429). Background compactness:
201 .146108637501795; 401 .146123332675465 (reference .146068709454864).
Surface exterior-match vs shared closed form passed at C=.125,.150,.175;
invalid mass, horizon, interior match, NaN, node indices and rotation refused.

| Resource / /usr/bin/time -l command (logs in evidence directory) | Wall s | CPU user+sys s | Peak RSS bytes |
|---|---:|---:|---:|
| cmake --build build-base -j 2 --target physical_f_mode_driver; build_base.log | 10.61 | 18.61 | 217120768 |
| cmake --build build -j 2; build.log | 21.29 | 42.21 | 196837376 |
| harness-only rebuild; build_harness.log | .98 | 1.23 | 71680000 |
| aborted instrument; tidal.log | .49 | .24 | 29753344 |
| completed instrument; tidal_harness_fixed.log | .65 | .48 | 70221824 |

All recorded jobs: zero swap growth; initial/final used swap 3525.50 MiB.
The completed instrument's guard observed process-tree peak 81376 KiB.
No wall-time tuning or extra sweep. No alternative-pair condition estimate
exists because branch (d) was not reached.

Proposed ruling: reject this discretization at the registered bars. The data
show one error decrease at approximately first order, not the smooth stencil's
sixth order (ope_eq_mod:193-195). Surface/stencil treatment and background error
are candidate causes, not diagnosed causes. Falsifier for rejection: a completed
registered test passing G1-G3; checked, failed. Reopen only with authority for a
surface/background diagnosis. Another factor-two refinement would project a
~1.5% k2 error at this observed order (assumption), still ~15 times the bar; no 801 run buys
acceptance, and G2 failure already mandates stopping.

Reproduce only after renewed authorization, from this tree:
`git apply records/neutral/static_tide_evidence/prototype.diff`
`git apply records/neutral/static_tide_evidence/profile_path.diff`
`cmake -B build -DCMAKE_BUILD_TYPE=Release` then `cmake --build build -j 2`;
run the definitive command above. Remove path patch before any commit.
The archive patch is checked with `git apply --check` against restored sources.
Cleanup after recording: removed this lane's build/ (14696 KiB), build-base/
(5484 KiB), and bin/libgrass.a (988 KiB); rebuild recipe above.

## Continuation 2 — accepted diagnosis, 2026-11-14

Plan before edits: preserve a base driver for the conditional identity check;
reapply prototype and path-only scratch patch; expose the solved profiles and
reuse the exact exterior pair for vacuum fitting. Once each at 201/401/801:
record every vacuum-node h defect, nested interior y differences, one-sided
surface y, vacuum-extrapolated y, and subcell position. Test one cause switch
at a time, cheapest first, stopping when an order above one identifies the
cause. Tidal-only cure permits the registered gates; a shared-arithmetic cure
requires stopping. Append at most 100 continuation lines; commit per step.

Step 1: `.../run_guard.sh .../localise.log build/tests/test_static_tide diagnose`
(one thread); three grids once. Every vacuum node and every available nested
201-grid node (centre through s=.7; exterior beyond i_out is unsolved) is in
localise.log. y(R-) uses deriv_s_and_ss_1d on interior nodes only, then interp;
y(R+) is the exact pair fitted at the outermost matched node (s=.65).
| SDIV | k2(s=.6) | y reported | y(R-) | y(R+) | y+ minus y- | max vacuum h defect |
|---|---:|---:|---:|---:|---:|---:|
|201|.07835972648|.8597916613|.8665436902|.7970595022|-.0694841880|4.68213e-5|
|401|.07607451359|.8629179366|.8662952036|.8316925328|-.0346026708|4.44901e-5|
|801|.07495191636|.8645102130|.8661990865|.8489285936|-.0172704929|4.39626e-5|
Exact y=.8659280276; y- errors =(+.000615663,+.000367176,+.000271059),
y+ errors =(-.0688685254,-.0342354948,-.0169994340). Surface is 1e-7,
2e-7,4e-7 of a cell above inner nodes 101,201,401 respectively.
Nested y differences 201-401 / 401-801: at R/R*=.47635 9.617e-6/2.401e-6;
.91980 7.706e-5/1.933e-5; .98334 6.631e-4/8.976e-5;
R  -.0031263/-.0015923; 1.017 -.0395928/-.0160102. Interior differences
are small and roughly second order; the first-order defect starts at R.
Step 2 candidates: A finite tt fluid-source jump at the nearly aligned surface
node; B cross-surface background jets; C radius/mass/y evaluation. First switch:
half-weight only the surface-node de=dp/cs2 term by doubling cs2 there; do not
change derivatives, background, matching or inputs. This distinguishes the
source's endpoint weight from B/C, whose arithmetic remains identical.
Resources step1: .79 s wall, .62 s CPU, 131629056 bytes RSS; zero swap growth.
Base relativistic fixture passed (mode file retained untracked for G5).
Step 2: `.../run_guard.sh .../source_average.log build/tests/test_static_tide diagnose surface-average`.
Only cs2 at the aligned surface node was doubled: the de source was halved.
k2 = .0738802973351/.0738519332610/.0738448883316; successive-difference
order 2.00941. Vacuum y(R+) = .8656236694/.8659873587/.8660775981;
successive-difference order 2.01088. Thus stop the cause switches here.
Cause: solve_static_tide:548-557 samples full interior (e+p)/cs2 at s=.5-5e-10;
stationary_metric_mod:312-313 converts it to de, while the centred stencil
(ope_eq_mod:272-275) straddles its finite jump. Half endpoint weight removes
the O(DS) contribution, without changing background jets or matching (B/C).
The raw derivative at the jump remains contaminated; production surface-y
extraction must use interior-only stencils away from the source endpoint.
Branch (i): tidal-only weighting/extraction; neutral arithmetic remains fixed.
Neutral also uses that centred stencil: prepare_stationary_grid:466-472,
called from solve_stationary_f_mode:108-109; assembly uses Dr/Drr:746-748.
No neutral diagnostic run requested or performed. Switch run .79 s wall,
.63 s CPU, 134873088 bytes RSS, zero swap growth (exact resource line in log).

Step 3(i): explicit density_response_weight on static points (default half at
aligned R), neutral de arithmetic unchanged; surface y extrapolated with interp
from interior derivative samples spaced four nodes, ending four nodes inside R.
`.../run_guard.sh .../cure_gates.log ctest --test-dir build -R '^test_static_tide$' -V`:
`static_tide: 23 passed, 0 failed`. 201/401 absolute reference errors increase
once (.000141332/.000525197); reference-error order -1.89377, distinct from
the three-grid successive-difference order above. No background-floor tuning.
| Gate | Corrected 401 measurement | Verdict |
|---|---|---|
|G1|k2=.0738519332610, relative -.000525197 (201 .0738802973351)|PASS <=.001|
|G2|y=.866171798982, tied=.813627237331; relative .000281515/.000194066|PASS <=.003 both|
|G3|second k2=.0738645223715; relative difference .000170464|PASS <=.0003|
|G4|h/K angular 3.953e-14/7.274e-9; band 1.517e-14; rcond 3.288e-7|report|
|G5|13/13 ctest pass; byte comparison fails, line 5 char 287|STOP|
|G6|not run after G5 failure|unverified|
G4 Einstein RMS diagonals =1.096e-11,1.817e-4,7.244e-4,7.244e-4;
r-theta 4.830e-13, r-phi 2.730e-13, theta-phi 8.127e-16; time-space zero.
Full components and tied k2 in cure_gates.log; moment_inertia report unchanged.
G5 command: `.../run_guard.sh .../neutral_identity.log ctest --test-dir build -R 'neutral|physical_f_mode' --output-on-failure`;
`100% tests passed, 0 tests failed out of 13`. Single comparison:
`cmp Cont/neutral_relativistic.base.dat Cont/neutral_relativistic.dat` ->
`differ: char 287, line 5`; first coefficient 41.55566461385484 vs
41.55566461447005. Full line and SHA256 in mode_identity.log. Background header
identical; cause of the neutral last-digit change unverified. No repair attempted.
Production/test sources restored to e87e283; numerical functions landed: NONE.
Complete cure/instrument archived in diagnosed_prototype.diff (apply-check passes).
Extra functions in archive: static_tide_exterior_pair, extracted from existing
match_static_tide_exterior:647-667; diagnose_static_tide (test:152), profile fit
using that pair plus existing interp/deriv_s_and_ss_1d. Search/call sites in
continuation_reuse.log; earlier five functions/search/nearest bodies above.
Independent source audit in independent_audit.md; fallback diagnostic weight
edge remains unfixed after STOP; fallback, arbitrary even grids unverified.
| Continuation resources (log) | wall s | total CPU s | RSS bytes |
|---|---:|---:|---:|
|base build / full build|10.04 / 20.92|17.54 / 41.64|215957504 / 198377472|
|cure build / G1-G3|8.15 / .68|16.78 / .42|200949760 / 64143360|
|G5 suite|41.34|40.10|846823424|
All guards: no swap growth; used swap decreased 3509.5 ->3501.5 MiB.
Modes saved as neutral_relativistic.{base,candidate}.zst; zstd -T1 -10,
MD5 round trips verified: 1aa93a23cb912ee25b15b9dc7aa37c8a / d7a53b95a669a8ae4263a2a42d6e21e9.
Cleanup: removed owned build 14672 KiB, build-base 5564 KiB, bin/libgrass.a
992 KiB and 15956 KiB runtime outputs after archiving modes. No jobs remain.
Reopen only with authority to diagnose the neutral byte-identity failure;
no additional tidal resolution changes that mandatory STOP. G6, integration
regressions and bitwise Love2 remain unverified; no references/tolerances changed.
Reuse follow-up (no edit after STOP): diagnostic fit repeats the matcher's b/a
ratio; parameterise that operation before any future numerical landing.

## Continuation 3 — accepted byte-identity diagnosis, 2026-11-14

Plan before edits: once check two base runs against each other and retained
base; then one build/run per state: shared extraction only, plus neutral-default
weight member, full prototype. Bisect the first differing state to a statement;
restore base order inside the shared routine, or stop under branch (ii).
After identity: carry fallback weight, share b/a fit, refuse off-node surfaces;
G1-G3, G5, G6 unchanged; local commits, record <=80 added lines. Estimates:
-j2 build <.5 GiB, relativistic fixture <.9 GiB, tidal <.6 GiB; one thread.
Guard every job; initial swap 3501.5 MiB, newest Jetsam still Nov 13 23:28.

Outcome: branch (i), solver landed as c7d5b71; previous G5 STOP superseded.
Base built once; two fixture runs and retained base byte-identical (c3_base_cmp.log).
States a/b/c: a first differs line 5 char 287; b identical to a; c differs
from base line 5 and from a line 8. No neutral weight multiplication executes.
Allocatable jet_map switch leaves c identical; grid-only extraction with base
assembly produces a exactly. This excludes assembly sums and the weight member.
Bit comparison: radial arrays identical; Dt/Dtt differ in 548/551 entries,
max 1.3500e-12/1.1835e-10; background jets differ in 64156 entries, max 1.0323e-10.
Cause 1: sn=sqrt(1-mu**2), base stationary_f_mode_mod:107, now :454.
Generated base fmsub+fsqrt became fmul+fsub+fsqrt after extraction (rounded mu²
reuse). Original result%mu statements alone did not cure it; VOLATILE grid
owner at :433 restores base fusion and grid-only byte identity. Evidence:
c3_array_comparison.log, c3_rounding_asm.log; no shared stencil changed.
Full prototype then differs only at line 10 char 1410 (Einstein diagnostics).
Cause 2: stationary_response local metric_field=h_field copy (prototype :216).
Removing its field-selection block alone restores bytes; retaining K selection
with an alias, src/neutral/nonaxisymmetric/stationary_metric_mod.f90:219-249,
also restores all bytes. Original h_field product statements remain one body.
Falsifier checked: full shared assembly plus both corrections, G5 cmp exit 0,
SHA256 05910cbc6079107e088eb65c567fdaa1b885c3fc820895d612e8ac1a767b4b0b.
One harness build failure: duplicated PUBLIC declaration in state a; removed
before its sole fixture run. Commands/switches: static_tide_evidence/c3_commands.md.
G1-G4: cmake --build build -j 2; ctest --test-dir build -R '^test_static_tide$' -V
=> static_tide: 26 passed, 0 failed (c3_tidal_gates.log); Release, one thread.
G1 SDIV 201/401 k2=.0738802973350683/.0738519332610004; reference errors
-1.4133206e-4/-5.2519713e-4, both pass 1e-3. Observed reference-error order
-1.89377026: error increased once; no claim of convergence toward the reference.
G2 401 y(h,K)=.866171798983102, tied=.813627237328418; relative errors
+2.8151e-4/+1.9407e-4, both pass 3e-3. G3 second k2=.0738645223715562,
relative matching-radius difference 1.70464e-4 passes 3e-4. No 801 run required.
G4 401 angular h/K=4.8170e-14/5.3424e-9; band residual=1.38793e-14;
rcond=3.28755e-7. Coordinate-scaled Einstein RMS rows (all components):
1: 1.12725e-11, 0, 0, 0
2: 0, 1.81679e-4, 4.43904e-13, 2.69016e-13
3: 0, 4.43888e-13, 7.24367e-4, 7.97630e-16
4: 0, 2.68975e-13, 9.26736e-16, 7.24367e-4
Report-only moment_inertia y=.872791593686; no optimisation of these channels.
G5: ctest --test-dir build -R 'neutral|physical_f_mode' --output-on-failure
=> 13/13 pass; cmp Cont/neutral_retained_base.dat Cont/neutral_relativistic.dat
=> exit 0 (c3_neutral_gates.log, c3_cmp_neutral_gates.log); no reference edits.
G6: ctest --test-dir build --output-on-failure => 38/38 pass, once at end
(c3_full_gates.log). Love2 base expression: 288 scalar cases bit-identical;
linearized_ricci textual cmp exit 0 (c3_love_bits.log, c3_ricci_cmp.log).
Resources (/usr/bin/time -l, c3_resources.tsv lists every guarded job):
job | wall s | total CPU s | peak RSS bytes
tidal gates | .62 | .42 | 67239936
neutral suite | 39.79 | 39.15 | 848101376
full suite | 45.22 | 43.13 | 847429632
All guards: no swap growth (3501.50 MiB), peak process tree 844240 KiB <10 GiB.
Accepted edge fixes: fallback carries surface_source_weight (test :93);
shared match response_ratio used in diagnostic (:173); half-weight nodal
assumption stated at solver :535, off-node status/message refusal asserted.
Functions landed: prepare_stationary_grid (:428), solve_stationary_metric (:701),
solve_static_tide (:506), match_static_tide_exterior (:666),
static_tide_exterior_pair (:689), all stationary_f_mode_mod; k2_from_surface_y
(sphere_mod:5); test-internal diagnose_static_tide (:162). Searches and nearest
existing bodies: c3_commands.md reuse table and c3_reuse.log; no duplicate assembly,
Ricci or closed-form body. dgbcon is only a binding to existing LAPACK.
Limits: byte identity checked for the requested relativistic fixture/compiler;
fallback pair not exercised; no new symbolic run, rotation/crust/l!=2 tests.
The reference-error trend/background floor remains unattributed; no extra sweep.
Cleanup: removed owned build/build-base 21568/5572 KiB and named disposable
outputs (Cont 61348->3404 KiB, Res 364->0); canonical retained base and existing
compressed archives kept. Broad cleanup was rejected by automatic review for
including the retained base; the narrower explicit file list succeeded.
Final mode SHA still base; no test/grass children, tracked panel or path patch
change. Rebuild: c3_commands.md; blob scan >1 MB has no hits (c3_cleanup.log).
