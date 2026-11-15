# Continuation 3: paper pairing, 2026-11-15

Continuation4 clarification: every Eq85-on value below is **paper approximation
Eq. 85**. Historical `k2` columns then mean admission matching coefficients,
never Love numbers. Current admission decision: six_field_continuation4.md.

Released instructions read in full at06:02:43UTC; three-hour budget ends09:02UTC.
Tree df5cbfc detached, clean. Static B remains tidal default. P is comparison,
not a third C2 candidate. No retry of rejected rotating B.

Plan before edits:
1. Verify compactified-coordinate Eq85 rewrite in Wolfram (600s,file cap6GiB,
   estimate<0.3GiB); reuse staged W2 principal coefficients. Eq85 static only,
   off for P201/401, then on ONCE at401. Do not substitute paper equations.
2. Extend common solve_stationary_metric selection for P(tt,thth,rr), with
   backward k_s/Delta_s in rr only, k centrezero/openouter. Existing seven-point
   stencils for all other radial derivatives and existing Gauss matrices.
   Static h outer tidal amplitude, p outer matched by existing rtheta row;
   k outer unknown with marched rr row, no k outer datum. Independent h,p,k.
3. Reuse C2i diagnostic dgbmv action to insert landed h,K into P, reporting same
   bulk/surface/outer-interior/outer row table, both201/401. No second assembly.
   Static output k2/error,y_surface,k+h,angular h/2p,16RMS,rcond.
4. Two bars: tidal1e-3 unchanged; dispatcher rotating-admission1e-2 at401 with
   |error401|<|error201|. If neither admits P, stop after the prescribed switch.
5. If admitted: mixed-order boundary count from W4/W5 before one201x12,N1,.3,m3
   condition test. If<1e-12, only one four-field(h,p,k,L) variant with
   rows(tt,thth,rr,tr),M=a=0. If both fail, stop with estimates and count.
   If condition passes, existing projection/overlap/enrichment acceptance and
   T3/G4, selector, G3 identity and G5. No other set/grid/bar variant.

Reuse searches: `rg -n 'backward|one.sided|first.order|march' src
records/neutral/six_field_evidence/*diff`; nearest seven-point derivative body
src/core/ope_eq_mod.f90:198, shared field_jets:878 and common band assembly:732.
Archived t2_failed_assembly.diff has a physical-r backward difference, which is
not Eq82's backward-s derivative: extend the common jet map with the explicitly
requested compactified chain instead of reviving that different formula.
Euler LU, stationary_response:181, linearized_ricci, prepare_stationary_grid:429,
energy_projection_mod and f_mode_continuation_mod are reused. No production
callable planned. Static test extends existing driver/reporting helpers.
Independent read-only reviewers audit P boundary count and Eq85/static rows.

Resources before dispatch: swap3501.50MiB, no Jetsam log found. Build estimate
<2GiB,two compiler processes, shared PID lock; all numerical jobs one thread.
Static401 n~6720,B167, estimate<.10GiB; new static class measured with existing
/usr/bin/time -l RSS/swap guard. No predicted>8GiB job will run.

Eq85 identity PASS (c3_eq85_chain.log), rr c_h,rr=-1 and c_p,rr=-2.
Correct switched coefficients(-c,0), first derivative additions2c J_s each;
stationary_response and true-jet tensor residuals remain unchanged.
Static P square n=[3(ns-2)+2]nmu; outer p,k unknown, rtheta/rr rows.

First P201off c3_p_201_original.log reaches rcond1.199001999305793e-15,
below existing64epsilon refusal. No k2/profile/true-tensor RMS is produced.
Candidates: assembly/index/Jacobian error versus unstable marched rr block.
Discriminator: assembled reference rows versus direct mixed jets agree
max(tt,thth,rr)=(3.05e-12,1.70e-12,3.84e-11); this excludes a large action
error on that reference, not all operator errors. Same-reference rr RMS
collocated/marched bulk .006234/.950886, surface .004448/.072392,
last6interior4.03e-8/.111224,outer3.91e-5/.115966. Marching has not improved
this local consistency residual. This does not alone establish the cause.
51centiseconds wall,59441152B RSS,no swap growth.

The existing test driver's unconditional abort after a rejected solve
(test_static_tide after STATIC_BAND) prevented the prescribed401/switch report.
Harness correction: print unavailable diagnostics on failure; paper-401 argument
runs only the required remaining grid, avoiding a redundant201 repeat.
No refusal threshold, equation, input or bar changed. Original failure kept.

## Prescribed static results and branch

Commands (one thread, time/RSS/swap via existing run_guard.sh):
`build/tests/test_static_tide paper` (201 before original harness abort),
`build/tests/test_static_tide paper-401` (remaining401 only),
`build/tests/test_static_tide paper-eq85` (401,ONCE).
Logs c3_p_201_original.log,c3_p_401.log,c3_p_eq85.log. The first log was
renamed from c3_p_static.log; identical duplicate removed.

|SDIV|Eq85|rcond|k2 first/second match|relative error|y_surface|
|---:|---|---:|---|---:|---:|
|201|off|1.199001999305793e-15|unavailable|unavailable|unavailable|
|401|off|4.896115094524868e-23|unavailable|unavailable|unavailable|
|401|on,once|1.109993250552745e-7|.07328032360665622/.07280244277666870|-.008261073784319395|.8756995912825443|

For off201/401, existing `rcond<64*epsilon` guard in solve_stationary_metric
rejects before dgbtrs; k2,k+h,angular deviations and16 tensor RMS do not exist.
Do not fabricate them or lower the guard to obtain a nominal accuracy result.
Independent source audit found no obvious index/sign/Jacobian/bandwidth error;
the physical-reference action check cannot exclude errors proportional to k+h.
This is failure of this assembled scheme's conditioning, not a proved cause
or a refutation of continuum equations. No extra equation/stencil/row variant.

Eq85-on401: max|k+h|/max|h|=.04382191941944035;
angular deviations h=.0001105213244424558,2p=.03673932064978346;
band residual9.693029651371422e-15. Actual16 true-Einstein RMS (normal jets,
not the approximated Eq85 rr operator), in t,r,theta,phi row order:

| |t|r|theta|phi|
|---|---:|---:|---:|---:|
|t|1.124755229070298e-11|0|0|0|
|r|0|.3205902460055669|.05903788285067661|.1169277036178997|
|theta|0|.05903788285067657|1.338891602854759e-11|.1028294421457379|
|phi|0|.1169277036178999|.1028294421457378|.2475934942948189|

Change in k2 or k+h from off to on is UNAVAILABLE because off was rejected.
Measured effect on conditioning is reported above; no claim of a k2 delta.
The Eq85-on residual demonstrates that tiny solved-band residual does not
imply small residual of the unapproximated rr equation.

Two bars, separately: tidal1e-3 FAIL for the only produced P value
(.008261> .001,8.26x bar); offP accuracy not evaluable. Dispatcher neutral
admission1e-2 has a numeric401 part and a two-grid decreasing-error part.
The on401 value meets the numeric1e-2 part alone; no201on value exists or is
authorised (switch once), and off201/401 have no accuracy results. Admission
is NOT established; Eq85 is static-only and cannot silently define rotating P.
Thus P is not admitted and the registered P-failure STOP applies. No rotating
factor test, reduced four-field variant, T3/G4, selector or G5 is entered.
Static B remains selected: k2=.07385193326094283,relative-.000525197128,
rcond5.447500535911092e-7 from ed7b44f/C2. No B numerical rerun.

## Same-reference row table

Full every-row data c3_p_rows_201.tsv (3352 rows),c3_p_rows_401.tsv (6712).
Components1=tt,2=theta-theta interior/rtheta outer,3=rr marched, all units as
C2i; componentwise backward error uses |A||x|+|b|. Zone1 bulk excludes near
surface and last6interior; zone2 |r/re-1|<.03; zone3 last6interior; zone4outer.
The following rr RMS isolates ONLY changing its k_r discretisation on the
same landed h,p=K/2,k=-h reference, not the solved candidate's fields:

|SDIV|zone|rr collocated RMS|rr marched RMS|max marched backward error|
|---:|---|---:|---:|---:|
|201|bulk|.006233982366555598|.9508862309903852|.009561635881891671|
|201|surface|.004447870601289785|.07239159216852251|1.646492675476780e-6|
|201|last6interior|4.034367861770550e-8|.1112235660045188|3.501059088446699e-6|
|201|outer|.00003909575923012211|.1159664054019132|2.040949552791172e-7|
|401|bulk|.001283101710123792|.6583733009668012|.009529707412485150|
|401|surface|.001528994623957746|.03824467673295986|2.337860311864769e-7|
|401|last6interior|1.400806485851366e-9|.05737344084973445|4.597247446987833e-7|
|401|outer|1.467784800337337e-6|.05866529155414194|2.445580352439000e-8|

401 tt RMS bulk/surface=(6.28e-12,1.04e-11),theta-theta=(4.21e-5,6.61e-4);
outer rtheta2.39e-12. Max direct mixed-jets/band differences at401:
(1.40e-11,7.44e-12,2.28e-10). Marching enlarges the reference rr residual
in every reported zone; it does not cure the C2i rr consistency defect.
Both pairing and boundary/rr scheme differ between candidate solutions, so
this alone does not establish why any complete system failed.

## Written rotating boundary count (not assembled)

Allowed written count from verified W4 self-orders
(verify_six_field_principal.wls:24-30), W5 smooth-axis/parity factors
(verify_six_field_boundary.wls:51-60), and paper pp21-22 boundary prescription.
Independent reviewer design_refutation checked this count. h,p have radial
second self parts; k radialfirst plus angularsecond; M radialsecond; L,a
angularsecond with angular endpoint data, no independent outer radial datum.
Self-order radial-data tally2+2+1+2=7 is conditional on the coupled angular
block; not a full Fredholm/continuum uniqueness proof.

|field|centre|axis/equator|outer|
|---|---|---|---|
|h,p|regular zero|sin^m,even;equator derivativezero|decay zero|
|k|regular zero|sin^m,even|unknown; marched rr|
|L|smooth zero,not extra free radial data|sin^m,even|unknown; tr|
|M|regular zero|sin^(m+2)cos(theta),odd;equatorzero|decay zero|
|a|smooth zero,not extra free radial data|sin^(m+2),even|unknown; rphi|

All6 fields interior2..ns-1; append outerk,L,a; impose outerrr,tr,rphi.
Thus n=[6(ns-2)+3]nmu=14364 at201x12, equal number of rows. Include outer
rows when determining7point reach6; conservative half-band42nmu-1=503.
Four-field branch, if ever admitted: h,p,k,L,outerk,L,rows(tt,thth,rr,tr)
plus outerrr,tr; n=[4(ns-2)+2]nmu=9576. M=a=0. No independent L/a outerzero.
These counts establish discrete squareness only; measured conditioning would
still be required. Here no such job is authorised by the failed admission.
Necessary W5 asymptotics are not exact finite-R Dirichlet boundary data.

## Stop, reuse and remaining limits

Rejected P Fortran/test extension archived c3_rejected_p.diff, apply to df5cbfc
(or075e7d2; production files identical), build via build_release.sh,
regenerate neutral_polytrope_table fixture. `paper` now reports both grids
even when rejected; `paper-eq85` runs the single prescribed401on comparison.
Retained production/test tree restored to df5cbfc; static B and C1 unchanged.
No new Fortran function landed; archived report_reference_rows is the C2i
body restored/adapted from c2_complete_diagnostic.diff:563, not second assembly.
New Wolfram helper rr[fs,fss] verifies the compactified derivative chain;
nearest numerical owner prepare_stationary_grid:478-480, different coordinate
map from six_field_static_pullback.wl (isotropic-to-areal). Common derivative,
band/Euler/Ricci and projection owners stayed unchanged after archival.

Paper discrepancies retained: Eq91 two omega terms,Eq24 Euler coefficient,
Sec5rtheta vsSec6rphi,independentM/a smooth-axis powers; p21 wrongly names
rr andtheta-theta as elliptic instead of tt andtheta-theta. Candidate P now
TESTED/rejected with requested existing7point derivatives. The paper's Eq83
uses doubled radial spacing in rr, and Eq84 uses backward mixed derivatives;
neither is in this owner-ordered existing-discretisation trial. No claim of
reproducing the complete paper finite-difference scheme. Real characteristic
rays of the coupled scalar symbol remain recorded; marching did not establish
usable conditioning for the tested P systems.

Falsifier of the stopping verdict: an Eq85-off401 accepted solve with error<=
.01 and error below an accepted201 result. Not observed: both rejected by the
unchanged guard. Unverified: Poff k2/profile/RMS, off/on deltas, any error trend,
full rotating boundary sufficiency, rotating P/four-field condition estimates,
T3/G4/G5. No extraP variant, no new bar, no resolution or parameter sweep.

|job|wall seconds|CPU seconds|max RSS bytes|swap growth|
|---|---:|---:|---:|---|
|first Release build,-j2|22.67|43.38|213811200;tree446160KiB|none|
|201off+reference rows|.51|.40|59441152|none|
|401off+reference rows|.94|.77|108871680|none|
|401on once|.38|.37|70762496|none|

Gates: GW retained PASS plus Eq85-chain PASS; G1 retained1.575e-14;
G2 B retainedPASS,Poff unavailable/PonFAIL; new neutral admission NOT MET;
rotating condition/four-field/G4/G5 NOT RUN. G3 focused suite previously14/14
PASS, not repeated on this stop branch; existing mode file still md5
1aa93a23cb912ee25b15b9dc7aa37c8a after static jobs. C1 statement unchanged:
stationary_metric_mod:233 outer metric_field loop, formerly73a12fe:235 inner.

Cleanup after archival: build14948KiB,library1020KiB,generatedEOS1068KiB,
rawTOV/tail520KiB removed,17.14MiB total. Ignored stage retained derive-once;
known-good neutral mode files retained. No remaining Wolfram/test/physical-mode
process; local ignored panel unchanged md5 328c152b891408b72dde688b5b092c63.
Evidence128files/2537892B,none>1MB. Local commits only,HEAD detached,
no branch/push/secondworktree/network/install or other-tree write.
Independent final admission review confirms STOP: both parts of the released
neutral bar are required; a single static-on401 value cannot admit rotating P.
`git diff --exit-code df5cbfc -- src tests` exits0 after archival: the retained
Fortran/test tree is byte-identical to the previously verified green tree.
Base-span blob scan using rev-list objects ->cut hashes->cat-file found no
blob>1MB. Raw log/patch whitespace kept verbatim; code/docs identity check passes.
Commits:075e7d2 Eq85 identity, then the static-P rejection evidence commit.
