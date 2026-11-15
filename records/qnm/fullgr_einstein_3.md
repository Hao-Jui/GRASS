# Lane E stop, derivative orders, and resources — 2026-11-15

Continuation of [the equation system](fullgr_einstein_2.md).

Historical record through commit `196f41f`. Continuation 2 owner ruling
supersedes the proposed E4 resumption and E35 refusal below: E4 remains
DEFERRED / UNVERIFIED, reopening only if E3 fails or a later implementation
disagrees with a spherical general-m reference. E3/E5 and current resources
are recorded in [continuation 2](fullgr_einstein_4.md).

## E4 — wall STOP; no mathematical verdict

Command:
`/usr/bin/time -l /Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 4 wolfram/egal_fullgr_einstein.wl E4`.
PID58774. Only `E_INPUT_VELOCITY=InputForm[0]` printed; **no E4 residual**.
Stopped at the registered1200s allowance, using `kill -TERM 58774` followed
by `kill -KILL 58774` when TERM did not stop it promptly. Only this lane's
owned PID was signalled. Final wrapper exit137; wall1218.91s, reported
CPU1237.84s, sampled tree peak577MiB, time maximum RSS609173504B,0 swaps.
The18.91s overrun includes delayed termination; it is recorded as a budget
overrun, not a pass. The script now has an explicit1200s `TimeConstrained`
around each parity block; that revised timeout path has not been rerun.

The attempted check parameterises the existing polar/axial comparison for
generic l>=2 and m: `Y''=-cot(theta)Y'-(l(l+1)-m² csc²(theta))Y`, the polar
phi displacement, and both axial angular-vector components. It uses the
same TOV known answer and same metric operator, not another geometry engine.
No exact check completed, so neither this general-m extension nor its axial
block is verified. The m=0 reference remains `m0_general_omega_limits.md:77–127`;
it does not establish this attempt's general-m equivalence.

Cause UNRESOLVED. Candidates: expression growth in the substituted polar
matrix; a held-source/pullback defect leaving unsuitable expressions.
No phase-level progress data were emitted, so the exact expensive call has
not been isolated. Possible locations are the imported matrix simplification
at `egal_m0_general_omega.wl:82` and the stress comparison through that same
body (`egal_fullgr_einstein.wl:146`). No physical equation was changed.

Proposed ruling: resume E4 only with the same cached-source geometry and
componentwise spherical comparison, keeping radial amplitudes independent
until angular reduction. First cheap observation: input-head/jet completeness
and expression size immediately before each imported simplification; then
exact component residuals. This changes the decision whether E3 may be trusted.
No new potential, resolution, background sample, gauge or geometry engine.
Cost evidence: the current matrix route spent1200s without a residual; the
replacement cost is UNMEASURED, not promised. Reopen only to complete the
required general-m known answer, not to repeat the already-settled m=0 ODEs.

E3 and E5 **not run**. Their source is implemented but untested. The identities
in `_2.md` remain targets, not results; no general-m Bianchi, coupled
conservation identity, equation-dependency verdict or mutation rejection is
claimed. A new driver guard refuses E35 unless E4 has written its pass marker
into the temporary operator cache. This prevents accidental use of E3 after
the STOP. Singular loci remain lane B's task; no alternative reduction was tried.

## E6 — derivative orders, report only

Command:
`/usr/bin/time -l /Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 4 wolfram/egal_fullgr_einstein.wl E6`.
PID74405, exit0; wall2.03s, reported CPU0.08s, time maximum RSS93978624B,
watchdog0MiB (kernel shorter than its sampling interval),0 swaps.
`E6_ROW` printed exactly the following maximum meridional derivative orders.
No field equations, gauge, or symbol were used to optimise these orders.
Here a dash means the field is absent; generic unrestricted background/fields
are intended, so special limits may lower orders.

| row | delta G: h | delta T: h | delta T: dV | full row: h,dV |
|---|---:|---:|---:|---|
|tt|2|1|1|2,1|
|tr|2|1|1|2,1|
|t theta|2|1|1|2,1|
|t phi|2|1|1|2,1|
|rr|2|0|0|2,0|
|r theta|2|0|—|2,—|
|r phi|2|1|1|2,1|
|theta theta|2|0|0|2,0|
|theta phi|2|1|1|2,1|
|phi phi|2|1|1|2,1|

This is inspection of the generated operator, not a principal-symbol or rank
claim. IL10 carries first derivatives of h. From the displayed IL30–32,
the scalar row has at most second derivatives of both dV and h; its mixed
order structure is cited from the verified IL record, not recomputed here.
Exterior: all ten metric rows have h order2 and no dV.

## Results and contract status

| Step | Verdict | Residual or limitation |
|---|---|---|
|E1|PASS requested regression|64 connection zeros;10 Einstein zeros at m=0 with convention map|
|E2|PASS direct variation|10 stress zeros; normalization0; Q inverse cited, not re-proved|
|E4|STOP / UNVERIFIED|1200s attempt; no residual; general-m spherical equivalence unverified|
|E3|UNVERIFIED / not run|off-shell and coupled identities, dependencies/count pending|
|E5|UNVERIFIED / not run|no measured mutation counterterm|
|E6|REPORTED|ten derivative-order rows above; no symbol claim|

Confirmed contract items: eleven interior fields `(h_ab,dV)` and ten exterior
metric fields as the specified variable set; Fourier sign/convention map;
covariant stress coupling of IL27–29 and11; arbitrary differential rotation
retained in construction. No contract equation was refuted or replaced.
UNTESTED: general-m spherical known answer, Bianchi/conservation identity,
formal identity count, any inference that selected Einstein rows may be
dropped. A count alone proves neither solvability nor ellipticity.
`ASSUMED (lane G)`: gauge additions `K_ab[C]`, enforcement and residual gauge.
`ASSUMED (lane B)`: singular-patch extensions and boundary/matching data.
Neither assumption enters the verified E1/E2 algebra.

## Functions and ownership

Only three new proof wrappers; no production function:
- `sourceBranch`, script:22 — held named Switch branch selection; nearest
  existing held source selection `egal_m0_general_omega.wl:27`.
- `ilObject`, script:27 — parameterises that same selector's inventory;
  nearest existing body again m=0:27; no second assignment selector.
- `fourierEinstein`, script:42 — parameterises the existing stage's metric
  chart and Fourier phase; nearest existing body m=0:87–115.

The search commands and nearest stress, inverse and geometry bodies are in
`fullgr_einstein.md:32–48`. Imported unchanged helpers (`exact`, `grad`, `div`,
`sphericalSetup`, `sphericalTensor`, `restReduce`) are not new bodies. E35 and
the revised E4 completion path remain untested; do not treat the script's
presence as verification. No shared script, HANDOFF, branch or worktree changed.

## Final refusal, resources, and cleanup

Same E35 command as the driver documentation, with the incomplete cache:
`/usr/bin/time -l /Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 4 wolfram/egal_fullgr_einstein.wl E35`.
PID75436, expected exit2: `E35=REFUSE E4_UNVERIFIED`. Wall2.03s, reported
CPU1.02s, time maximum RSS189005824B, watchdog0MiB,0 swaps. This is a refusal
test only: neither E3 nor E5 code executed. Refusal falsifier (reaching an E3
identity BEGIN/output with E4 unverified) checked and absent.

| invocation | kernel PID | wall s | time CPU s | sampled tree peak MiB | time maximum RSS B |
|---|---:|---:|---:|---:|---:|
|E12 invalid import|57119|2.03|0.08|0*|93782016|
|import guard diagnosis|57316|2.02|0.07|0*|93831168|
|E12 missing bg prerequisite|57444|4.05|0.09|203|93782016|
|E12 corrected PASS|57575|8.09|7.69|189|190300160|
|E4 wall STOP|58774|1218.91|1237.84|577|609173504|
|E6 report|74405|2.03|0.08|0*|93978624|
|E35 expected refusal|75436|2.03|1.02|0*|189005824|

`0*` means the kernel finished between watchdog samples; actual tree peak
UNMEASURED, not zero memory. time(1) reports launcher/process accounting;
do not substitute it for the missing sampled tree measurement. Every run
had0 reported swaps. Maximum observed tree577MiB, below4GiB. No licence or
seat refusal occurred. No other lane's PID was signalled.

`ps -p 57119,57316,57444,57575,58774,74405,75436 -o pid=,rss=,comm=`
returned no rows. Final `sysctl vm.swapusage`: used2578.25MiB, down from
2594.25MiB at preflight; no swap-growth or thrashing evidence from this job.
Latest Jetsam file unchanged (`JetsamEvent-2026-11-15-005206.ips`).

Deleted owned geometry69569B and operator221555B caches (291124B total),
plus disposable scan renders. Cache absence checked with `test ! -e` on
each exact pathname. These have no enduring value beyond the reconstruction
recipe: E12 rebuilds both from held source; E4 must pass before E35. Do not
repeat the known slow E4 matrix route without the proposed ruling above.
Raw text invocation logs remain in `/tmp/grass-e-*.log` for dispatcher review;
all observations that affect confidence are in these records. No .mx is
tracked or retained for this lane.

Local commits before the final E6 resource entry: `088d283` (E1), `a5715f0`
(E2), `c0cc926` (E4 STOP and E35 guard). The final E6 completion commit and
final HEAD are supplied in the end report because that commit cannot contain
its own hash. Only the four owned deliverable files are included in commits.
No push. Independent review and all unfinished derivations remain dispatcher
work. The script and each record chunk are below1MB; record chunks <=250 lines.
