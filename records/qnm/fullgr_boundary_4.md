# Lane B end report — 2026-11-15

Start HEAD `ec4aba77615de0b36ed5f0a60acd02c3a3fb41a9`, branch dev.
HEAD after numbered boundary steps `e32d745f05315652e8401ab87a70b908132ab891`.
Other lanes advance dev concurrently; final observed HEAD is reported after
this closure commit in the session reply. Only the boundary script and four
boundary record chunks are this lane's changes. No HANDOFF or memory file
changed under the explicit ownership restriction; dispatcher records harvest.

## Decision

The IL reduction has exact local admission criteria, not an unconditional
nonsingularity guarantee over the full target range. For a cold rigid
barotrope: s!=0, s²!=w.w; regular surface reconstruction additionally needs
smooth nonzero gravity and Qnn!=0. On its regular surface branch,
xi_n=-dV/g and Delta p/H->0, with the force-dependent derivative relation
in `_2.md:61-83`. The nonregular branch fails Delta p=0 and has divergent xi.
Finite-rotation branch admission must remain UNVERIFIED until actual branch
positions relative to these exact loci are known; no numerical estimate made.

## Completed results

| Step | Verdict | Exact residual / counterterm |
|---|---|---|
| B1 | PASS local criteria; full-range guarantee UNVERIFIED |11 zeros; D=s(s²+a) at unstable s=i sqrt(a) refutes unconditional complex exclusion |
| B2 | PASS under smooth/noncharacteristic bars |14 zeros; qnn a(a+N-1), xi_n=-V/g; conditional stratified roots0,-N |
| B3 | PASS kinematic regularity |11 zeros; ten metric functions plus one scalar before equations/gauge |
| B4 | PASS leading outgoing and first principal dragging term |8 zeros; exp(-i omega R_*), +4Jm omega/R³; full tensor subleading coefficients outside derivation |
| B5 | PASS geometric matching |6 zeros; [h_ij]=0, [delta K_ij]=-zeta[K'_ij]; here [K']=0 |
| B6 | PASS known answer |5 zeros; D=omega e^-3nu(omega²-n²), spherical full-force pressure condition |
| B7 | PASS wrong branch rejected |4 zeros verifying nonzero limits h0 g qnn C(1-N)/s, or h0 g qnn C/s at N=1 |

Total59 exact check groups in five successful sections. Zero sampled physical
substitutions. Two harness failures were caused before valid physical
comparisons and repaired once each; no physical known-answer failure/STOP.
Sections are independent fresh kernels, so no combined-state rerun is needed.

Local commits, explicit paths only:

| Commit | Completed scope |
|---|---|
|917579c|B1 criteria |
|b732005|combined B2/B6/B7 surface and known/wrong branches |
|b360214|B3 general-m regularity |
|3100cc9|B4 outgoing extension |
|e32d745|B5 displaced matching |

The closure commit contains this report and a documentation-only script
comment clarification. No equation or executable expression changed after
its successful section check. No branch, push, stash, reset, or rebase.

## Contract and assumptions

Confirmed locally: IL variables reconstruct velocity/displacement off their
singular set; cold regular surface has finite displacement; induced metric
and extrinsic curvature are the matching data; two leading radiation
polarisations; exp(i omega t+i m phi) implies outgoing exp(-i omega R_*).
The amended contract's local-admission scope is respected, not strengthened.
Replacement to the brief's complex-frequency sentence: Im omega!=0 excludes
real-position poles only when the local roots are real. Exact unstable
counterexample is in the B1 record. This is not a change to the fluid equations.

Every cross-lane assumption used here:

- **ASSUMED (lane G/E)**: Lorenz/Einstein relations reduce the eleven raw
  regular coefficient functions; no physical/global free-function count
  derived from the raw regularity count.
- **ASSUMED (lane G)**: general-m Lorenz and residual-gauge interpretation
  of the known two-polarisation outgoing count.
- **ASSUMED (lane E/G)**: full tensor subleading exterior connection and
  curvature transport, beyond the explicitly checked principal dragging term.
- **ASSUMED (lane G)**: coordinate/gauge identification of Gaussian-normal
  matching with baseline Lorenz (h,V), common tangential identification,
  normal/mixed metric jumps, and any continuous h_nn,h_ni representative.

UNVERIFIED: actual relativistic f/p/quasi-radial branch locations throughout
the target interval; smooth endpoint at mass shedding; cusp/g=0/characteristic
normal continuations; singular s=0 or D=0 reconstruction; arbitrary
stratified-surface EOS beyond the stated K=beta H x class; global mode
existence, solvability and complementing conditions; full tensor subleading
outgoing expansion; exact rotating exterior map and its zero-frequency
boundedness; independent derivation audit (dispatcher, no helper authorised).
No supplied numerical background exists to settle branch placement. No run
would change that here. Reopen surface exclusions only with the corresponding
degenerate local formulation; reopen exterior map only when needed or a
static/gauge pole is encountered. No redundant sweep proposed.

## Reproduction and resources

From repo root, separately for each section:
`/usr/bin/time -l /Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 4 wolfram/egal_fullgr_boundary.wl B1`
and the identical command with final argument B2B6B7, B3, B4, B5.
Outputs respectively `BOUNDARY_IDENTITIES=11,23,11,8,6 ... RESULT=PASS`.
The five-section recipe reuses source bodies and builds no cache.

| Run/PID | Exit | Wall s | Wrapper CPU s | time -l max RSS B | Watchdog sampled tree peak MiB |
|---|---:|---:|---:|---:|---:|
|B1 harness56660|2|2.05|0.08|93880320|0*|
|B1 corrected56831|0|2.03|0.07|93831168|0*|
|Surface harness57665|1|2.02|0.07|93896704|0*|
|Surface corrected57851|0|2.02|0.09|93814784|0*|
|B3 61363|0|2.02|0.07|93945856|0*|
|B4 63443|0|2.02|0.07|93798400|0*|
|B5 66941|0|4.06|0.11|93863936|204|
|Unknown-section refusal68584|2|2.02|0.07|94011392|0*|

*0 is a missed2s sample, not zero memory. time -l accounts for the wrapper/
launcher, not all kernel CPU/RSS. True short-kernel peak RSS is UNVERIFIED;
the recorded job-class estimate was <=1.5GiB and cap4GiB throughout. Maximum
observed tree sample204MiB; no cap approached at any observed sample.
No performance tuning or cross-run timing inference is made from wrapper CPU.
All runs0 reported swaps. Machine swap2594.25->2578.25MiB, no lane-attributed
growth. Latest preflight Jetsam remained the earlier clangd event.

Refusal command:
`/usr/bin/time -l /Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 4 wolfram/egal_fullgr_boundary.wl invalid`
Output `BOUNDARY_REQUEST=FAIL unknown section`, wrapper exit2, as required.
No identity executes on that path. No license/seat failure occurred.

Cleanup command:
`ps -p 56660,56831,57665,57851,61363,63443,66941,68584 -o pid=,ppid=,rss=,etime=,comm=`
must return no rows at close. Other lanes' Wolfram kernels are left alone.
No lane cache or scratch dump was created; only small temporary command logs
remain under /tmp, with all enduring measurements copied above.

`git diff --check` passed. Blob scan command (executed, no output):
`git rev-list --objects origin/dev..HEAD | cut -d' ' -f1 | git cat-file --batch-check | awk '$2=="blob" && $3>1000000'`.
All record chunks <=250 lines. Unrelated concurrent changes left untouched.

## Functions added and review

**Functions added: none**, production or proof. Executed reuse searches and
nearest existing bodies are in `fullgr_boundary.md:37-57`, B5 refinement in
`_3.md:138-148`. Imported unchanged: sourceAssignment/exact
(`egal_m0_general_omega.wl:25,42`), restReduce/rest matrices
(`egal_il92_full_gr.wl:166-193`), epsilon/vorticity definitions
(`verify_sf_velocity_discriminator.wls:71-80`), and connection/variation
(`egal_six_field.wl:188-194`). New work consists of symbolic expressions,
not duplicated function or geometry bodies.

Separate self-review passes: correctness (signs/index order/convention map),
edge cases (N<1,N=1,N>1; m=0,±1,±2 and higher; zero/negative roots;
complex poles; s=0; Qnn=0; g=0), refutation (nonregular pressure limits,
unstable complex-pole witness, unknown-section refusal). Numeric empty/NaN/
nonconvergence tests do not apply to these exact, noniterative expressions.
No agent/helper spawned; independent audit remains dispatcher work.
