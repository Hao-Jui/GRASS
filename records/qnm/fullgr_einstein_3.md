# Lane E stop, derivative orders, and resources — 2026-11-15

Continuation of [the equation system](fullgr_einstein_2.md).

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
