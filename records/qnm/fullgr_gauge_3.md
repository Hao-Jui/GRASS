# Full-GR gauge: known answer, mutation and completion — 2026-11-15

Continuation of [G1](fullgr_gauge.md) and [G2/G3](fullgr_gauge_2.md).

## G4 — spherical l>=2 known answer: PASS

At zero rotation and nonzero omega, s=gamma omega!=0 and the existing IL
inverse is regular away from H,K=0. For each permitted |m|<=l, l>=2, the
standard harmonic split has seven polar metric fields and three axial;
V is polar. The four Lorenz/residual vector components split3 polar+1 axial.
Imposing C=0 removes two radial integration constants per constraint field;
quotienting L_1(z)=0 removes two more per gauge field, at an ordinary local
point. This is the count of the same constrained system, not15 independent
second-order bulk equations.

| Sector | Calculation | Physical radial order |
|---|---|---:|
| polar interior | 2(7+1)-2(3)-2(3) |4|
| axial interior | 2(3)-2(1)-2(1) |2|
| polar exterior | 2(7)-2(3)-2(3) |2|
| total interior | 2(11)-2(4)-2(4) |6|

All four integer residuals against the stated known answers are exactly0.
Polar4 and axial2 match `m0_general_omega_boundary.md:66–73`; that existing
record gives two regular polar centre amplitudes, one surface and one
outgoing condition, and one regular axial centre amplitude with one outgoing
condition. These are cited known answers, not new lane-G boundary derivations.
The actual spherical field reductions already checked in
`m0_general_omega_limits.md` are reused, rather than rebuilt.

At nonzero omega the independent spherical axial fluid vorticity is absent,
as the cited record states; this is why no axial V/fluid unknown is added.
At omega=0 the contract's elimination can be singular and stationary
vorticity/relabeling degeneracies return; this G4 check makes no assertion
about that exceptional limit. l=0,1 are outside this registered check.
Falsifier: a local quotient count different from polar4/axial2 after G1–G3
passed. Checked, absent; the known-answer STOP is not triggered. Counting
does not establish regular boundary solvability or a global mode spectrum.

## G5 — trace-reversal mutation: detected, still elliptic

Replace C_b=nabla^a(h_ab-g_ab h/2) by D_b=nabla^a h_ab, and use the same
reduction `M_wrong=delta G-8pi delta T-K(D)`. The existing universal frozen
Einstein-symbol body is parameterised; it is not copied/re-derived.
The resulting metric symbol is

\[
 (\mathsf M_Dh)_{ab}=-\tfrac12P h_{ab}
                 -\tfrac12 k_a k_b h+\tfrac12g_{ab}P h,
 \qquad\det\mathsf M_D=-P^{10}/512.
\]

`Det[M_D]+P^10/512=0` exactly. Relative to the cited Lorenz determinant,
the required displayed nonzero mutation counterterm is

\[
 \det\mathsf M_D-\det\mathsf M_C=-P^{10}/1024\ne0\quad(P\ne0).
\]

The gauge-row/generator composition is now
`D(k)G(k)=P I_4+k_b k^a`, with determinant2P^4; both exact residuals vanish.
Its transverse vector eigenvalues are P, the longitudinal one2P, so rank4
survives. The metric trace channel has eigenvalue P, its nine trace-free
channels -P/2 (with trace-to-trace-free mixing); determinant above follows.
Thus this non-trace-reversed gauge is **still meridionally elliptic**.
The coupled DN determinant is `-H P^10 Q(k,k)/512`, subject to exactly the
same fluid conditions as G2. The mutation distinguishes the gauges; it does
not justify declaring one nonelliptic. No alternative-gauge search follows.
Falsifier checked: unchanged Lorenz determinant or vanishing gauge-row rank;
neither occurs. No claim about this variant's global boundary solvability.

## Completion and end report

Baseline Lorenz retained. G6 not triggered; SF98 stays refuted. Two diagnosed
import-harness faults were fixed without changing the equations or bars.
No known-answer, resource or wall-budget STOP occurred. No numerics used.

| Step | Verdict | Exact residual / displayed result | Driver line |
|---|---|---|---:|
|G1|PASS, equilibrium scope|8 zero groups; off-equilibrium Euler counterterm in chunk1; V_L invariant|39|
|G2|PASS, finite coefficients and Q(k,k)!=0|6 zero groups; det=-H P^10 Q(k,k)/1024; gauge rank4|93|
|G3|PASS locally, E input assumed|2 four-vector zeros; L_1(C)=L_1(z)=0|139|
|G4|PASS|4 scalar zeros; polar4, axial2, exterior polar2|168|
|G5|PASS mutation|3 zero groups; determinant difference -P^10/1024; still elliptic|178|
|G6|NOT TRIGGERED|no gauge-specific unusability demonstrated|—|

Contract statements confirmed: local11/10 variable choice on the IL inverse
chart; Lorenz trace reversal and general-m metric/constraint ellipticity;
explicit C=0 requirement and four residual gauge fields; compatibility of
the quotient count with the cited spherical known answer. Replaced: none.
No invariant-V premise was in the contract; G1 supplies its actual law.

Every cross-lane input remains labelled:

- ASSUMED (lane E): exact Einstein-fluid background and the general-m
  Bianchi/conservation source identity making nabla.E_GR=0 from IL19/30.
  G checks only the gauge-subtraction divergence, not that identity or the
  explicit delta G/delta T components.
- ASSUMED (lane B): regular interior/exterior patches, one common smooth
  matching chart and compatible admissible gauge/constraint endpoint data;
  singular-limit continuations and positions of s=0,D=0,H=0,K=0 or fluid
  meridional null directions in the target frequency range.

UNVERIFIED: global Lorenz attainment and subsidiary uniqueness at vector
resonances; absence/location of such resonances in the target branches;
full coupled boundary solvability; singular/surface continuations; target
mode frequencies. Those questions are not settled by rank or counts. The
unified design must retain the E/B assumptions until their owners settle
them. Reopen a gauge alternative only upon a demonstrated gauge-specific
failure on the target domain; no further symbolic run is justified now.

All run commands are recorded in chunks1/2; same watchdog cap4GiB throughout.

| Run / PID | Outcome | Wall s | time CPU s | time RSS B | watchdog MiB |
|---|---|---:|---:|---:|---:|
|1 /57882|setup importer refusal, exit2|2.02|0.87|190791680|0 (poll missed)|
|2 /58166|G1–4 pass; G5 input-binding fault, exit1|4.04|3.09|188743680|185|
|3 /59868|G1–5 pass, cache reused/deleted, exit0|4.04|0.09|93863936|183|
|4 /63271|final23 groups pass; fresh stage/deletion, exit0|4.04|3.04|189186048|185|

No swaps in any invocation; machine swap2578.25MiB unchanged from run1
prelaunch through final inspection. CPU columns are `/usr/bin/time -l`
reported user+sys, not a performance-tuning measurement. Kernel allocation
high-water in final run79392816B is not substituted for measured RSS.

Verbatim final checks:
`rg '^IL92_G[1-5].*=PASS$' /tmp/grass_fullgr_gauge_run4.log | wc -l` -> `23`.
`ps -p 57882,58166,59868,63271 -o pid,ppid,rss,etime,command` ->
`PID PPID RSS ELAPSED COMMAND` header only, no own kernel remains.
Other lanes' kernels are not stopped. Final log includes
`FULLGR_GAUGE_CACHE=DELETED` and `FULLGR_GAUGE_DONE=PASS KERNEL_PID=63271`.

Functions added: **none**. The reuse-search commands are in chunk1; the
imported functions and nearest existing bodies are:

| Imported unchanged | Existing owner |
|---|---|
|sourceAssignment|`egal_m0_general_omega.wl:25`|
|exact|`egal_m0_general_omega.wl:42`|
|verify|`egal_il92_full_gr.wl:48`, calls exact|
|grad|`egal_il92_full_gr.wl:54`, held gradLogUt source|
|div|`egal_il92_full_gr.wl:55`|
|restReduce|`egal_il92_full_gr.wl:188`, held six-field remainder source|

No second connection/curvature/inverse engine; all new code is proof inputs,
source bindings and assertions. The four commits already completed are
`2522889` (G1), `7bdda3c` (G2), `07ce492` (G3), `5131185` (G4).
G5 is the commit introducing this completion section. Execution start HEAD
`fc219059d3251b00765f0d9544a0b55021b9246d`; execution end HEAD is reported in
the dispatch reply because other lanes commit concurrently. Only explicit
owned paths are committed, with no branch creation, push or HANDOFF edit.

Cleanup: deleted the 4 temporary run logs, 3 rendered scan pages and scan-text
stub (1296722B total) after recording the measurements above. Cache absence
checked at both Darwin's user temporary directory and /tmp:
`GAUGE_CACHE_ABSENT`. Rebuild recipe is the versioned driver's command in chunk1; it
stages its own uniquely named OS-temporary cache, checks G1–G5 and removes it.
The precommit blob scan through `/tmp/grass_gauge_blob_scan.sh` executed
`git rev-list --objects origin/dev..HEAD | cut -d' ' -f1 | git cat-file --batch-check | awk '$2=="blob" && $3>1000000 {print; n++} END {print "BLOBS_GT_1MB=" n+0}'`
and returned `BLOBS_GT_1MB=0`. Every owned deliverable is <1MB.
