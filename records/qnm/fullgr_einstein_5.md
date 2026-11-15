# Lane E completion — force-sign mutation and final status

2026-11-15; continuation of [E3](fullgr_einstein_4.md), committed as `a04e649`.
E4 remains DEFERRED / UNVERIFIED; no run or instrumentation in this turn.

## E5 plan and interpretation

One E5 invocation, after the corrected E3 passes. Flip only `-i Q.F` in27
to `+i Q.F` inside delta T, retaining density28, pressure29 and scalar30.
Ten covariant stress-counterterm rows, three rest-space inverse rows, and
the metric-force derivative discriminator each have progress and a1200s
TimeConstrained limit. Reuse the imported stress and restReduce bodies;
no new mathematical function or geometry engine.

The exact stress change to be checked is
`Delta T_ab=2 i H[u_a (g.Q.F)_b+(g.Q.F)_a u_b]`.
On the admissible subclass A=0, the unchanged density still obeys the EOS.
Then `Delta R19=i M(2 i Q.F)=-2 F`, while the projected scalar channel
vanishes because q.u=0. The E3 identity's projected divergence residual is
therefore `16 pi H F_b`; the time/energy mutation need not vanish for this
counterexample. This uses IL's verified arbitrary-velocity momentum identity
(IL C1/C3) and its projected inverse, not a second divergence implementation.
A nonzero projected residual is sufficient to reject the four-vector
identity; no claim that it measures the entire unprojected defect.

Estimate before launch <0.3GiB from the small imported stress/inverse class;
one kernel, watchdog4GiB, /usr/bin/time -l. No further E3 or E4 run needed.
Preflight swap2578.25MiB; latest Jetsam unchanged; no Wolfram process.

## E5 result — PASS, wrong sign rejected

Command:
```sh
/usr/bin/time -l /Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 4 wolfram/egal_fullgr_einstein.wl E5 > /tmp/grass-e-cont2-e5.log 2>&1
```

PID6014, exit0. `E5_STRESS_COUNTERTERM_1` through `_10=0`;
`E5_WRONG_MOMENTUM_1` through `_3=0`;
`E5_METRIC_FORCE_COEFFICIENT=0`. The latter is the exact comparison
`partial F_r/partial(partial_r h_tt)=gam^2/2`.
Displayed nonzero results:

\[
 q_b{}^c\,\Delta[\nabla^a E_{ac}]
 =16\pi H F_b\quad(A=0),\qquad
 [\partial_r h_{tt}]\;\text{coefficient}=8\pi H\gamma^2.
\]

Here Delta compares the wrong and correct stress reconstructions at fixed
h,V; the projected right side of the intended scalar-only divergence
identity is zero. Thus the mutation fails that identity, with a nonzero
metric-generated force channel, on the open chart H,gamma nonzero. This
also rejects it when IL30=0; no assumption about the mutated energy channel
can remove a spatial projection. Full unprojected mutation divergence was
not expanded and is not claimed. No random-rational pre-screen.

Falsifiers checked: nonzero stress-difference residual, failure of the
projected inverse relation, or zero force-derivative discriminator; all
absent. No E5 harness failure or retry. No equations changed after the run.

## Completed results and contract status

| step | verdict | exact residual / limitation |
|---|---|---|
|E1 inherited|PASS|64 connection and10 Einstein regression zeros, m=0 convention map|
|E2 inherited|PASS|normalization0;10 direct stress-variation zeros|
|E3 off shell|PASS|four general-m Bianchi zeros; four background-residual zeros|
|E3 registered plus scalar sign|REFUTED / REPLACED|div(E) counterterm `-16 pi i u_b R30`|
|E3 corrected identity|PASS|four exact zeros for `J-H R19-i u R30`|
|E4|DEFERRED / UNVERIFIED|no further run; general-m spherical reduction remains unverified|
|E5|PASS rejection|ten stress zeros; projected defect `16 pi H F_b`, coefficient `8 pi H gamma^2`|
|E6 inherited|REPORTED|ten row derivative orders in chunk3; no symbol claim|

Confirmed: general-m off-shell geometry identity and corrected coupled
conservation identity, with arbitrary differential rotation and A retained;
the IL27–29 direct-variation coupling; stated field set; formal four
differential identities and 11/10 counts under the open-chart conditions.
The only mathematical replacement is the scalar sign in the E3 target:
`div(E)=-8 pi H R19-8 pi i u R30`. R30 is still IL30 left side minus32.
No contract file, IL source or other lane's record was edited.

Lane G assumption `div(E)=0 when IL19 and IL30 hold` is CONFIRMED on an exact
Einstein-fluid background (BG-E1); its gauge-propagation consequence is not
re-derived here. `ASSUMED (lane G)`: gauge addition K_ab[C], four gauge
functions, Lorenz constraints/enforcement, residual gauge and its data.
`ASSUMED (lane B)`: singular-chart extensions, regularity, surface/matching
and outgoing conditions. None enters the ungauged local identity check.

UNVERIFIED: E4; global solvability, gauge attainment, residual-kernel
removal, boundary compatibility, spectrum and independent derivation audit.
Counts alone prove neither solvability nor ellipticity. E4 reopening remains
E3 failure or later disagreement with a spherical general-m reference;
the initial E3 sign failure is reported for dispatcher review, with its
cause resolved and replacement checked. No E4 resumption was authorised.

## Resources and cleanup

| invocation | kernel PID | wall s | reported time CPU s | watchdog tree MiB | time maximum RSS B |
|---|---:|---:|---:|---:|---:|
|E3 original sign|88672|366.22|5.48*|1602|93847552*|
|E3D attribution, deliberately stopped|97971|300.00|304.10|1122|1371291648|
|E3C corrected sign|467|20.28|0.34*|200|93962240*|
|E5 mutation|6014|2.02|0.07*|0**|93798400*|

`*` Launcher accounting can omit linked-kernel CPU/RSS. E3's manual kernel
sample2000960KiB =1954.0625MiB is larger than its sampled watchdog peak;
E3D's last pre-termination sample had CPU289.59s at elapsed288s. These
measurements do not establish an exact continuous tree maximum.
`**` E5 finished between watchdog samples; tree peak UNMEASURED, not zero.
Every invocation reported0 swaps; final system swap2578.25MiB, unchanged.
No cap, wall, licence or seat stop. Only owned PID97971 was signalled.

E5 deleted geometry69323B and operator226980B caches,296303B total.
The driver checked both paths absent after deletion and printed
`E_CACHE=DELETED`. Rebuild recipe: E3 stages and checks the corrected system
from held source; E5 reuses it, checks the mutation and deletes both caches.
E12 remains available for an intentionally requested regression; it was
not repeated here. Raw text logs in `/tmp/grass-e-cont2-*.log` are retained;
all mathematical results and resource observations are recorded above.

Final `ps -p 88672,97971,467,6014 -o pid=,rss=,comm=`: no rows.
`pgrep -fl 'WolframKernel|wolframscript|wolfram_run'`: no rows after E5.
Latest Jetsam file unchanged. No shared file, branch, worktree or HANDOFF
change; no push. Only owned paths enter the two continuation commits.
Chunks <=250 lines; every deliverable <1MB. The exact blob scan
`git rev-list --objects origin/dev..HEAD | cut -d' ' -f1 | git cat-file --batch-check | awk '$2=="blob" && $3>1000000'`
returned no rows before the E5 completion commit; owned files are checked
again at that commit. Final commit hash/HEAD is given in the end report.

## Functions and landing

No function added by this continuation. The whole lane adds only these
three proof wrappers, with the searches in chunks1 and4:

| wrapper | owned definition | nearest existing body |
|---|---|---|
|sourceBranch|script:22|held sourceAssignment selector, m0 script:27|
|ilObject|script:27|same m0 selector:27, parameterised inventory|
|fourierEinstein|script:42|m0 stage:87–115, parameterised Fourier phase and metric input|

`m0 script` means `wolfram/egal_m0_general_omega.wl`; `script` means
`wolfram/egal_fullgr_einstein.wl`. Imported exact, grad, div, restReduce and
all geometry/stress bodies are reused; none is a second implementation.
No production function. The nearest stress body remains IL script:111–113;
nearest divergence body six-field script:721–729. E3 commit `a04e649`;
E5 is the commit carrying this record (recover with
`git log -1 --format=%H -- records/qnm/fullgr_einstein_5.md`).
