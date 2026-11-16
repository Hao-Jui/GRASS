# Final f-mode checks — 2026-11-16

Continuation of [restart evidence](fullgr_reference1d_3.md).

## R3 termination diagnosis and plan before edit

PID50613, crosscheck.log:226 onward: exit1,552.47 s wall, tree286 MiB,
launcher93814784 B,0 swaps; `FAIL ROOT_RESIDUAL`. All coverage and precision
guards passed. Returned point:
wM=0.10859176861001220280748785554555409609+
0.00005355197551466034963143838384046789i;
residual=-2.996937262367485e-14-5.017969389705182e-15i.
This remains an uncertified iterate. No R3 pass printed.

Two candidates: evaluator precision floor versus inconsistent root stopping
criteria. Discriminator: FindRoot returned normally with residual magnitude
3.0387e-14, below its goal13 scale1e-13, but above the mandatory1e-14 postcheck.
Earlier repeated evaluations differ by~1e-16 or less, below both thresholds;
no precision floor near3e-14 is established. Cause:
`169f380:wolfram/egal_fullgr_reference1d.wl:185` requested goal13 while
:181,188 required residual<1e-14 (now goal15 at :185). This is the first
diagnosed failure of this postcondition;
the two previous incomplete sections were time limits, not this failure.

Fix the common solveRoot route in place: FindRoot accuracy/precision goals15,
retain the measured residual stop and postcheck1e-14. Resume the returned
real-route point above. `rg -n 'solveRoot\[' wolfram` lists only the definition
and fmode/crosscheck calls; both use the same corrected owner. No new function,
no equation change, no R0 rerun or alteration of its certified measurements.
This changes root termination only; interior/exterior WP45/goal19 unchanged.
Estimate<1.5 GiB (previous maximum287 MiB); one kernel,4 GiB watchdog,
time(1), section1200 s. Owned PID50613 absent before next launch;
foreign PID2582 untouched. Next required observation: residual<1e-14 plus
R3's component comparisons; neither a returned FindRoot nor small frequency
differences alone will certify the check.

## R3 completed

Command: `/usr/bin/time -l /Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 4
wolfram/egal_fullgr_reference1d.wl crosscheck >> records/qnm/fullgr_reference1d_evidence/crosscheck.log 2>&1`.
PID58617: exit0,575.17 s wall, tree287 MiB, launcher94044160 B,0 swaps.
`PASS ROOT_RESIDUAL`, `R3=PASS` in crosscheck.log:357 onward.
Independent unfactored wave outward on real radius to1000M, order40 series:
wM=0.10859176861001218979350399322355204501+
0.00005355197551464851126114539053708614i.
Final mismatch=1.7098479613820234e-15-1.1948943055342803e-15i;
modulus2.0859e-15 (<1e-14). Relative component differences from fine_b:
Re1.7288176333310281e-15 (<1e-6), Im1.5358158115194580e-14 (<1e-3).
Falsifiers checked: final mismatch above1e-14, either component above its
bar, incomplete domain, insufficient boundary precision. All pass.
The shifted initial search and its real-route continuations changed frequency;
the saved contour root was not accepted without an independent root solve.
The route shares the held interior, Zerilli potential and asymptotic recurrence;
its independent part is outward unfactored real-radius evolution and matching.

Final run boundary guard precision: TOV minimum54.5229 (goal30), interior
minimum44.6245 (goal19). The precw messages are fractions of guard digits
below WP55/45, not a failure of the requested component comparisons.
No messages suppressed by this tool. Kernel complete before the next launch.
Termination fix validated without loosening the1e-14 final residual bar.
For the goal semantics only, consulted Wolfram's [FindRoot documentation](https://reference.wolfram.com/language/ref/FindRoot).
No stellar or black-hole literature value was looked up. No new function.

## R4 plan before launch

One incoming section, two existing match calls: the certified outgoing root
and its conjugate. Display the wrong-condition mismatch and conjugate-root
displacement; require wrong mismatch>1e-8 and conjugate mismatch<1e-10.
No root search. Same starBackground, interior, exterior and sign argument.
Estimate<1.5 GiB from the same4x2/2-state integration class (peak287 MiB);
one owned kernel, watchdog4 GiB, time(1),1200 s. R3 kernel58617 is absent;
foreign PID2582 is not owned. Recheck swap, Jetsam and held-source hashes.
