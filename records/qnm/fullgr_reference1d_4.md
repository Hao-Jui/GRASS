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
`wolfram/egal_fullgr_reference1d.wl:177` requests goal13 while :173,180 require
residual<1e-14. This is the first diagnosed failure of this postcondition;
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
