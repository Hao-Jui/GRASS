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
modulus2.0860e-15 (<1e-14). Relative component differences from fine_b:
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

## R4 completed

Command: `/usr/bin/time -l /Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 4
wolfram/egal_fullgr_reference1d.wl incoming > records/qnm/fullgr_reference1d_evidence/incoming.log 2>&1`.
Preflight: swap0 MiB, no new Jetsam, all three held-source hashes unchanged.
PID65669: exit0,281.18 s wall, tree285 MiB, launcher93995008 B,0 swaps;
section280.1689 s. `PASS R4_f`, `R4=PASS` (incoming.log:40–46).
Incoming mismatch at the certified outgoing root:
5.6415888826207303e-6-0.0021349521285231607i, modulus0.00213496 (>1e-8).
Incoming mismatch at its conjugate:
-3.7196719672600190e-15+1.9763974442779729e-17i,
modulus3.71972e-15 (<1e-10). The incoming root displacement in Momega is
-0.00010710395102929866744170545110037056i.
Falsifiers checked: incoming condition accepting the outgoing root, or failing
to recover its conjugate at the stated residual bar. Both rejected by the
displayed residuals. Two match evaluations, no additional root search.
Both interior/surface and exterior/matching coverage assertions passed.
Owned PID65669 finished; foreign PID2582 remains untouched.

## Completed f-mode reference and limits

Canonical result: roots.tsv:6 (fine_b), unchanged from81a031f.
Ten significant digits supported by R0; extra TSV digits are guard digits.

| Quantity | Value |
| --- | --- |
| omega_code | 1.661446775 + 0.0008193416327i |
| M omega | 0.1085917686 + 0.00005355197551i |
| Re omega/(2 pi) | 2.160241319 kHz |
| 1/Im omega | 149.3961044 ms |
| M_code | 0.065359763715080035118 |
| Areal R_code | 0.32603379805373119497 |
| Areal R | 11.96430903174660557 km |

Conventions: exp(+i omega t), s=i omega, Im omega>0 decay;
outgoing exp(-i omega R_*). G=c=1; code length
sqrt(1e-15 c_cgs^2/G_cgs) cm and time t0=sqrt(1e-15/G_cgs)
=0.0001224064480636431024 s. omega_code=omega_physical*t0;
Momega is dimensionless. EOS p=100rho0^2, e=rho0+p, cold barotrope,
adiabatic index equals equilibrium; central energy density2e15 g/cm^3, ell2.

- R0: four configurations, maximum complex relative change4.68815e-12<1e-8.
- R1: exact held-row parameterisation residual zero; numerical substitution
  and regular-centre checks zero. Imported mathematical bodies unchanged.
- R2: guarded inherited confirmation verified, not repeated. Three interior
  radii per sign, maximum normalized equation residual3.83104e-29;
  Wronskians -0.6i,+0.6i; contour/horizon gap2.2662e-20.
  Computed BH Momega=0.3736716844180418357934920+
  0.08896231568893569828046093i; depths256/512 agree to1.84472e-22 relative.
- R3: independent exterior route passes component bars; Re1.72882e-15,
  Im1.53582e-14 relative, final residual2.0860e-15.
- R4: wrong condition rejects root; conjugate accepted, values above.
- R5: analytic M,R reported; no matching stored GRASS background. Current
  tailed table EOS4b2c462 differs below its first row; no QNM difference measured.

UNVERIFIED: any literature number (the printed BH memory anchor remains
UNVERIFIED-FROM-MEMORY, about16 significant digits of agreement); same-model
GRASS M,R; absolute errors beyond these self-checks. Stellar w-modes excluded
by owner ruling, with no certified result. No further calculation proposed.

Continuation peaks by PID:10253/33015/50613/58617/65669=
286/287/286/287/285 MiB; all0 swaps. Prior completed guarded R2 peak404 MiB;
the retained earlier failed exterior maximum968 MiB remains historical.
The interrupted PID2860 has no measured peak; very short earlier symbolic
kernels could finish between watchdog polls (actual peak unmeasured).
Every new numerical run used time(1), the4 GiB watchdog and1200 s section cap.
No new function this continuation; common solveRoot termination goals were
aligned with its existing residual postcheck. Full function/reuse inventory:
fullgr_reference1d_2.md:133–169; nearest existing realMatch/exterior and
Leaver bodies were reused, with searches and mathematical differences there.

Final static checks: `git diff --check -- records/qnm/fullgr_reference1d.md
records/qnm/fullgr_reference1d_4.md` exit0; all numbered record chunks<250 lines.
`rg -n 'wmode|"w1"' wolfram/egal_fullgr_reference1d.wl` exit1 (no dedicated
w-mode branch). Evidence8 files,231998 bytes, one provenance-header roots TSV;
deleted wmode.log remains absent. No own kernel remains (`pgrep -fl
'WolframKernel|wolframscript|wolfram_run'` returns only foreign PID2582).
