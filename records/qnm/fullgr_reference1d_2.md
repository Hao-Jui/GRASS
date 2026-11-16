# Polar reference: root checks and final scope — 2026-11-16

Continuation of [imports, Schwarzschild checks and star](fullgr_reference1d.md).

## R0 configuration and retention

Base: WP40, goal18, surface cut1e-6 R, centre1e-7 R.
Fine: WP45, goal19, surface cut1e-7 R, centre1e-7 R.
Both angles pi/4,pi/3, contour length400M, outgoing order40.
The integration goal controls adaptive steps; the maximum step fractions are
1/400 interior and1/200 exterior. Four roots per mode; relative differences
are measured against fine/pi/3, not inferred from a FindRoot stopping flag.

Setting change1: the initially proposed fine WP50/goal21/cut1e-8/centre1e-8
spent over140 s on its first interior evaluation, versus25–27 s at base.
PID11420 was killed by its own PID before redundant high-accuracy work;
the two completed base-angle roots were retained in the log and restored
to roots.tsv by `recover_fmode`, rather than recomputed.
No R0 failure had been observed. The cheaper fine setting must still pass
the same1e-8 root bar. Root rows are now saved after each successful solve.

The retired fine setting also emitted explicit background extrapolation:
its start R*1e-8=8.1021e-8 is below TOV rmin1e-7 (fmode.log PID11420).
Candidates are an NDSolve precision artefact versus a genuinely uncovered
input; these exact endpoints identify the latter at interior's begin assignment
(script :145 before guard). Current centre1e-7 R is covered. A common interior
guard now rejects uncovered starts/ends for both contour and real routes;
no numerical setting changes. Old fine cost is not attributed solely to goal21.

Command (f and its harness diagnostics): `/usr/bin/time -l
/Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 4
wolfram/egal_fullgr_reference1d.wl fmode >> records/qnm/fullgr_reference1d_evidence/fmode.log 2>&1`.
Recovery uses the same command with `recover_fmode`, reads only completed
ROOT_f_base_* lines from this tool's own log, and performs no root solve.

The importer itself is now the held `sourceAssignment` body, unchanged;
`importAssignment` binds its source ownership with Block. TOV rates likewise
come from the imported tovFirst and np; the EOS log-enthalpy parametrisation
is the new numerical input. All foreign files remain read-only.

## Invalidated background interpolation (diagnosed and fixed)

The earlier base roots are invalidated and removed from roots.tsv; their
values remain in fmode.log as harness evidence only. No certified stellar
reference was published from them.
Two candidates at the fine integration failure: a genuine coefficient pole
versus a false zero in the background interpolant. PID25065 failed before
the requested cut at r=8.10138132983657449, step effectively zero;
111.21 s, tree267 MiB,0 swaps. The reported surface remains R=8.10211680523.
At the failure the All interpolant gives h=1.34e-32, changes sign across
±1e-8 in radius, and the polar matrix norm rises to1.50e67.
PID29075 comparison in fmode.log (`backgrounddiagnostic`) changes only
TOV InterpolationOrder:
All: h=1.34e-32, h'-TOV_rhs=-0.2846154864;
Automatic: h=3.0380768530e-5, h'-TOV_rhs=1.4321836767e-14.
Thus the pole was in a non-solution background interpolant. Cause:
starBackground's `InterpolationOrder->All` with the terminating event,
not the held polar equations. TOV output now uses Automatic interpolation.
The exterior keeps All and evaluates the match strictly inside its actual
domain; its separate known-answer tests still apply.

`restart_fmode` reads an invalidated root only as a starting guess, clears
the invalidated TSV rows and recomputes all four configurations on the fixed
background. The common TOV function is the only background owner.
At this stage no second R0 settings change had been made; see termination
change2 below.

Setting change2 (root termination, conservatively counted): PID29864's
second angle reaches residuals1.46e-18 and3.63e-18 at neighbouring frequencies
differing by8.1e-19, after an initial residual3.22e-17. Two candidates:
insufficient root accuracy versus numerical evaluator noise driving needless
refinement. These observations establish a residual floor far below the
requested root bar; the tiny differences do not resolve a reliable derivative.
Cause: solveRoot's FindRoot-only stopping policy (script :170–177 before fix).
Stopped owned PID29864 after recording the completed first-angle root.
Command `kill -KILL 29864`; launcher933.33 s wall,928.95 s user,13.72 s sys,
tree247 MiB, launcher max RSS253755392 B,0 swaps. Its wrapper and kernel
were confirmed absent before the next launch; swap use2490.25 MiB.
The common solveRoot route now accepts a measured residual below1e-14;
R0 and R3 both call it. Each accepted result must still pass the independent
configuration/route comparisons; residual size alone is not a root-error bar.
No further numerical-setting change is authorised if R0 fails.

Status here: corrected-background f and w1 pending; R3/R4 pending.
Final guarded R2 confirmed, PID51830: exit0,56.70 s wall, tree404 MiB,
launcher93847552 B,0 swaps. At t=4,12,20 on both rays, normalized ODE
residuals3.8310e-29,3.2255e-29,4.3334e-30; goal26, WP50 guard precision.
These are numerical zeros at the requested integration accuracy, not50-digit
ODE accuracy. Wronskians -0.6000i,+0.6000i. Same-contour BH horizon gap
-4.3354e-21+2.22434e-20i; depth and all refusal checks passed again.
This supersedes the earlier endpoint/extrapolation assumption in the parent.
Final star invocation confirms the actual imported numerical matrix and
regular-centre identities are exact zeros after the importer/rates changes.
TOV endpoints with Automatic interpolation retain the parent's displayed
M,R digits; EOS log-enthalpy identity exact0, surface h0. Exit0,4.05 s wall,
tree232 MiB, launcher233390080 B,0 swaps; PID57079 in star.log.
Corrected first-angle f root, PID29864:
Momega=0.1085917686105214715211463+0.00005355197551510730038523178i,
matching residual7.88e-18. This is one configuration, not an R0 verdict.
Measured first-root cost about8 min makes four configurations exceed one
1200 s section. Future fmode/wmode invocations therefore solve only the
first unfinished configuration, checkpoint it and exit. The fourth invocation
computes R0. This changes no numerical setting; it prevents repeating a root
interrupted by the section limit. The old multi-root process was subsequently
stopped at its measured residual floor, as described above, before a second
checkpoint. PID43897's second-angle retry exited0 after83.05 s, tree244 MiB,
launcher93929472 B,0 swaps; both base angles accepted the same frequency
within the explicit residual stopping tolerance, not exact spectral equality.

Held-source provenance, command `shasum -a 256 <the three source paths>`:
polar e9ddbcfd2854ed12af19c48ac038435a736fcc48a0d724d337d8cebcf9a68961;
outgoing 4eefc11018c00a4de8a45f191e22e7b538601c8c3f6121e58ef5fb93c114dc73;
Leaver b5c4eb43fc5b171ac7aefbc25c0cd431f1457fcfc5de2d5e667513d1f85b8b2b.
Imported foreign files are runtime dependencies, not copied deliverables.

Fine/pi/4 f root, PID57700: Momega=
0.1085917686100123775288684+0.00005355197551464933372085273i;
residual3.72e-15. Exit0,528.21 s wall, tree193 MiB,
launcher93896704 B,0 swaps.

R0 f completed: two angles times two settings, maximum complex relative
difference4.6881466512e-12 (bar1e-8); component differences
Re4.6881453244e-12, Im8.5518164359e-12. Both angle pairs accept identical
stored roots within the residual stopping criterion; this is not a claim of
zero contour error. Falsifier (any configuration shift above1e-8) checked.
The fine/pi/3 result is the final reference; all four rows remain in roots.tsv.
PID74431: exit0,137.60 s wall, tree285 MiB, launcher93782016 B,0 swaps.
Ten significant digits are supported by these comparisons; additional TSV
digits are guard digits, not an independent absolute error certificate.
R3 and R4 were pending at this checkpoint. W-modes were subsequently dropped
by owner ruling; see [f-mode completion](fullgr_reference1d_3.md).

## Added functions and nearest bodies

Searches are recorded in the parent; additional exact search:
`rg -n 'numberString|fmt\[|format|InputForm'` in the two cited Celephais files,
and `rg -n 'subroutine eos|subroutine tov'` in chandrasekhar_disposable.f90.

- importAssignment: adapter calling the unchanged sourceAssignment
  (`egal_m0_general_omega.wl:27–42`); show: numeric Print wrapper, nearest
  Celephais `egal_bh_leaver.wl:88,108` inline output.
- ff,vz,matrix,tovRates: Function bindings of held imported expressions;
  no second equation body. assert,exact,sourceAssignment,formalA,
  seriesPolynomial and Leaver functions are imported unchanged.
- outgoingCoefficients: numeric parameterisation of the unchanged held
  Celephais recurrence (:63–72); outgoingData evaluates and differentiates
  its imported formalA (:179), including zero-padding lower orders.
- exterior: no contour integrator found. Nearest source is that outgoing
  polynomial (:179–194), which supplies asymptotic data but has no radial ODE
  evolution. horizonLog: independent horizon-regular expansion, whereas
  that source expands at infinity; its boundary and variable differ.
- energy,pressure,sound: log-enthalpy EOS inputs. Nearest existing numerical
  eos is Fortran chandrasekhar_disposable.f90:41–47 (rho,p,e); it does not
  supply a Wolfram scalar expression or dp/de. starBackground evolves (m,h)
  against radius, whereas its tov (:50–57) evolves (R,m) against h.
  The radial TOV equations themselves are held imports, not a new body.
- interior: regular 4x2 polar shooting and vacuum conversion; nearest held
  rhs (`egal_m0_general_omega.wl:275–278`) supplies coefficients and is called
  through matrix, but has no numerical initial-value/matching procedure.
  match and solveRoot compose these routes; nearest leaverSolve
  (Celephais `egal_bh_leaver.wl:72–75`) solves a different continued-fraction
  residual and is itself reused for R2.
- realMatch: unfactored wave outward on a real radius. exterior evolves a
  factored amplitude inward on a complex ray; different state and direction
  are required for R3's independent exterior route.
- numberString,writeRootRows,readRoot: 24-digit checkpoint serialization;
  nearest LeaverTable (:115–126) fixes16 decimal places or uses machine N,
  losing the measured sub-machine angle differences. It also has a different
  schema and no resume reader. No production function added.
