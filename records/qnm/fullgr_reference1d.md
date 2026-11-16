# Disposable l=2 polar reference — 2026-11-16

Final scope: f-mode only, by owner ruling2026-11-16. R0–R4 completed;
R5 reports the analytic star and absence of a matching stored GRASS model.
Canonical root and final checks: [completed reference](fullgr_reference1d_4.md).
The initial broader plan below is retained as history.

Start HEAD `2fa7ec295fb1de6c5ea2fbe93306efa2624f9519`, branch dev.
Only this record, its numbered continuations, `wolfram/egal_fullgr_reference1d.wl`
and `fullgr_reference1d_evidence/` are writable. No GRASS build/run, agents,
branch, push, HANDOFF or memory changes. Three-hour budget starts 17:10 UTC.

## Plan (before implementation)

1. R1: held-import h0expr, vexpr, rhs and the TOV substitutions from
   `egal_m0_general_omega.wl:54–60,263–278`; parameterise their linear matrix,
   prove exact equality. Verify the vacuum Zerilli transformation and series.
2. R2: Schwarzschild outgoing/incoming equation residuals and Wronskian;
   import the existing Leaver fraction for an offline black-hole anchor.
3. Build analytic N=1 K=100 TOV and regular-centre polar shooting; find f and
   first w roots using complex-contour Zerilli matching.
4. R0: two angles and two precision/step settings per root, relative 1e-8.
   R3: real-radius outgoing matching for f, bars 1e-6 real / 1e-3 imaginary.
   R4: incoming boundary must reject each outgoing root. R5: report M,R and
   inspect stored restart metadata without running GRASS.
5. Record commands, key output, every peak, limitations and one roots TSV;
   explicit-path commits after completed check groups.

## Conventions and reuse

`fullgr_contract.md:21–25`: exp(i omega t), s=i omega in imported rows,
outgoing exp(-i omega R_*), positive Im omega means decay.
`tests/neutral/m0_radial.nml:3`: central energy density 2.0e15 g/cm^3.
`eos/Polytrope/make_gamma_tab.f90:20–26,80–85`: p=100 rho0^2,
e=rho0+p in solar geometric units; density multiplier 1.61930347e-18.
`tests/neutral/physical_f_mode_driver.f90:20,40–41` maps these to GRASS units.

Reuse search: `rg -n -i 'tov|zerilli|outgoing|rk4|runge|riccati' wolfram
-g '*.wl' -g '*.wls'`, and `rg -n -i 'zerilli|tov|detweiler|lindblom|shoot|NDSolve'
/Users/horay/ptmp/Celephais/wolfram -g '*.wl' -g '*.wls'`.
Held-import polar and TOV symbolic bodies above; import `exact` from :44–47.
Nearest exterior series: Celephais `egal_otpsi_chandrasekhar_20261027.wls:175–194`.
Its M=1 polynomial serves unchanged with sigma=-omega M; import it held.
Nearest BH root: Celephais `egal_bh_leaver.wl:19–21,32–38`; import unchanged.
Nearest numerical TOV: `m0_radial_qnm_evidence/chandrasekhar_disposable.f90:46–60`;
Fortran body cannot execute in Wolfram and uses enthalpy as independent variable;
this evidence script needs an arbitrary-precision radial interpolant.
No existing numerical polar shooting or complex-contour Zerilli body was found.

Initial resource observation: `sysctl vm.swapusage` used 2498.25 MiB;
latest Jetsam 2026-11-16 01:11:47 -0600, largest process clangd (about 10 h old).
No Wolfram process returned by `pgrep -fl 'WolframKernel|wolframscript'`.
Estimate <1.5 GiB (small 4x2 ODE state, interpolation history and exact 4x4
algebra; held polar proof precedent 1438 MiB). All runs use the 4 GiB watchdog,
one owned kernel, time(1), $HistoryLength=0 and 1200 s per section.

## R1 completed

Command: `/usr/bin/time -l /Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 4
wolfram/egal_fullgr_reference1d.wl symbolic > records/qnm/fullgr_reference1d_evidence/symbolic.log 2>&1`.
Exit 0; `R1_IMPORTED_LINEAR_ROWS={0,0,0,0}`, `ZERILLI_FIRST_JET=0`,
`ZERILLI_VACUUM_EQUATION=0`, `OUTGOING_POLYNOMIAL_IMPORT=0`, `R1=PASS`.
Falsifiers checked: nonzero imported-row difference and a nonzero vacuum
Zerilli residual. This checks the parameterisation, not the source's thirteen
Einstein/fluid identities again (`m0_general_omega_limits.md:77–105`).
2.03 s wall, launcher max RSS 93863936 B; watchdog sampled peak tree 0 MiB
(kernel finished between polls, actual kernel peak unmeasured), 0 swaps.
No equation was retyped for the integrated polar matrix or series recurrence.

## R2 completed (achieved equation accuracy stated explicitly)

Command: `/usr/bin/time -l /Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 4
wolfram/egal_fullgr_reference1d.wl exterior >> records/qnm/fullgr_reference1d_evidence/exterior.log 2>&1`.
Successful PID 98403, exit 0; 52.59 s wall, peak tree 387 MiB, launcher
93749248 B, 0 swaps.
`BH_DEPTH_RELATIVE=1.8447216360e-22` (depths 256,512, existing leaverSolve);
`M omega=0.3736716844180418357934920+0.08896231568893569828046093 i`.
The memory anchor, printed in the log, remains UNVERIFIED-FROM-MEMORY;
absolute difference 3.6738809220e-17, about 16 significant digits.
The same contour exterior agrees with an independent ingoing horizon series
at r/M=3: see `BH_CONTOUR_HORIZON_GAP`; bar 1e-18 passed.

At r/M=8, 8+4 exp(-i pi/4), 8+12 exp(-i pi/4), and the conjugate
incoming contour, normalized equation residuals 6.68e-24, 3.84e-29,
3.23e-29; WP50, integration goal26. This is a measured 23-digit residual
at the endpoint, not a claim of 50 accurate derivative digits.
Outgoing/incoming flux Wronskian signs opposite (`R2_WRONSKIAN_SIGN=PASS`).
Falsifiers checked: wrong flux sign, nonzero equation residual at the stated
accuracy, BH contour/horizon disagreement; zero frequency, order41 and l=1
refused. No stellar literature value used or checked.

Harness failures and discriminators (no mathematical row change):
- PID94610: parser/import failure candidates. Diagnostic names a comment;
  `r_*)` prematurely closed it, script :83 at that revision. Replaced by
  `rstar`; next invocation reached numeric checks. Exit0 was misleading
  because wolframscript's parser did not execute the final status; log retained.
  2.02 s, launcher188841984 B, tree missed by polling, 0 swaps.
- PID94849: CF truncation versus precision loss. At input70 digits the
  depth256 fraction returned precision26.95; input512 returned392.89.
  Harness :123–124 used too little precision. Reuse the existing
  leaverWorkingDigits/leaverSolve body, not a new CF solver. 2.02 s,
  launcher188841984 B, tree missed by polling, 0 swaps.
- PID95053: equation error versus interpolation derivative error. Exact
  polynomial identity R1 already zero; default interpolation gave off-mesh
  second-derivative residual1.1e-19 at goal32. Full-order interpolation gave
  off-mesh residual<4e-29 at goal26. Cause: exterior NDSolve :68–73 lacked
  InterpolationOrder->All at that revision. 34.37 s, tree288 MiB, 0 swaps.
- PID95560: raising goal to40 on length1000 hit100000 steps at t=699.09;
  uncompleted IF extrapolation, not an outgoing solution. TERM to that owned
  PID was deferred by Wolfram; it finished after PID98403 had started.
  This briefly violated the one-owned-kernel rule. Both ended; subsequent
  runs check completion before launch. Failed run236.63 s, tree968 MiB,
  0 swaps; no foreign kernel killed. Goal26/length400 is sufficient for
  the measured residual and does not exhaust MaxSteps.

## Star and imported numeric map

Command: `/usr/bin/time -l /Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 4
wolfram/egal_fullgr_reference1d.wl star > records/qnm/fullgr_reference1d_evidence/star.log 2>&1`.
PID874, exit0, 4.05 s wall, tree232 MiB, launcher93814784 B, 0 swaps.
`R1_NUMERIC_SUBSTITUTION` is exactly a zero4x4 matrix; the actual function's
renamed inputs invert to the held rows with ell=2,s=i omega. The regular
centre basis gives an exact zero4x2 residual in the leading1/r matrix.
NDSolve emitted precw for a boundary input a fraction of a digit below WP50;
the requested integration goal30 is lower. No suppression in this evidence.

Analytic EOS TOV: M=1.624225596066113963 solar geometric units,
R=8.102116805225542311 solar lengths =11.96430903174660557 km;
M_code=0.06535976371508003512, R_code=0.3260337980537311950.
Surface log enthalpy is zero at tracked precision; R>2M checked.
GRASS code length=sqrt(1e-15 c_cgs^2/G_cgs) cm,
time=0.0001224064480636431024 s (`src/para_panel.f90:173–182`).
Solar time from the EOS density conversion=4.925705235786883497e-6 s.
These rounded constants define this reference; no independent literature M,R.

R5 stored-background inspection, read-only command:
`ruby -e 'ARGV.each { |p| s=File.binread(p,74); puts [p,s[0,10],s[10,24].unpack("l<6"),s[34,40].unpack("E5")].inspect }' Res/res.rst Res/uniform.rst`.
Both magic GRASSRST01, version1, real64, ten fields. Header layout
`src/core/restart_format_mod.f90:39–56`, write :741–749 of
`src/theory/spin_integration_mod.f90`.
Res/res.rst:201x21, centre energy_code0.7999999999523545, axis ratio0.7,
Omega_e=Omega_c=0.7852071123024384. Res/uniform.rst:801x41,
centre0.7476559973625145, axis ratio0.7472187190123782,
Omega_e=Omega_c=0.8685210239692535. Neither is the requested nonrotating
energy_code2 star. No matching stored background in Res/ or Cont/; GRASS
target M,R unavailable without a prohibited run. The tailed table EOS differs
from the analytic EOS below its first tabulated row; equality is not assumed.

## Interior/exterior harness calibration (before root certificates)

In fmode.log, PID1365 supplied one mismatch at wM=0.1+0.0001i after about
100 s; stopped by owned PID KILL after151.69 s (tree203 MiB, 0 swaps).
Two cost candidates: large algebraic matrix evaluation versus exterior
integration. Factoring the imported coefficients reduced LeafCount9699 to2292;
timed PID4286 interior25.397517 s, exterior<2 s. Factor is exact algebra on
the imported body; no second polar equation body. No tuning sweep.
PID3350 diagnosed a Switch arity error from a missing comma at diagnostic
branch end (:297 then); 2.02 s, launcher190808064 B, tree missed, 0 swaps.
The final harness also rejects an unevaluated Switch result before exit0.

New coverage guard exposed a previously silent endpoint assumption: candidates
were failed integration versus an interpolant not covering its requested
endpoint. PID4849 printed exterior domain[0.0413045963382350,400] without a
MaxSteps/convergence warning. The caller at exterior's sol[0] was extrapolating.
Integrate to t=-1, retain matching at t=0; PID5161 domain[-1,400], coverage
guard passes. This changes only endpoint coverage, not the complex contour
or equations. Kernel completion was checked before each next launch.
PID4286:28.36 s, tree212 MiB; PID4849:4.05 s, tree191 MiB;
PID5161:4.05 s, tree191 MiB; each0 swaps. Their logs are retained.
The earlier R2 result predates this guard. Final guarded R2 confirmation is
complete: `fullgr_reference1d_2.md:85–96`, PID51830, strict interior points
and actual coverage (no endpoint extrapolation).

Additional reuse inspection found the existing numeric coefficient loop at
Celephais `egal_otpsi_chandrasekhar_20261027.wls:63–72`. It now serves
unchanged through held imports of ac[0], get, pa,pb,pc and the Do loop;
the initial local recurrence implementation was removed. The source's
assert (:32–33), Schwarzschild f and Zerilli potential (:98–107) are also
imported, with numeric inputs scoped by Block. No duplicate of those bodies.

Continuation: [root certificates and final scope](fullgr_reference1d_2.md).
