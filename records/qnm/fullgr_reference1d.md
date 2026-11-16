# Disposable l=2 polar reference — 2026-11-16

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

R2 and stellar numerical checks pending; no stellar/literature value verified.
