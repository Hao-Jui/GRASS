# Zero-density EOS continuation — 2026-11-15

Start HEAD/dev: c30430899052dfba235c159feb55dbab15096ad9.
Detached worktree /Users/horay/ptmp/GRASS.wt/eos_tail only; no agents,
branches, pushes, owner-panel edits, or HANDOFF edits (explicit brief).

## Plan before edits

1. Save complete API/surface inventory and reuse search. Preserve floor arithmetic.
   Build the base archive once, same Release flags, in build-eos-base;
   capture GR uniform properties, neutral physical-mode data, full-precision
   TOV/Love output. All build/run outputs ignored; enduring evidence here.
2. Implement one eos_tail_state body in eos_mod; extend existing slope,
   interpolation/API and Brent routes. Thin consumer surface handling and
   explicit refusals only. Tracked CI panel gets eos_low_density_mode.
3. Exact Wolfram identities (G1), extended test_eos (G2/G3/G5), explicit
   refusal cases (G4). Commit completed implementation/check group.
4. Commit before one serialized landing row list: complete existing ctest
   (regression preservation), three byte comparisons (bitwise), two paired
   floor/tail measurements (G7), final shared-route inventory. Record numbers
   and limitations, commit evidence. Stop on specified G3/G6/design/budget bars.

## Landing rows (serial, once after implementation commit)

- Acquire /tmp/GRASS-suite.lock.d with own PID; dead-owner takeover only.
- G1: watchdog Wolfram exact script, 4 GiB cap, once.
- G2/G3/G5: test_eos extended in place, once after focused development checks.
- G4: Gamma, a, first-row PT, and every explicit consumer refusal; nonzero+message.
- G6: full ctest once under /usr/bin/time -l; existing references unchanged.
- G6 bitwise: cmp base/new named GR uniform properties, physical neutral data,
  full-precision TOV/Love lines (three output artifacts, same test instrumentation).
- G7: CI GR uniform MPA1 and N1 neutral equilibrium, floor/tail, existing globals
  and surface shift; no bar or optimisation. Include TOV tidal junction in both modes.
- Shared route: repeat inventory; classify every remaining surface decision.
- Release lock on exit; ctest summary is suite completion.

## Resource estimates

Build <1 GiB (two compiler jobs); suite recorded prior peak 142 MB.
Wolfram simple scalar expressions: estimate <1 GiB, watchdog limit 4 GiB.
Neutral dense matrices use existing fixture sizes and serial OMP/BLAS=1;
first run of each new class timed. No job >10 GiB, combined <20 GiB.

## Reuse search and functions

Search: rg -n -i '\b(e_at_p|p_at_e|p_at_e_dual|n0_at_e|n0_at_h|e_at_h|p_at_h|h_at_p|pe_at_h|pressure_derivative_n|loadEos|enthalpy_min)\b' src tests -g '*.f90'.
Search: rg -n '\bbrent_core\b' src tests; rg -n 'polytrop|endpoint_slope|pchip_slopes|interp_eos_pair' src eos tests.
New production body planned: eos_tail_state only. endpoint_slope (eos_mod:165)
and pchip_slopes (:126) already compute endpoint slopes and will be reused.
interp_eos_pair (:307) evaluates log-Hermite tables, cannot evaluate a
zero-density analytic continuation. make_gamma_tab (eos/Polytrope:25,81-83)
is an offline table generator, not a callable runtime state/inverse/derivative
route; its analytic formulas supply known-answer tests, not a second runtime body.
brent_core (src/tool/brent_mod:20) reused with optional relative tolerance;
existing callers in find_omega_e (:189), zbrent_rot (:213), stationary_f_mode
(:419), test_brent (:17,26), test_m0_radial (:141), test_m0_rotating (:102,268,270).

## Parameters

Tracked tests/CI/para_panel.f90 beside eos_file:
`character(len=5) :: eos_low_density_mode = 'floor'`.
Owner must add that exact line to their untracked src/para_panel.f90.
Local worktree builds explicitly select the tracked CI panel for production.
No new comments in parameter files; no environment selector.

## Evidence and results

Implementation and measured results are below and in eos_tail_results.md;
landing is blocked by the MPA1 inverse bar and stationary surface kinematics.

G1 command (once):
`/usr/bin/time -l /Users/horay/ptmp/Formosa/developer/wolfram_run.sh -m 4 wolfram/egal_eos_tail.wl`.
Output: `EOS_TAIL_EXACT {0, 0, 0, 0, 0, 0, 0, 0, 0}`; exit 0.
Surface exponents N and N+1. 2.02 s wall, 0.80 user + 0.09 sys,
188923904 bytes maximum RSS, zero swaps. Watchdog sampled 0 MiB because the
kernel completed before its next poll; /usr/bin/time captured the peak.
`pgrep -fl WolframKernel`: empty after completion. No independent agent
used, as explicitly prohibited by the brief.

Base archive build: `git archive HEAD | tar -x -C build-eos-base/source`;
CMake Release, tracked CI parameter panel, `cmake --build ... -j 2`.
23.96 s wall, 42.41 user + 5.47 sys, peak RSS 295010304 bytes, zero swaps.
Baseline TOV unit output format only changed to ES26.17 in private archive;
no baseline production code changed. Base neutral capture initially inherited
GRASS_E_CENTER=0.8e15 and failed its benchmark. Candidates: baseline regression
or capture override. Discriminator: unset override, same fixture. Passed with
PHYSICAL_STATUS 0, epsilon_bar 0.3399999999880577 and T/W 0.04542949239874076;
cause tests/CI/para_panel.f90:278-282 apply_runtime_overrides called by
physical_f_mode_driver:41. Harness corrected, not production code.
A new build was interrupted after a competing Ninja appeared; only own
process IDs were terminated. Subsequent builds wait for all compiler/build
processes before starting. Swap usage was stable at 2546.25 MiB, both completed
base jobs recorded zero swaps; no memory-heavy work stacked.

First focused diagnostic (needed to decide inverse implementation), test_eos:
join max 2.8773e-15; tail first-law max 2.2205e-16; strict analytic N1 max
2.2205e-16. Failed inverse and centred derivative comparisons. Inverse
candidates: wrong tail state / root tolerance, or independent inverse PCHIP.
Discriminator: analytic inverse checks passed; h->n->h on the tail <9.51e-16,
while p->h->p was 3.2414e-9 (MPA1), 6.2837e-6 (N1), and p->e->p at MPA1
1.0561e-11. Cause: initial h_at_p at eos_mod:581 and p_at_e:507 used separately
fitted inverse cubics rather than inverses of forward cubics. Revise first
implementation attempt: parameterise existing interp_eos with inversion using
existing brent_core; no second interpolation or root solver body.
Derivative candidates: AD chain error / tail formula, or printed-energy jump.
Discriminator: AD first law <2.23e-16; MPA1 printed e jump 6.66348e-12 divided
by the centred stencil's 2e-5 width predicts 3.33174e-7, measured 3.33113e-7.
Cause: transition between accepted tail e=n*h-p and printed table energy in
p_at_e at initial eos_mod:501. Join derivative tests use one-sided finite
differences (centred on either side); a centred difference through a reported
discontinuity does not measure either one-sided derivative. No table energy
is reconciled, edited or silently renormalised.

Inverse revision compiled but a diagnostic crashed. Candidates: callback
ABI/trampoline or unintended recursion. LLDB `run`, crash `bt -c 16` showed
repeated energy_residual -> p_at_e_dual -> brent_core frames (not a callback
instruction fault). Cause: eos_mod:432 selected table inversion for a Brent
trial n above the join; energy_residual:486 had forwarded an absent parameters
argument, so a tail-energy residual escaped onto the table and re-entered
itself. Fix: explicitly pass that residual's (Gamma,K,a) to the same body,
keeping all energy-root trials analytic. No second tail formula added.
LLDB peak 955187200 bytes; zero swaps; both debuggees terminated by debugger.

N1 inverse endpoint failure: candidates invalid target versus a root already
at an endpoint but geometric bracketing sampling outside its monotone domain.
Discriminator printed log(p_left), log(p_right), log(p1): all exactly
-57.0826312267068374 for N1 (MPA1 all -42.4013467517802596). Target is exactly
an existing endpoint, so the shared inverse now returns that known endpoint
without bracketing. This changes only the optional inverse route.
Remaining MPA1 p->e->p failure 1.0558887098e-11 after inversion revision;
p->h->p 1.5544e-15, h->n->h 1.6072e-15; derivatives 1.1973e-10.
Owner ruling requested: keep 1e-12 inverse bars away from the accepted
6.66348e-12 energy overlap and report it, permit runtime endpoint energy
adjustment, or stop without landing. No dependent landing verdict until answer.

## Implementation scope (pending the overlap ruling)

One new runtime EOS body: eos_tail_state (eos_mod:428); its energy_residual
callback only calls that body with fixed parameters. Existing interp_eos
(:353) gains optional inversion; interpolation_residual calls the existing
Hermite evaluator, not a new interpolant. Existing brent_core gains optional
relative_tol, default expression unchanged. Optional n0_at_e dn_de reuses
existing AD, and optional e_at_p surface selects the shared surface limit.
TOV gains an optional reported surface_correction; all TOV callers are
sphere_mod:48 and tests/unit/test_tov_love:37 (rg certified).
All n0_at_e and e_at_p callers are enumerated by the initial complete inventory.
No generator added; strict analytic fixture drives the same runtime body with
exact Gamma=2,K=100,a=1. New unit-only subroutines: tail_checks, analytic_checks,
refusal_case (tests/unit/test_eos). No Python, helper worktree or agents.

Tail-mode endpoint tangents in all existing interpolants are set to the same
thermodynamic tangent; interior table nodes and all printed table values stay
unchanged. Independent inverse cubics are used only by floor mode; tail mode
inverts the existing forward cubic. The original table energy inconsistency
remains explicitly reported. The EOS owns pressure/energy surface thresholds;
floor uses the original constants, tail uses zero. enthalpy_min is the surface
stored log enthalpy. Its stable evaluation is anchored at the join rather
than subtracting rounded h and a at each query. Surface p=e=n=cs2=0; negative
p/e or H below the surface returns that state, nonfinite inputs return NaN.

Static tide's half-weight surface response is untouched. It now samples the
common tail just inside the surface instead of the finite first-row state;
(e+p)/cs2 can have a finite N=1 limit even though e,p,cs2 vanish. Numerical
static-tide and scalar-tensor tail coverage remain UNVERIFIED.

Required owner panel line remains:
`character(len=5) :: eos_low_density_mode = 'floor'` beside eos_file.
No owner production panel has been touched. Current CMake builds use
`-DGRASS_PARAMETER_PANEL=$PWD/tests/CI/para_panel.f90`.

The implementation commit is reviewable but NOT approved for landing while
G2's overlap interpretation remains unresolved. Independent checks are
separated as `bash records/eos/run_eos_tail.sh checks`; the required full
suite is `... suite`; paired tail measurements are `... measure`. Each
acquires/releases the same PID-owned suite lock. Each row is run once.

G4 first nine refusal rows returned the requested nonzero+message. Radial
fixture crashed before the refusal: candidates uninitialised test grid or
refusal implementation/ABI. LLDB proved a null load at solve_radial_neutral+352;
radial_neutral_mod:51 counts s_gp before radial_background. refusal_case had
only loaded an EOS, not initialised para_mod's grid storage. Fix the harness
with initialize_theory before that one call; no production behaviour changed.
The remaining constructor refusal and bitwise rows had not run on this exit.

Returning the exact endpoint fixed the N1 join inverse; the next failure was
an off-endpoint inverse inside the first cell. This separates invalid targets
from geometric trial points leaving the table's domain. Second inverse-bracket
fix: bound only the inverse callback's lower domain to row one, and bound the
returned inverse accordingly; the analytic continuation still has one body.
This is a numerical inverse-domain bound, never a consumer EOS cutoff.

One repeated EOS diagnostic accidentally used the previous binary while its
rebuild was still waiting on an external Ninja job (source 22:39, binary
22:35). It supplies no evidence about the second bracket fix. A duplicate
queued build was cancelled before either started; retain only the latest
pending rebuild. At that point the second bracket fix remained UNVERIFIED;
the subsequent current-binary result below supersedes that temporary status.
No claim is based on the stale-binary run.

Current-binary discriminator after the second bracket fix:
`/usr/bin/time -l build-eos-tail/tests/test_eos` (diagnostic, not full suite).
N1 inverse errors p-e-p 8.2157e-15, p-H-p 3.3307e-16, H-n-H 2.0240e-15;
no bracketing failure. MPA1 p-e-p 1.0560441410e-11 remains the only failed
assertion (69 passed, 1 failed); p-H-p 1.5544e-15, H-n-H 1.6072e-15.
Actual table-side Gamma is sampled above max(e1,e_tail_join); continuity
error 9.8111e-16 (MPA1), 3.3307e-16 (N1). First-law maximum 2.2205e-16;
AD/finite-difference maximum 1.3252e-10. Strict analytic N1 maximum 2.2205e-16.
Wrong-Gamma continuity error 3.8489623840e-7 exceeds 1e-12 (MPA1);
N1's near-zero-pressure wrong-Gamma difference is only 1.6898e-13 and is not
a useful discriminator. This does not change the specified MPA1 wrong-variant
gate. Peak RSS 8601600 bytes, 0.14 s wall, zero swaps.
The unchanged inverse assertion is deliberately still failing: no approval
to waive or alter its join-overlap interpretation has arrived.

Final stop, 2026-11-15: the N1 tail equilibrium converged, then its physical
mode failed. Candidates were vacuum endpoint kinematics or a nonfinite
interior projected system. LLDB stopped in project_stationary_trials's call
to prepare_stationary_point with e=p=cs2=0; then at find_projected_mode with
NaN constraint rows and finite sampled entries of A and gram. Source:
stationary_metric_mod:51 leaves vacuum u, grad_log_ut, sigma_ut zero;
stationary_f_mode_mod:353-355 forms surface_X by dividing 0/0 by sigma_ut;
f_mode_continuation_mod:34 refuses the nonfinite constraints. This is a
surface kinematic limit, not an alternative EOS formula. No speculative
solver fix or consumer-local tail formula added. Proposed ruling: explicitly
refuse tail physical modes and defer the kinematic limit, or authorise that
separate design. Both this ruling and the energy-overlap ruling are pending.
The brief's design-change stop applies; no landing approval is claimed.
Complete gate numbers, G7 globals and final inventory are in the result and
inventory records. No HANDOFF edit, branch, push, or owner-tree mutation.
