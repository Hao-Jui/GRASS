# Integrated m>0 neutral implementation — 2026-11-13

Owner scope: pure Fortran; existing coding style/names; production calls through
SHOOT_2D/FIX2="neutral", FIX1 mass retained; m=0 deferred. Reuse current owners.

1. Inspect source owners/callers, build order, panel schema and tests. Verify SF
   trial/projection/metric equations with the primary paper, a watchdog-limited
   Wolfram script, and the independent equation audit required by AGENTS.md.
2. Implement tested numerical/physical components under src/neutral and
   tests/neutral: SF trial basis, C33 energy projection and nonsymmetric null/
   branch diagnostics. Extend shared LAPACK interfaces only for routines used.
   Expose the existing angular derivative stencil without the spherical
   equilibrium shortcut; preserve every current caller's behavior.
3. Wire the common constraint entry to existing FIX2 evaluation routes and
   final shooting validation, with unsupported/unfinished physical paths
   failing explicitly. Never substitute Kepler/Cowling/a manufactured operator
   or a fitted threshold for the Einstein-fluid equations. No numerical
   critical model may be reported until the physical BVP and checks exist.
4. Complete verified two-field tt/tr assembly, EOS response, oblate free-surface
   and vacuum conditions when their derivation and symbolic checks permit;
   retain approximate-equation defects separately from discretization error.
   If a prerequisite is blocked, complete unaffected components and record the
   exact remaining physical implementation without claiming a working solver.
5. Add explicit source/test integration to production/CI CMake and sequential
   Make. Test algebraic and manufactured limits, invalid inputs and branches,
   m=0 rejection, actual FIX2 dispatch and unchanged existing paths. Physical
   validation starts with the first convincing Newtonian/relativistic f-mode
   benchmark, not a broad survey.
6. Record source, derivation/audit evidence, measured checks/resources and
   remaining work in records/neutral, HANDOFF.md and project memory. Commit
   locally; do not push or create a branch.

Callers before shared edits:
- deriv_m_sub: deriv_m_vec, deriv_sm_vec and spin_integration_mod background
  derivatives (:72-75,84,496); no other source/test callers found by rg.
- lapack_interfaces_mod: existing imports remain unchanged; new routines must
  keep the current real64/double-precision ABI and linked backend.
- FIX2: 2D evaluate_solution + its Jacobian; 1D evaluate_solution_rp + Jacobian
  and line-search callback; shoot_single final refresh; SHOOT_FIX1_HC ignores
  FIX2 and must not accept neutral without evaluating it.

Resource estimates: sequential full Fortran build <0.3 GiB peak (prior 0.13
GiB); small kernel tests <0.1 GiB, arrays O(121*17*9*8) <0.2 MiB; symbolic
polynomial/4x4 contractions expected <0.5 GiB, watchdog cap 2 GiB. One job at a
time, OMP/VECLIB threads=1. Current swap 5480 MiB and Jetsam report at 09:36;
no dense physical operator/sweep launched on this loaded machine. Use time -l
for first job of each class; stop symbolic work on LICENSE-BLOCKED, no SymPy.
