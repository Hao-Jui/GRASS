# Physical stationary f-mode implementation — 2026-11-13

Owner requests completion, pure Fortran and existing naming/style. m=0 remains
deferred. Integrate FIX2=neutral in existing shooting, FIX1 mass retained.

1. Verify the SF tensor ansatz and canonical Euler linearization with
   watchdog Wolfram and the independent equation audit required by AGENTS.
   Final choice: gauge73 plus reduction88, derived from definitions48/51/57.
   Literal91 violates that gauge; no published erratum has been established.
   Retain this explicitly labelled approximation, never mix tensor signs.
2. Reuse existing grid, EOS, radial stencils, quadrature, interpolation and
   LAPACK. Add direct linearized metric/Euler equations, factor the fixed
   background operator once and solve all Eq94 trial RHSs together. Angular
   quadrature uses shared Gauss-Legendre positive nodes, sin^m axis factors and
   even polynomials in mu². Centre/infinity h=0; tr is an angular equation.
   Reuse regrid_fields for nonuniform angular interpolation, shared Bernoulli
   evaluation and surface-fitted Gauss integration of C33. Restrict to smooth
   barotropes with negligible surface density; reject density interfaces.
   Neutral equilibrium convergence checks existing radius AND metric update
   norms. Diagnostic: fixed-coordinate field updates 3.8e-5 after radius-only
   convergence; see the physical solver evidence record. Other runs unchanged.
   Dense reference at 801x12 completed but used ~6 GiB and minutes. Reorder
   unknowns by radial shell/angular node/field and reuse LAPACK general-band
   LU, preserving the same coefficients/stencils. Search dgbtrf/dgbtrs/dgbmv/
   banded across src and Legacy found no general-band solve. Existing dpbsv
   interface requires a positive-definite symmetric matrix and cannot serve
   this nonsymmetric operator. Compare to the saved dense executable before
   rerunning physical convergence. No new factorization/multiply body.
3. Connect responses to C33 projection and field-overlap branch selection.
   Return normalized fields, physical retained/omitted Einstein, Euler,
   normalization, continuity and surface residuals. Preserve fixed references
   during Jacobian/line-search trials; refresh final equilibrium/mode together.
4. First N=1,m=3 Newtonian and relativistic benchmarks using existing polytropic
   EOS generator and equilibrium solver; then cover m2..5 only after one
   convincing benchmark. Vary spatial and trial spaces independently; report
   approximation defects separately. No broad EOS/theory surveys.
   m4/5 fine-grid relativistic thresholds disagree with SF. Literal91 tensor
   comparison changes m4 negligibly; next discriminate angular curvature by
   n_mu12 versus16 on one fixed m5 background, not another root sweep.
   Completed: local slope662.13 translates the angular change to only.01573%
   in spin; background angular41->81 changes spin.00638%. Neither explains
   the4% m5 gap. No more resolution sweeps without a new discretization
   hypothesis. m2 now passes local residual guards with28 trials but misses
   SF by5.6% in T/|W| and lacks Newtonian identity. Record these branches as
   unfinished rather than attributing their gaps to approximation without proof.
   Large-trial normalization: raw U outside the fluid exceeds1e165; squaring
   before applying its zero weight produces NaN. Reproduced with tiny local
   normalization error3.6e-14 and finite weighted norm1.000226. Owner approved
   multiplication-order fix and continued validation; reuse continuation's
   sqrt(weight)*field pattern and add a physical high-trial regression.
5. Extend existing tests/build/parameter schemas, check refusal/spurious paths
   and known-good equilibrium output, record evidence/HANDOFF/memory and commit
   locally. No push, branch creation or third-party changes.

Reuse search: rg for Christoffel/Ricci/Riemann/covariant/Einstein, derivative
stencils, quadrature/interpolation, EOS/polytropic bodies and LAPACK across src,
tests, eos and Legacy_branches. New planned functions and nearest bodies:
- metric coefficients/connection/linearized Ricci, Euler response and retained
  metric assembly: new stationary_metric_mod; no existing 4D tensor or linear
  fluid response body. constrain_mod:45-60 computes a spatial Hamiltonian scalar;
  ope_eq_mod:163-185 is an axisymmetric scalar Laplacian and cannot supply them.
- Physical solve, result validation and output in nonaxisymmetric solver/common
  constraint: existing make_trial_functions, project_energy_conservation and
  find_projected_mode are called, not copied. No new equilibrium/root solver.
- Expose ope_eq_mod.deriv_s_and_ss_1d:197-277 unchanged (callers deriv_rr and
  laplacian paths); no new radial derivative body. Angular derivatives use
  spectral_hub_mod.barycentric_diff_matrices:175. Quadrature gauss_legendre:55
  and toolkit_mod.integrate_profiles:288. Existing interp:186 assumes a uniform
  9-point stencil; nonuniform background angular interpolation must use the
  existing spline/PCHIP owner or parameterise the existing barycentric body.
- Repeated factors add dgetrf/dgetrs declarations beside dgesv:35; use linked
  LAPACK, no local LU implementation.
- Polytropic benchmark generation parameterises existing gamma_tab:51-90,
  never adds a second EOS-table generator or neutral-only EOS backend.

Before shared edits enumerate all call sites. New run-defining choices live in
both parameter panels (ignored production / tracked CI), echoed in output;
test settings live in test drivers. Linearized Euler 4x4 factors are real with
phases du=(T,iVr,iVtheta,Vphi). Physical inertia frequency is fixed to zero;
stellar spin follows the equilibrium solved by existing h_center/r_ratio.

Resource plan: dense metric operator n=2*(SDIV-2)*n_mu, two n² double matrices
plus factors/work ~16n² bytes; 201x6 -> n2388 -> 92 MB, 401x8 -> n6384 ->
652 MB, plus fields and compiler <1.5 GiB. Refuse size estimates above 8 GiB.
One job at a time, -j1, OMP/VECLIB threads1. First new jobs use time -l;
symbolic work uses Formosa watchdog cap2GiB, no substitute on license failure.
Check swap/Jetsam before dispatch. Increase resolution only to decide measured
convergence or distinguish a formulation/surface/branch failure.
