# Neutral-mode solvers

Status: implementation plan, 2026-11-13. The owner selected pure Fortran for
both neutral-mode solvers, superseding the initial C++ proposal. No neutral
operator, eigenfunction or numerical benchmark has been implemented yet.

## Module boundary

Place the production modules under `src/neutral/`. Keep the two physical
systems separate, with a small shared background and numerical layer:

```text
src/neutral/
  neutral_background_mod.f90
  neutral_eos_mod.f90
  neutral_grid_mod.f90
  neutral_linear_algebra_mod.f90
  neutral_result_mod.f90
  nonaxisymmetric/
    stationary_metric_mod.f90
    energy_projection_mod.f90
    f_mode_continuation_mod.f90
  axisymmetric/
    radial_pulsation_mod.f90
    displacement_constraints_mod.f90
    axisymmetric_einstein_fluid_mod.f90
    quasi_radial_continuation_mod.f90
tests/neutral/
  nonaxisymmetric/
  axisymmetric/
```

These names describe proposed responsibilities, not empty modules to create
in advance. Use `precision_mod` and explicit Fortran module interfaces; no
foreign-language bridge is needed. Add explicit source lists to CMake and the
topologically sorted Make build as each implementation lands.

### Background contract

Provide a returning equilibrium solve/export entry for the sequence driver.
The existing OneModel wrapper terminates at
`src/core/starting_model_mod.f90:78`, and its SHOOT_2D path changes a spherical
starting ratio at line 52. Preserve the existing executable behavior while
giving the neutral driver an explicit returned status and control of its
background requests.

Export an owned background derived type after equilibrium finalization, with
explicit `intent(in)` access in perturbation routines. Include coordinates and
mapping, metric potentials with documented conventions, angular velocity,
energy and pressure, rest-mass/baryon density conventions, specific enthalpy,
EOS response, surface location, global properties, units and provenance.
Check equilibrium convergence, GR theory, uniform rotation and supported cold
smooth barotropy before accepting a model. Do not retain pointers into
temporary equilibrium workspace or use an unlabelled restart as a complete
EOS/units contract.

Keep stored log enthalpy separate from the specific enthalpy in
`j = h*u_phi`. Compute `dp/de` from the same EOS interpolation used for the
equilibrium; verify first-law consistency and the matching adiabatic response.
The existing `sound_speed` array covers only angular column 1. Analytic
polytropes are the initial reference EOS; table interpolation is an additional
error source to control rather than hide in a benchmark comparison.

### Grid and algebra contract

The equilibrium coordinates and quadrature may be useful, but their symmetry
shortcuts require separate validation. In particular,
`src/theory/spin_derivatives_mod.f90:57-60` forces every angular derivative to
zero when the background is spherical. Perturbation derivatives must preserve
angular structure on that background. Verify component-specific equatorial
parity, m-dependent axis regularity, centre conditions, the oblate free
surface and vacuum exterior conditions before reusing a stencil or basis.

Reuse the linked BLAS/LAPACK through the existing Fortran interfaces, extending
those interfaces only for routines actually needed. Do not assume a positive
definite or symmetric operator. Estimate matrix storage before selecting a
direct, sparse, banded or iterative representation; a dense full-grid matrix
is not the default. Factorizations/preconditioners belong to an explicit
background/m/gauge/grid/boundary-condition context and are invalidated when
any defining input changes.

## Nonaxisymmetric f-mode neutral points

Implement the stationary inertial-frame, m>0 Einstein-fluid problem following
[Stergioulas & Friedman](https://arxiv.org/abs/gr-qc/9705056). The initial
reduction retains two metric functions, h and L-hat, plus the fluid trial
function. It is a labelled approximation to the full perturbation system.

For each fixed background and m, assemble the metric operator once, reuse it
across trial-function right-hand sides, construct the energy-conservation
matrix and reconstruct its right null vector. The paper's projected matrix
is nonsymmetric. Use scaled rank-revealing diagnostics without silently
symmetrizing it; determinant magnitude alone cannot establish a mode.

Identify the polar l=m branch from Newtonian neutral thresholds and continue
its normalized eigenfunction using physical-field overlaps and nodal/angular
structure. Begin with the N=1, m=3 Newtonian and relativistic reference cases;
then cover m=4,5 and a sufficiently stiff Newtonian seed for m=2. Newtonian
N=1 must not produce an m=2 neutral point before mass shedding.

Vary spatial resolution and trial-space dimension independently. Report
retained Einstein/fluid equation residuals, free-surface/exterior defects and
omitted Einstein-equation residuals separately. The latter characterize the
two-metric-function approximation; they need not vanish under refinement.
Keep background, spatial, trial-space and root-location errors distinct.

## Axisymmetric quasi-radial F-mode neutral point

Derive a separate regular displacement-based Einstein-fluid system. The
nonaxisymmetric velocity inversion and projected matrix are singular in the
m=0 zero-frequency limit and are not the axisymmetric formulation.

Retain enough displacement, velocity/angular-velocity and metric variables
to avoid division by a vanishing frequency. Enforce baryon conservation,
adiabaticity and the local Lagrangian condition `Delta(h*u_phi)=0`, allowing
local angular-velocity perturbations. Derive and verify the cold isentropic
circulation constraints and treatment of fluid relabelings and gauge
directions; [Green, Schiffrin & Wald](https://arxiv.org/abs/1309.0177) supplies
the constraint framework, not a ready discretized eigenvalue solver.

Track the fundamental radial branch from the nonrotating problem through
rotation to its physical zero-frequency limit. Use that continuation and
constraint residuals to distinguish the mode from unrestricted neighbouring
equilibria and trivial/gauge solutions. A neighbouring-equilibrium tangent
must not be rejected merely for being a tangent if it is a physically
admissible F-branch neutral solution. Derive the frequency-dependent operator
before assuming a particular generalized eigenproblem or symmetry.

First reproduce the full-GR nonrotating radial F frequency and its zero at
maximum mass for a matching barotropic perturbation EOS. Then validate one
rotating sequence with `p=100*rho0**2`, `e=rho0+p` in `G=c=M_sun=1` units
against [Takami, Rezzolla & Yoshida](https://arxiv.org/abs/1105.3069), retaining
their fit/extrapolation uncertainty. Record the constant-J mass turning point
as a separate diagnostic, never as the definition of dynamical neutrality.

## Delivery order and acceptance

1. Background/EOS/grid contract and manufactured derivative/parity checks,
   including nonradial angular data on a spherical background. Preserve known
   equilibrium results and reject unsupported backgrounds or inconsistent EOS.
2. One convincing nonaxisymmetric benchmark, with independent spatial and
   trial-space convergence, reconstructed fields and residuals. Reject m=0
   explicitly in this solver. Continue the identified branch to a published
   relativistic point before expanding coverage.
3. Independently verified regular axisymmetric equations and constraints,
   nonrotating radial benchmark, then one published rotating neutral sequence.
   Challenge the solver with gauge/relabeling directions and unrestricted
   equilibrium variations as well as the physical branch.
4. Broader EOS or theory surveys follow only after both formulations pass
   their benchmarks.

Each accepted result contains the critical equilibrium, continuation history,
normalized physical eigenfunction with phase/sign convention, reconstructed
metric/fluid fields, equation and conservation residual norms, boundary
defects, spurious-solution checks, grid/trial parameters, numerical uncertainty
and an explicit approximation label. Residuals must test physical equations
beyond the projected algebraic null equation. Initial benchmarks set numerical
acceptance thresholds against source accuracy and measured convergence; no
unsupported universal tolerance is claimed in advance.
