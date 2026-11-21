# Neutral-mode solvers

Status: physical two-field implementation, 2026-11-13. Pure Fortran metric and
fluid responses, energy projection, normalized eigenfunctions and physical
residuals are integrated with central shooting. N=1,m=3 Newtonian and
relativistic benchmarks, spatial/trial refinement and a fixed-mass search pass.
The m=4,5 relativistic thresholds disagree with the published values beyond
their quoted accuracy; m=2 passes the local conservation checks with 28 trials
but lacks Newtonian branch identification and misses the published threshold. The
difference from SF98 was closed 2026-11-14 as a literature-level uncertainty
(records/neutral/m45_gap.md); no independent m=4,5 reference exists. Measurements and limits are in
[physical_fmode.md](../records/neutral/physical_fmode.md).
The owner requires direct integration with GRASS's existing infrastructure;
background, EOS, grid and linear-algebra services retain their current owners.
The production entry is `run_task=shoot`, `FIX2="neutral"` in the existing
shooting solver. It is not a separate task or standalone equilibrium driver.
Current scope is the m>0 nonaxisymmetric f-mode solver. The owner deferred
all m=0 derivation and implementation until that solver is complete and
validated; retain the axisymmetric requirements below for that later work.
Owner ruling 2026-11-15: the deferral is lifted for the zero-frequency m=0
neutral point formulated as a fixed-N(j) linearized equilibrium (derivation
lane only, see HANDOFF.md). Steps 2a-2c implemented the zero-frequency m=0
point for the generated N=1 polytrope only (records/neutral/m0_tangent.md,
m0_radial.md, m0_rotating.md): `axisymmetric/axisymmetric_neutral_mod.f90`,
dispatched for `neutral_m=0`; realistic tables are refused pending an owner
ruling. The general-frequency m=0 operator remains outside this plan's scope.

## Module boundary

Place new neutral physics under `src/neutral/`. Reuse existing infrastructure
through ordinary `use ..., only:` module interfaces. Do not create parallel
`neutral_background_mod`, `neutral_eos_mod`, `neutral_grid_mod` or
`neutral_linear_algebra_mod` services. Bodies shared with `src/qnm/` (grid and
quadrature, trial basis, stationary metric, projected-mode continuation) live in
`src/perturbation/`, which both `src/neutral/` and `src/qnm/` use.

```text
src/perturbation/
  perturbation_grid_mod.f90
  trial_functions_mod.f90
  stationary_metric_mod.f90
  f_mode_continuation_mod.f90
src/neutral/
  neutral_constraint_mod.f90
  neutral_result_mod.f90
  nonaxisymmetric/
    stationary_f_mode_mod.f90
    energy_projection_mod.f90
  axisymmetric/
    axisymmetric_fluid_rows_mod.f90
    radial_neutral_mod.f90
    axisymmetric_neutral_mod.f90
tests/neutral/
  test_neutral_trial_functions.f90
  test_neutral_energy_projection.f90
  test_neutral_continuation.f90
  test_neutral_derivatives.f90
  test_neutral_dispatch.f90
  test_neutral_dispatch.sh
  test_stationary_metric.f90
  physical_f_mode_driver.f90
  test_physical_f_mode.sh
```

The nonaxisymmetric files exist; the axisymmetric filenames describe later
responsibilities, not empty modules to create in advance. The new code owns perturbation equations, constraints, boundary
conditions, trial projection, mode continuation, residuals and mode results.
It does not own a second equilibrium engine or numerical utility library.
The `axisymmetric/` modules hold the zero-frequency m=0 rows, the radial
(2b) and the rotating (2c) residuals; tests are `tests/neutral/test_m0_*`.

### Existing infrastructure and integration points

| Service | Existing owner | Neutral solver integration |
|---|---|---|
| Precision and current background | `precision_mod`, `para_mod` | Use `wp` and the converged metric/fluid fields, grid arrays, units and model parameters. Pass background arrays as `intent(in)` to the physical operators. |
| Initial model and equilibrium continuation | `starting_model_mod`, `sphere_mod`, `rotation_solver_mod`, `analysis_mod` | Reuse `initialize_starting_model`, its existing spherical/restart initialization, `rotation_solver` and `solution_properties`; do not implement another TOV or rotating-equilibrium solver. |
| EOS and response | `eos_mod`, `ad_mod` | Reuse `loadEos`, `p_at_e`, `p_at_e_dual`, `n0_at_e`, `e_at_h`, `p_at_h` and `pe_at_h`. Add any necessary shared analytic-polytrope or response entry to this API, not to a neutral-only EOS backend. |
| Coordinates, quadrature and angular differentiation matrices | `grid_mod`, `spectral_hub_mod`, arrays in `para_mod` | Reuse `make_grid`, coordinates/mapping conventions, `D_mu`, `D2_mu`, quadrature builders and weights; select valid component parity and axis conditions in the perturbation assembly. |
| Derivative stencils and harmonics | `spin_derivatives_mod`, `spectral_hub_mod`, `toolkit_mod` | Reuse the current radial/angular numerical kernels and harmonic helpers. Expose their general field operation through the existing module when the equilibrium symmetry shortcut is inappropriate. |
| Linear algebra | `lapack_interfaces_mod` and the linked BLAS/LAPACK | Call the shared interfaces. Add missing LU-factor/repeated-solve or SVD/rank-revealing interfaces there when required, retaining one backend. |

### Central shooting integration

Keep the current entry chain: `main` -> `shoot_v2` -> `shoot_single` -> the
existing equilibrium/residual evaluation. `run_task` remains `shoot`;
`solver_type` remains the rotation-law selection. Select the neutral constraint
with `FIX2="neutral"`; select m and the physical branch through the existing
parameter-file/explicit-argument pattern, mirroring schema additions in the
local production panel and frozen CI panel. The current initialization,
Newton/Broyden iteration, Jacobian construction and sequence controls remain
responsible for equilibrium searches.

Only `SHOOT_2D` with `FIX2="neutral"` calls `evaluate_neutral_constraint`.
For this selection, `shoot_v2` first calls `require_neutral_solver`, which
admits m=0 on any table (warning when the table has stiffness jumps) and rejects unsupported
theories, rotation laws and model
families. Other shooting modes skip neutral preflight, reference handling,
certification and neutral-specific equilibrium convergence settings.
The neutral selection no longer falls through to the Kepler residual.
An unseeded solve selects a candidate by overlap with the leading trial
function; its success status alone does not certify f-mode identity. Establish
that identity using a Newtonian benchmark and linked continuation references.

The common entry point is in `neutral_constraint_mod`. Its physical
implementation consumes the converged background read-only; the 2D
equilibrium/residual evaluator calls it after `rotation_solver` and
the required analysis:

- `SHOOT_2D`: `shoot_solver_2d_helpers_mod.evaluate_solution` retains the
  selected FIX1 residual in `F(1)` and supplies the neutral residual in `F(2)`.
  Its unknowns remain central log enthalpy and axis ratio.
  Solve the two constraints simultaneously: the gravitational mass equals
  `M_goal` for `FIX1="M_goal"`, or the baryon mass equals `Mb_goal` for
  `FIX1="Mb_goal"`, and the selected nonaxisymmetric f-mode has zero
  inertial-frame frequency. The resulting equilibrium supplies the critical
  stellar rotation rate `Omega_crit`; the perturbation frequency is already
  set to zero in the stationary formulation. Branch continuation must
  identify the physical f-mode at that mass and critical spin.
- `SHOOT_FIX2_RP` evaluates the existing J/chi goals through `fix2_residual`;
  `FIX2="neutral"` is not a supported 1D target. No neutral solver is called.
- `SHOOT_FIX1_HC` evaluates only FIX1 and ignores FIX2, including a stale
  `FIX2="neutral"`. It retains ordinary equilibrium convergence and final
  refresh. Extensions for the exact nonrotating radial benchmark are deferred
  with m=0.

The common entry dispatches to the stationary nonaxisymmetric solver for m>0
and to `solve_axisymmetric_neutral` for m=0 (signed lambda of the displacement
energy-form projection, records/neutral/m0_rotating.md).
After the f-mode solver is complete, extend it to the displacement formulation; its
scalar will target the tracked physical `omega_F**2=0`. Return a dimensionless,
continuous signed branch residual, normalized mode and physical residuals,
plus an explicit validity status. For m>0 derive a signed diagnostic for the
continued f branch of the nonsymmetric projected system. A determinant
magnitude or unsigned minimum singular value alone is not the shooting residual. Branch
loss, an unsupported background or a failed perturbation solve must not be
converted into a zero residual or an accepted model.

Finite-difference Jacobian probes and 1D line-search trials use this same entry
point. Hold their branch reference fixed; rejected trial models must not
advance accepted mode continuation. Cache factors only for the actual fixed
background/grid/m/trial space, reusing them across that model's trial-function
right-hand sides. The current Jacobian builders restore scalar coordinates
without necessarily restoring background arrays (`reuse_base=.true.`); never
associate the last trial's fields or mode with the restored base coordinates.
After the final equilibrium refresh in `shoot_single`, reevaluate neutrality
and all acceptance residuals on that exact model before writing the critical
equilibrium and eigenfunction together. A shooting tolerance alone does not
certify a physical neutral point.

The explicit `NEUTRAL_SOURCES` list is included in `GRASS_COMMON_SOURCES` in
`CMakeLists.txt`; `grass_lib` and `grass_ci_lib` compile the same components.
Make lists those files before the shooting helpers that import them. Continue
that dependency ordering as the remaining modules land.
Neutral tests link `grass_ci_lib` and use `tests/CI/para_panel.f90`. Extend the
existing executable and test harness; no separate infrastructure library or
independently configured equilibrium executable is needed.

The original component equations and checks are recorded in
[records/neutral/README.md](../records/neutral/README.md); the implemented tensor
choice and physical validation are in
[records/neutral/physical_fmode.md](../records/neutral/physical_fmode.md).
Generalized nonsymmetric eigenvalues supply a signed projected residual;
weighted delta_U overlap fixes its branch and phase, with SVD rank diagnostics.
That algebraic match alone does not establish f-mode identity or neutrality.

### Background contract

Use the current converged background in `para_mod` after equilibrium
finalization. `initialize_starting_model` stops only when `run_task ==
OneModel` (`src/core/starting_model_mod.f90:78`); it already returns for the
existing shooting/sequence tasks. Neutral searches use that same returning
shooting path, so the conditional STOP does not require a separate solve/export
factory.
Its SHOOT_2D path changes a spherical starting ratio at line 52; when the
deferred m=0 work reopens, configure the radial benchmark through a compatible
existing path and verify the actual background remains nonrotating.

Evaluate all trial right-hand sides and residuals before advancing to the
next equilibrium or rebuilding the grid. Reuse the existing field storage
with read-only arguments; keep only the mode data and previous-mode overlap
information needed across models. Do not introduce a mandatory deep copy of
the whole equilibrium. A reference to current fields is invalidated when
the equilibrium/grid changes, and factorization/workspace caches must follow
the same lifetime. Do not retain temporary equilibrium-workspace pointers.

Validate convergence, GR theory, uniform rotation, cold smooth barotropy and
the existing unit/metric conventions before accepting a model. Obtain surface
and global-property data through the current equilibrium/analysis machinery.
Record model/EOS/grid provenance with the mode result; an unlabelled restart
alone is not a complete EOS/units contract.

Keep stored log enthalpy separate from the specific enthalpy in
`j = h*u_phi`. Obtain `dp/de` by calling `p_at_e_dual` on the existing EOS at
each interior grid point; verify first-law consistency and the matching
adiabatic response. The existing `sound_speed` array covers only angular
column 1, so it cannot replace that two-dimensional evaluation. Benchmark
polytropes use the same EOS API, with table error controlled separately if
tabulated; any needed analytic support belongs in `eos_mod` for all users.

### Grid and algebra contract

Reuse the equilibrium coordinates, mapping and quadrature infrastructure.
The perturbation assembly must supply the appropriate symmetry and boundary
conditions. In particular,
`src/theory/spin_derivatives_mod.f90:57-60` forces every angular derivative to
zero when the background is spherical. Expose the existing angular stencil
without that assumption through the same derivative module, while retaining
the current equilibrium behavior. Do not copy its stencils into `src/neutral`.
Verify nonradial data on a spherical background, component-specific equatorial
parity, m-dependent axis regularity, centre conditions, the oblate free surface
and vacuum exterior conditions. Reuse harmonic evaluation routines while
building the required perturbation basis rather than assuming the precomputed
equilibrium basis contains every needed component.

Reuse the linked BLAS/LAPACK through `lapack_interfaces_mod`, extending those
interfaces only for routines actually needed. For example, shared
`dgetrf`/`dgetrs` interfaces can retain LU factors across trial right-hand sides;
rank diagnosis uses a suitable shared LAPACK interface. Do not implement local
LU, QR or SVD routines in the neutral module. Respect the current double-
precision ABI (`wp=real64`); another precision needs matching interfaces.
Do not assume a positive definite or symmetric physical operator. Matrix
storage and the linear-system representation still depend on the new
perturbation equations; choose them within the memory budget. Reuse existing
backend capabilities first. Any genuinely missing reusable kernel belongs
with the existing shared numerical tools, not in a parallel neutral toolkit.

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

Deferred by the owner until the m>0 f-mode implementation and validation are
complete. No axisymmetric derivation, operator or radial-only infrastructure
extension belongs to the current implementation scope. The requirements in
this section apply when that work reopens. The nonrotating benchmark will
need an existing-shooting extension that preserves `r_ratio=1` while varying
central density; the axis-ratio logit coordinate cannot supply that endpoint.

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

1. Central `SHOOT_2D`, `FIX2="neutral"` integration through the existing 2D
   evaluator, with background/EOS/grid contract and manufactured
   derivative/parity checks. Test actual dispatch, unchanged existing FIX2
   goals, unsupported combinations, invalid/failed mode solves, branch loss,
   trial-state restoration and final background/mode consistency. Include
   nonradial angular data on a spherical background. Preserve known
   equilibrium results and reject unsupported backgrounds or inconsistent EOS.
2. One convincing nonaxisymmetric benchmark, with independent spatial and
   trial-space convergence, reconstructed fields and residuals. Reject m=0
   explicitly in this solver. Continue the identified branch to a published
   relativistic point before expanding coverage. Finish the requested polar
   l=m=2,3,4,5 branches with published Newtonian/relativistic comparisons,
   branch identification and the result/uncertainty requirements below before
   starting m=0. Central SHOOT_2D mass-plus-neutral shooting must be validated
   as part of that completion, not merely a fixed-background perturbation test.
3. Deferred until step 2 is complete: independently verified regular
   axisymmetric equations and constraints, nonrotating radial benchmark,
   then one published rotating neutral sequence.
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
