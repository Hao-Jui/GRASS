# Cell Green refusal in the rotating neutral test

2026-11-27, HEAD `334a6e0034247fab67ab76dfb979275b0cc70261`. Diagnosis only.

Scratch copy with `tests/CI/para_panel.f90` set to GREEN_CELL and readouts at the checked ray and frozen-map entry.
Commands from the scratch tree: `cmake --preset release -DCMAKE_Fortran_FLAGS=-g`,
`cmake --build --preset release -j 2 --target test_m0_rotating neutral_polytrope_table`,
`ctest --preset release -j 1 -R '^neutral_polytrope_table$'` (both fixtures passed).
From `artefact/Res/test_m0_rotating/work`, `/usr/bin/time -p "$tree/build/tests/test_m0_rotating" "$tree/tests/neutral/m0_rotating.nml"`
with `tree` the absolute scratch source path.
N1 K100, 401 x 41, equilibrium tolerance 1e-12, FIX2='neutral', one thread. Exit 1 in 0.62 s, swapouts unchanged.
Archived reproducer peak RSS 55,099,392 B. This run's peak unavailable (sandbox denied clockrate/process sampling).

Ordinary spherical solve returned after 40 cell target calls, max checked gap 2.776e-16.
Call 41 failed on ray 1, node 196, s=0.4874999995125, axis=1, e_c=2.590575300e15 g/cm³.
Signed gap -2.317521174965975e-13 against 64 eps=1.421085471520200e-14 (16.31x).
`ERROR STOP cell Green rule: first integral disagrees with the enthalpy`.
Symbolicated stack: `ray_first_integral ← get_all_targets ← evaluate_axisymmetric_equilibrium_residual ← solve_radial_neutral`.
First unperturbed radial residual (`test_m0_rotating.f90:77`, `radial_neutral_mod.f90:75`), before FD, rotating continuation, shooting dispatch, or candidate acceptance.

- Frozen enthalpy / metric lag: input and carried H both match returned H exactly. The metric round trip differs by at most 2.22e-16.
  The ordinary check passes before relaxation. `rotation_solver_mod.f90:103,111` updates H then relaxes the metric.
  `rotation_solver_mod.f90:280,286–288` keeps that H (see `spin_updates_mod.f90:343–348`) and enters a checked target.
- Angular units or stale velocity: law scale 1, max |omg|, |ww|, v² and rotation-law correction all zero at the refusal.
- EOS floor/tail: reconstructed and stored H−Hmin are both 0.01454431779 at the failing node. Hmin=1.024e-16.
  Both inputs are wet, and the check precedes EOS cell integration at `spin_integration_mod.f90:543`.

Cause: `rotation_solver_mod.f90:286–288` submits an independent-H state to the equilibrium-identity check
in `cell_green_mod.f90:273–275`. Tightening equilibrium or loosening the guard could clear the base residual.
The independent-H probes still require a different matter input. The cell path subtracts nodal matter
(`spin_integration_mod.f90:629–633`) and reintegrates the metric-derived H (:484, :543).
Skipping the guard would therefore discard the fluid-only H response, up to roundoff. Refreshing H from the metric has the same defect.

`rg -n -w 'ray_first_integral|cell_green_targets|get_all_targets|evaluate_axisymmetric_equilibrium_residual|jfnk_solve' src tests`
finds one checked caller (:484) with two entries to its target pipeline (`rotation_solver_mod.f90:107,288`).
The ordinary entry always refreshes H first, including when initialized from a restart or used by shooting.
The other entry is the frozen residual. Its exposed callers are:
- Radial neutral base and central FD columns (`radial_neutral_mod.f90:75,88`).
- Rotating m=0 base, fluid-source columns and GMRES metric action (`axisymmetric_neutral_mod.f90:155,242,392`).
  Includes direct rotating/refusal and static-tide cross-check tests, and m=0 shooting/enrichment (`neutral_constraint_mod.f90:278,289`).
- Direct base/FD calls in `tests/neutral/test_m0_tangent.f90` and `tests/neutral/test_m0_radial.f90` when using GREEN_CELL.
Exposures are from source inspection. Mass-ray integration calls with checked=false (:319). No active `jfnk_solve` caller.

Proposed ruling: retain independent H and Ω in the neutral operator. Define their between-node and surface continuation
for cell integration, reusing `ray_matter_pieces` and `eos_cell_products` for the products.
Keep the equilibrium Green representation intact during tangent probes (currently saved at `spin_integration_mod.f90:583`).
Alternatively, derive the cell quadrature's linear response to independent H and Ω directly, including the wet-domain variation.
First validation should check base target replay and a fluid-only H derivative against the linearized matter integral.
No production edits or new functions. A GREEN_CELL neutral root, resolution comparison, and post-fix suite remain unverified.
