# Theory modules — dependency chain

```
spin_derivatives        spin_updates
  (finite differences)    (r_e, Omega, EOS+velocity)
        │                       │
        ▼                       │
spin_workspace                  │
  (shared arrays,               │
   alloc/dealloc)               │
        │                       │
        ▼                       │
spin_integration ───────────────┘
  (spectral pipeline:
   precompute → build_source → project_integrate → reconstruct,
   alpha potential, output)
        │
        ▼
spin_relaxation
  (Picard / Chebyshev / Anderson mixing,
   Aitken acceleration, cycle detection)
        │
        ▼
rotation_solver
  (outer iteration loop,
   orchestrates all of the above)
```

## File summary

| File | Module | Responsibility |
|---|---|---|
| `spin_derivatives.f90` | `spin_derivatives` | Grid finite-difference operators (`deriv_s`, `deriv_m`) |
| `spin_updates.f90` | `spin_updates` | Equatorial radius balance, angular velocity solve, EOS+velocity field update |
| `spin_workspace.f90` | `spin_workspace` | Shared workspace arrays (derivative caches, source/coefficient/target arrays, geometry factors, quadrature weights), allocation and deallocation |
| `spin_integration.f90` | `spin_integration` | Spectral decomposition pipeline: `precompute` (derivatives, Bessels, exp-tables) → `build_source_terms` (Einstein sources) → `project_integrate` (tiled DGEMM angular projection fused with Green's function radial integration via `green_rho`/`green_multipole`/`green_bessel`) → `reconstruct` (sum coefficients back to 2-D grid). Also: `update_alpha_potential` (conformal factor `alpha` from the 2-D Poisson modes of `psi = alpha + (gama + rho)/2` and elementary flatness on the axis; call after `get_all_targets`), `output_helper` (file I/O). Helper predicates: `is_massive_scalar()`, `is_spherical()`. Workspace accessed directly via `use spin_workspace` (no argument passing). |
| `cell_green_mod.f90` | `cell_green_mod` | Cell Green rule (`green_rule = GREEN_CELL`) bodies and grid tables: kernel moments of the cell cubics (`cell_kernel_moments`, whole cells or a part), node prefix/suffix sums (`cell_green_column`), the first integral's pieces and roots per ray (`ray_root_pass`, `ray_interval_pieces`), matter moments (`matter_piece_moments`), mass-integral rays (`cell_ray_integrals`). Used by `spin_integration`, `analysis_mod`, `green_evaluation` |
| `green_evaluation_mod.f90` | `green_evaluation_mod` | Kept Green representation of the last cell-rule targets and its evaluation at any (s, mu): `green_evaluate` (rho, gama, alpha, omega and d/ds), `green_radial_modes`. Saved by `cell_green_targets` (not by the frozen-state residual), reset per solve by `rotation_solver`; the polar-surface correction of `update_equatorial_radius` calls it |
| `spin_relaxation.f90` | `spin_relaxation` | Fixed-point relaxation iteration: tier selection (Picard/Chebyshev SOR/Anderson), Aitken delta-squared acceleration, limit-cycle detection, divergence guard, scalar field floor |
| `rotation_solver.f90` | `rotation_uniform` | Outer driver: allocates workspace, iterates (update r_e → solve Omega → update EOS → get targets → relax → update alpha) until convergence, finalises bulk properties and output |
