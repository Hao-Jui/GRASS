# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

**For physics, features, and how to use GRASS, see [README.md](README.md).**

## Papers in preparation
- Code paper (~/ptmp/Manuscript/GRASS)

## Code Style

- **2-space indentation** everywhere (strictly enforced)
- **`block` constructs** only when introducing local variables for scoping; never for grouping procedure calls
- **Preserve variable names** — never refactor to different naming conventions
- **Do not add comments** to `para_mod.f90` or parameter files that change frequently

## Module Organization & Dependencies

### Core hierarchy
- `para_mod.f90` — central: all parameters, grid arrays, field allocations (no dependencies on other modules except `precision_mod`)
- `eos.f90`, `grid.f90` — depend on `para_mod`; must be initialized before solver
- `constraint_eq.f90`, `analysis_v2.f90` — depend on `para_mod` and utilities; used for diagnostics

### Solver entry point
- `starting_model.f90`, `shoot_v2.f90` — initialize and run one of three tasks (OneModel, shoot, MRcurve)
- These call into the rotation solver (`rotation_solver.f90`) which orchestrates the main loop

### Theory/rotation solver chain
```
rotation_solver.f90  (outer loop on r_e)
  ├─ spin_integration.f90  (compute Green's function targets)
  ├─ spin_relaxation.f90 + relaxation_mod.f90  (4-stage: Picard → Chebyshev → Anderson → Aitken)
  └─ spin_updates.f90  (apply targets to fields)
     └─ eos.f90, rotational_law_mod.f90  (EOS lookups, rotation law)
```

### Utilities
- `toolkit_mod.f90` — interpolation, derivatives, integral accumulation (used throughout)
- `ad_mod.f90` — automatic differentiation for dP/dE (used in EOS and constraint)
- `nag_compat_mod.f90`, `cheb_mod.f90`, `spectral_hub.f90` — numerical bases and quadrature

## Key Design Patterns

**Global state in para_mod**: All grid arrays, field allocations, and parameters live here. This is by design — simplifies passing data through deeply nested solver routines without modifying interfaces.

**Workspace allocation**: `spin_workspace.f90` pre-allocates geometry caches and workspace arrays once per grid; reused across solver iterations for performance.

**Caching strategy**: Bessel function tables and geometry pre-computations cached per iteration. Derivative arrays recomputed each iteration (balances memory vs. compute).

**Log-space EOS**: All EOS quantities stored and interpolated in log-space internally. Conversions to/from physical units happen at lookup time.

**EOS tables come from their builders** (`eos/PWP_Read`, `eos/PWP_Boyle`, `eos/Polytrope`, `eos/SR_Lindblom`, `eos/Potekhin`): the builder has access to the complete analytical EOS, whereas the converter can only reconstruct it from tabulated data of limited numerical precision.

**No explicit module cleanup**: Fortran automatic deallocation on program exit; no manual cleanup routines.

## Common Tasks

| Task | File | Notes |
|------|------|-------|
| Change theory (GR ↔ ST) | `para_mod.f90` line 7 | `active_theory = THEORY_GR` or `THEORY_ST` |
| Change resolution | `para_mod.f90` lines 34–37 | `res`, `MDIV`, `s_pwr` |
| Change EOS table | `para_mod.f90` line 40 | `eos_file = "APR1"` etc. |
| Add rotation law | `rotational_law_mod.f90` | Update `solver_type` selector in `rotation_solver.f90` |
| Tune relaxation | `relaxation_mod.f90`, `spin_relaxation.f90` | Adjust `PICARD_THRESH`, `CHEB_THRESH`, `w_picard`, `N_MONOTONE` |
| Add diagnostic | `analysis_v2.f90` | Use `integrate_profiles()` from `toolkit_mod.f90` |
| Modify field update | `spin_updates.f90` | Called during relaxation; updates metric/scalar fields |

## Important Caveats

- **Adding modules**: Add new source files to the appropriate `src/` subdirectory; CMake picks them up via `file(GLOB)`. Re-run `cmake -B build` after adding files.
- **Grid indices**: SDIV (radial) × MDIV (angular); Fortran column-major storage.
- **Fortran 2003 required**: No newer features; explicit interfaces used for BLAS/LAPACK.
- **No parallelization**: Single-threaded; no OpenMP or MPI. Not planned for this codebase.

## Testing & Validation

CMake-driven test suite under `tests/` (unit + integration). Run via `cmake --build build --target <test>` then `./build/tests/<test>`. Reference outputs in `tests/reference/*.ref`. CI runs them on push.

Manual validation:
- Hamiltonian constraint norm (should be O(1e-10) or smaller at convergence)
- M–r curves against published sequences
- Diagnostic files (`Cont/Omega.dat`, `Cont/velocity.dat`) for physical bounds
- `Res/res.rst` round-trip via `test_restart` (writer ↔ reader unit consistency)

## 1D Certificates: use OscillationTub

Reference values for nonrotating (1D, TOV) stars come from OscillationTub (`~/ptmp/OscillationTub`), not from a GRASS-internal 1D solver. The GRASS radial pencil (`radial_qnm_mod`) was removed 2026-11-20: on SLy_SR its F frequency was 2.8 % off at 401 radial nodes (1.1 % at 801), while OscillationTub is converged to 1e-6.

- Radial modes (F, H overtones): `radial_modes` in `src/modes/mod_qnm.f90` (`guard_radial = 1` in `mod_const.f90`); output `Dat/<eos>_radial.dat`. Nonradial f/p/g modes: `fmode`, `pmode`, `gmode_*` in the same module.
- Run from a scratch copy; never edit the OscillationTub tree for a GRASS check. Its makefile does not track module dependencies: `make clean` before every rebuild.
- `main.f90` shoots a target mass; for a fixed central density call `tov_tab(e_c, m, r, .true.)` (e_c in g/cm^3) in the scratch copy.
- Tables: OscillationTub reads `eos/<name>` with columns e, p [km^-2], shear, gam0, gam1. A GRASS SR table is converted with e·1e12·G/c², p·100·G/c⁴, gam0 = gam1 = (e+p)/p·c_s², plus the GRASS low-density tail (`eos_mod.f90`, `tail_gamma`). Validate a converted table by reproducing a known mass first.
- Units: GRASS ω = 2π f t0, t0 = 1.2241e-4 s (7.6913e-4 per Hz).

## Restart Binary (`Res/res.rst`)

Stream-IO binary. Schema + magic + version + unit-convention contract owned by `core/restart_format_mod.f90`. Writer adapter: `spin_integration_mod.write_restart_file`. Reader adapter: `regrid_mod.read_binary_restart`. Both use `pack_header_*` / `unpack_header_*` from the format module — no inline literals, no unit transforms. `Omega_e/Omega_c` are post-normalization (already `/r_e_new` per `rotation_solver_mod.f90:159-160`) and stored identity in code units. Round-trip + on-disk semantics locked by `tests/unit/test_restart_format.f90` + `tests/reference/restart_v1_header.bin` golden fixture.

`run_mode` selects the starting model (`starting_model_mod.f90:26`). `MODE_DEFAULT` is a cold start from `e_center_default` and the TOV seed (`call sphere`). `MODE_REGRID` is a warm start from `./Res/res.rst`. `regrid_read(SDIV, MDIV, 2, …)` (`regrid_mod.f90:19`) copies the data when the grid is identical and otherwise interpolates it to second order onto the current grid. The s-grid power must match. It restores the fields alpha, gama, rho, ww, pressure, energy, enthalpy, velocity_sq, omg and sphi (sphi only with a scalar), plus `r_e`, `e_center`, `r_ratio`, `Omega_e` and `Omega_c`. `p_center` and `h_center` are recomputed from the restored `e_center`, and the TOV seed is skipped. Relaxation history is not stored. Every solve starts without a Green representation (`rotation_solver_mod.f90:61-62`), so a regrid solve's first radius update reads the interpolated nodes.

## MCP Usage Policy

Three MCPs registered. Route by question type, not habit.

### codebase-memory-mcp (CMM) — DEFAULT for any code question

Use INSTEAD OF `grep`/`Read` for code discovery. Index is graph (583 nodes, 626 edges at last build).

| Question | Tool |
|---|---|
| "where is X defined / who calls X" | `search_graph(name_pattern=".*X.*")` |
| natural-language discovery | `search_graph(query="...")` (BM25 + structural boost) |
| read full module body | `get_code_snippet(qualified_name)` — NOT `Read` |
| text-in-code | `search_code(pattern, path_filter="^src/", mode="compact")` — filters legacy out |
| call chain / impact | `trace_path(function_name, mode=calls\|data_flow)` |
| multi-hop / aggregations | `query_graph(cypher)` |
| project map | `get_architecture(aspects=['all'])` |
| re-index after edits | `detect_changes` (delta) or `index_repository` (full) |
| persist invariants | `manage_adr(mode='update', content=...)` |

Always pass `path_filter="^src/"` when searching active code — `Legacy_branches/` and `*_backup_*` produce noise (e.g. `restart` matches in 4 legacy branches).

### context-mode (ctx) — only when raw output would flood context

Use for: build/test logs >20 lines, web docs, large bash dumps, data analysis. NOT for code discovery (CMM owns that).

- `ctx_batch_execute(commands, queries)` — multi-step build+test+grep, FTS5-indexed.
- `ctx_execute(language="js"|"shell", code)` — analyze/filter/diff data without piping into context.
- `ctx_fetch_and_index(url)` — Fortran/CMake/BLAS docs.

### claude-mem — cross-session memory

- `mem-search "<topic>"` at session start before re-investigating.
- `get_observations` for prior decisions on this codebase.
- Save observations with `file:line` anchors (e.g. "regrid_mod.f90:130 reader unit transform").

### Order of operations (bug fix / investigation)

1. `mem-search` — prior fix?
2. `detect_changes` since last index — re-sync graph if stale.
3. CMM (`search_graph` → `get_code_snippet` → `trace_path`) — locate + understand.
4. Edit → `cmake --build build --target <test>` → run.
5. ctx for log analysis if output floods.
6. `manage_adr(mode='update')` if a new invariant emerged.

### Anti-patterns

- `grep -r` across repo — use `search_code` with `path_filter`.
- `Read` of file just to scan — use `get_code_snippet` (returns metadata + source).
- `cat Legacy_branches/...` — graph filtering already excludes; re-introducing legacy noise wastes context.
- Skipping `manage_adr` after fixing a unit/convention bug — next session will repeat the investigation.

## Agent skills

### Issue tracker

GitHub Issues on `Hao-Jui/GRASS`, accessed via `gh` CLI. See `docs/agents/issue-tracker.md`.

### Triage labels

Five canonical roles use default strings (`needs-triage`, `needs-info`, `ready-for-agent`, `ready-for-human`, `wontfix`). See `docs/agents/triage-labels.md`.

### Domain docs

Single-context layout: `CONTEXT.md` + `docs/adr/` at repo root (created lazily by `/grill-with-docs`). See `docs/agents/domain.md`.
