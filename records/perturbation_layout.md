# Perturbation layout alignment — 2026-11-16

Lane: Opus, brief `~/.celephais/briefs/brief_perturbation_layout_opus_20261116.md`, worktree
`/Users/horay/ptmp/GRASS.wt/align` detached at `dev` d4c5819 (6f03e0e..d4c5819 touch only HANDOFF,
records, wolfram). Owner "Yes, align now" after `records/architecture_review_20261116.md` (C2, C3, R1).
A move, not a redesign: no arithmetic and no caller interface changes. Status: DONE; B1 byte rows
identical, B2 46/46, B3 and B4 hold.

## Step 1 — shared bodies moved (commit 3bdad81)

New module `src/perturbation/perturbation_grid_mod.f90`. Bodies copied by line range (sed) from
`src/neutral/nonaxisymmetric/stationary_f_mode_mod.f90` at d4c5819; old -> new lines:

| Body | Old | New |
|---|---|---|
| `stationary_grid` (type) | :21-23 | :16-18 |
| `surface_fitted_quadrature` (+ header comment, internal `surface_enthalpy`) | :391-464 | :22-95 |
| `uniform_background_enthalpy` (was private, now public) | :466-474 | :97-105 |
| `prepare_stationary_grid` (`volatile` dummy) | :476-536 | :107-167 |
| `angular_derivative_matrices` (+ comment, `volatile` dummy) | :538-577 | :169-208 |
| `solve_band_system` | :925-979 | :210-264 |
| `field_jets` | :981-992 | :266-277 |

No private helper besides the internal `surface_enthalpy`; no moved body calls a body that stayed.
No module state in the driver (no `save`, `target`, `pointer`, `common`, `data`). The driver
`use`s the new module and keeps its public list unchanged (re-export); its now-unused imports
(spectral_hub, ope_eq, regrid, `integrate_profiles`, lapack dgb*) were removed. Driver 1029 -> 768 lines.

Call sites after the move (all unchanged except the two use lines re-pointed):
- driver: `stationary_f_mode_mod.f90:109, :126, :152, :174-175, :209-211, :290, :292, :295, :443,
  :452, :504-506, :726`;
- `axisymmetric_neutral_mod.f90:21` (still via the driver's re-export; it also needs
  `physical_mode`), :171, :173, :185, :660;
- `qnm_tensor_grid_mod.f90:6` (re-pointed), :21, :39, :231;
- `tests/qnm/test_qnm_tensor_grid.f90:8-9` (re-pointed), :205, :482, :511, :516, :524, :526.

Build lists: `CMakeLists.txt` NEUTRAL_SOURCES (one line after `neutral_result_mod`); `Makefile`
`SRC_PERTURBATION` and one SOURCES line after `neutral_result_mod.f90` (order checked by reading,
not built with make). Step-1 tree builds: `cmake --build build-align -j 2`, 32.0 s, exit 0.

## Step 2 — `polytrope_table` to `neutral_result_mod` (commit 67a5aa5)

Body verbatim from `neutral_constraint_mod.f90:248-251` to `neutral_result_mod.f90:22-25` (procedure-local
`use para_mod, only: eos_file`; `para_mod` uses only `precision_mod`, no cycle). Owner choice: the leaf
already imported by all three users; not `eos_mod`, since the gate is a temporary neutral-only shortcut
keyed on generated test-table names. Users: `neutral_constraint_mod.f90:29, :62` (imports it, drops it
from its public list: no other caller), `axisymmetric_neutral_mod.f90:146` (inline duplicate
`eos_file(1:min(9, len(eos_file))) /= 'neutral_N'` -> `.not. polytrope_table()`; `eos_file` still used
at :130), `radial_qnm_mod.f90:65` (import moved from `neutral_constraint_mod` to `neutral_result_mod`).

## Step 3 — role statements (commit 9e739c9)

One comment line at the head of `src/qnm/quasiradial/radial_qnm_mod.f90:2` and
`src/qnm/potential/potential_closure_mod.f90:2`: dynamical modes and verification only; the
zero-frequency stability boundary is located by the neutral solver (`neutral_constraint_mod`), per
the owner ruling HANDOFF 2026-11-16 (zero-frequency ownership).

## Dependency graph (`use` statements)

Before: `qnm_tensor_grid_mod` -> `stationary_f_mode_mod` (m >= 2 driver); `radial_qnm_mod` ->
`neutral_constraint_mod` (production entry, SAVE state :13-16) for `polytrope_table` only.

After:
- `perturbation_grid_mod` -> `precision_mod`, `neutral_result_mod` (leaf: `precision_mod`; status
  codes for `solve_band_system`), `spectral_hub_mod`, `ope_eq_mod`, `regrid_mod`, `toolkit_mod`,
  `lapack_interfaces_mod`; procedure-local `para_mod`, `brent_mod`, `eos_mod`, `ad_mod`,
  `spin_updates_mod` (src/theory, `barotropic_enthalpy`). So: perturbation -> core, tool, theory,
  `para_mod`, and the leaf `neutral_result_mod`; `neutral_result_mod` is not moved (owner ruling).
- `stationary_f_mode_mod` -> `perturbation_grid_mod` (re-export); `axisymmetric_neutral_mod` ->
  `stationary_f_mode_mod` unchanged; `qnm_tensor_grid_mod` -> `perturbation_grid_mod`;
  `radial_qnm_mod` -> `neutral_result_mod` for `polytrope_table`.
- No cycle: the new module's import set is a subset of the driver's import set at d4c5819
  (:2-13, :397-401, :467-468, :478), and every importer of it already reached that set through the
  driver, in an acyclic graph that compiled.
- src/qnm and tests/qnm import neither `stationary_f_mode_mod` nor `neutral_constraint_mod`.
- Out of scope, still true after this lane (not overstated): src/qnm depends on neutral solver
  modules through `radial_qnm_mod` -> `radial_neutral_mod` (`radial_background`,
  `prepare_radial_node`), `axisymmetric_fluid_rows_mod`, `f_mode_continuation_mod`; and every qnm
  module -> `stationary_metric_mod` (C4 deferred) and `neutral_result_mod`.

## B3 — imports and single definitions (once, rg)

`rg -n 'use\s+(stationary_f_mode_mod|neutral_constraint_mod)' src/qnm tests/qnm` -> no match (exit 1).
Definitions of the eight moved names, `rg` over src and tests: exactly one each —
`perturbation_grid_mod.f90:16, :27, :97, :107, :171, :210, :266`; `neutral_result_mod.f90:22`.

## B1 — byte rows (once), reference `build-align-base/` (d4c5819) vs `build-align/` (9e739c9)

Both: `cmake -S . -B <dir> -DCMAKE_BUILD_TYPE=Release` (Unix Makefiles, gfortran 15.2.0, `-O3
-march=native`), `cmake --build <dir> -j 2`; base built before any edit, never rebuilt. Runner
(disposable, scratchpad): each row with its ctest command line, working directory and environment,
serial under `/tmp/GRASS-suite.lock.d`; merged stdout+stderr plus exit code; the four mode files
copied out after each row. Masked only: timing values (`took`, `Elapsed time [s]`, `cpu s`),
backtrace return addresses, and the `mktemp -d` directory name that `test_neutral_dispatch.sh:6`
creates per run (printed in its continuation-reference lines). Base reproduces the recorded md5s.

| Row | Raw-differing lines | Masked |
|---|---:|---|
| physical_f_mode_newtonian, relativistic, weighted_normalization | 2, 2, 2 | identical |
| physical_f_mode_fixed_mass | 9 | identical |
| physical_f_mode_reject_continuity, reject_point (exit 1 both) | 17, 15 | identical |
| test_static_tide, _low_compactness | 2, 2 | identical |
| test_m0_rotating, test_m0_tangent, test_stationary_metric | 0, 0, 0 | identical |
| test_m0_radial, test_m0_radial_qnm | 1, 2 | identical |
| test_qnm_tensor_grid, test_qnm_pointwise | 0, 0 | identical |
| test_neutral_dispatch: script output; 13 wrapped invocations | 0; 0-8 each | identical |

Mode files, base = final: newtonian 82e76304b510ce6acc4405e425d48ef8, relativistic
566cb19de75ae99c53e3b31e39a0071a, fixed_mass e6f38e799b39c0276ec41cbf4ba56153,
weighted_normalization a973715752eec52d0fa4d18fa4d5142e (= `records/qnm/fullgr_qnm_lane2.md`).
No byte difference, so no attribution or bisection was needed (pre-registered STOP procedure unused).

## B4 — move evidence (once)

`git diff -M --stat d4c5819 HEAD`: 12 files, +339/-280; driver -268 (266 deleted lines, 2 added use
lines); new module +278. `-M` does not pair a partial split; `git diff -C20% --find-copies-harder`
on 3bdad81 shows `perturbation_grid_mod.f90` as a copy of the driver, and `--color-moved=plain` marks
538 moved lines. Per-body `diff` of d4c5819 driver lines against the new module (old -> new):
type 21-23 -> 16-18, 391-464 -> 22-95, 466-474 -> 97-105, 476-536 -> 107-167, 538-577 -> 169-208,
925-979 -> 210-264, 981-992 -> 266-277: all empty. Driver diff against d4c5819: only deletions plus
the two-line `use perturbation_grid_mod` statement.

## B2 — whole suite (once)

`ctest --test-dir build-align` at 9e739c9 code, serial under the suite lock:
`100% tests passed, 0 tests failed out of 46`, total 183.50 s.

## Resources [M]

| Job | Wall | Peak RSS |
|---|---:|---:|
| base build, `-j 2` | 32.6 s | 0.29 GB |
| step-1 build, `-j 2` | 32.0 s | 0.30 GB |
| byte rows, base / final (serial, one thread) | 180.1 / 177.7 s | 0.85 / 0.85 GB (physical_f_mode_weighted_normalization) |
| whole suite | 183.5 s | 0.85 GB |

## Still importing `stationary_f_mode_mod` (by design)

`neutral_constraint_mod.f90:5` (entry: `solve_stationary_f_mode`, `physical_mode`, writer);
`axisymmetric_neutral_mod.f90:21` (extends `physical_mode`; takes `prepare_stationary_grid`,
`surface_fitted_quadrature`, `field_jets` through the re-export, left unchanged per the brief);
`tests/neutral/test_static_tide.f90:12`, `tests/neutral/physical_f_mode_driver.f90:6` (driver
names only). Nothing under src/qnm or tests/qnm.

Untracked, not committed: `build-align-base/`, `build-align/`; byte-row outputs and the disposable
runner `rows.sh` / `compare.sh` in the lane's scratchpad.
