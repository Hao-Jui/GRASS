# Root-finder callback trampolines

2026-11-25 · base fffcb2b · arm64 macOS, Homebrew gfortran 15.2.0, Release.
Native and cell rows used GR uniform MPA1_SR, 401 × 41, axis 0.80, cold start at 8.6622797046284025e14 g/cm³ and stop 1e-12. Scratch copies of the production panel switched off mode surveys for both equilibrium rows.
The MPA1_SR table matched the cell-rule worktree byte for byte (SHA-256 5f850d4a4f1f1de0530798629e0f9259fb177919acf1c90bbab1408d91e54e92).
Displacement and IL used the default CI inputs for test_displacement_qnm and test_potential_qnm. Neutral used physical_f_mode_driver with tests/neutral/relativistic.nml (the physical_f_mode_relativistic case).

## Census

Source lines below refer to fffcb2b. `build-test/trampolines/census.sh before` enumerates scoped internal definitions from `rg --files src -g '*.f90' -g '*.F90'`, then searches each file with `rg -nPi '(?:^\h*&?|\(|,|=>|=)\h*NAME\h*(?=[,&)!]|$)'`.
Cross-check `rg -ni '\b(brent_core|zbrent_rot|find_omega_e|eos_cell_products|assemble_original)\b|procedure\s*\(|=>\s*[a-z_]\w*' src` and `objdump -dr` on each Release object for `ARM64_RELOC_BRANCH26.*gcc_nested_func_ptr_created`.
29 callback argument passes (25 internal procedures) and zero direct internal-procedure pointer assignments at base. The survey's pointer assignments receive module procedures at the displacement and IL callers. The ODE callback `deriv` and shooting line-search callbacks are module procedures.
Frequencies are source-derived. Background includes the equilibrium work inside the perturbation workloads.

| Host | Internal callback and receiving routine | Native equilibrium | Cell equilibrium | Displacement QNM | IL QNM | Neutral solvers |
|---|---|---|---|---|---|---|
| `interp_eos` | `interpolation_residual` → `brent_core`, eos_mod:395 | Per table lookup, setup on forward calls too | Same | Per table lookup, including background | Same | Same |
| `eos_tail_state` | `energy_residual` → `brent_core`, eos_mod:517 | Per tail lookup or recursive evaluation | Same | Per tail lookup, including background | Same | Same |
| `surface_truncated_integrals` | `enthalpy_offset` → `brent_core`, analysis_mod:272 | Twice (solve and properties), Brent per ray | Twice | Once per background | Once per background | Once per equilibrium and again per properties evaluation (twice for the measured case) |
| `find_omega_e` | `wrapped` → `brent_core`, brent_mod:199 | Zero uniform. Differential rotation invokes it per radius/rotation update or law setup | Zero | Zero uniform | Zero uniform | Zero uniform |
| `zbrent_rot` | `wrapped` → `brent_core`, brent_mod:223 | Zero uniform. Differential rotation may invoke it per active node and law-grid point | Zero | Zero uniform | Zero uniform | Zero uniform |
| `ray_root_pass` | `root_residual` → `brent_core`, cell_green_mod:395 | Zero | Per ray per iteration and final mass integration, Brent per sign-changing piece needing a root | Zero on native background | Same | Same |
| `ray_interval_pieces` | `piece_model`, `piece_local_model` → `eos_cell_products`, cell_green_mod:520 | Zero | Per ray per iteration and final mass integration, also for split-cell evaluation when requested | Zero on native background | Same | Same |
| `eos_cell_products` | `knot_residual` → `brent_core`, toolkit_mod:963 | Zero | Per wet piece of each ray pass, Brent per crossed knot | Per wet cell in product quadrature setup | Same | Per wet cell for stationary product quadrature |
| `surface_fitted_quadrature` | `surface_enthalpy` → `brent_core`, perturbation_grid_mod:160 | Zero | Zero | Per fitted setup, solve per ray requiring a bracket | Same | Per fitted stationary setup |
| `surface_product_quadrature` | `ray_enthalpy`, `cell_enthalpy` → `eos_cell_products`, perturbation_grid_mod:318 | Zero | Zero | Per product setup, used for each wet cell in the surface window | Same | Per product setup for stationary nonaxisymmetric solve |
| `assemble_qnm_field_band` | `replay_rows` → `solve_block_system`, qnm_tensor_grid_mod:595 | Zero | Zero | Per pointwise band assembly, replay per requested residual row window | Same | Zero on stationary route |
| `vacuum_node_terms` | `vacuum_nodes` → `quadratic_block_terms`, qnm_tensor_grid_mod:747 | Zero | Zero | Per coefficient-form setup | Same | Zero |
| `solve_displacement_qnm` | `pencil_of_omega` → `sampled_qnm_roots`, `mu_of_omega` → `muller_qnm_root`, displacement_qnm_mod:1476,1482 | Zero | Zero | Once per root request, selected driver | Zero | Zero |
| `evaluate_displacement_qnm` | `surface_terms` → `subtract_metric_derivative`, displacement_qnm_mod:1045,1060,1062 | Zero | Zero | Per evaluation, callback used by derivative route | Zero | Zero |
| `solve_potential_qnm` | `mu_with_slope` → `newton_qnm_root`, `pencil_of_omega` → `sampled_qnm_roots`, `mu_of_omega` → `muller_qnm_root`, potential_qnm_mod:1961,1973,1979 | Zero | Zero | Zero | Once per root request, with Muller fallback from Newton | Zero |
| `evaluate_potential_form` | `closure_terms` → `subtract_metric_derivative`, potential_qnm_mod:1702,1717,1719 | Zero | Zero | Zero | Per coefficient-form evaluation, callback used by derivative route | Zero |
| `sampled_qnm_roots` | `rational_mu`, `model_mu` → `muller_qnm_root`, qnm_mode_mod:1130,1133 | Zero | Zero | Per sampled root request or survey window, polish per candidate when enabled | Same | Zero |
| `solve_axisymmetric_neutral` | `metric_operator` → `solve_gmres`, axisymmetric_neutral_mod:253 | Zero | Zero | Zero | Zero | Once per rotating m=0 stationary trial, GMRES per response column when needed. Zero in the measured m=3 case |
| `gmres_jfnk_step` | `scaled_jacobian` → `solve_gmres`, relaxation_mod:226 | Zero | Zero | Zero | Zero | Zero. No production `call jfnk_solve` in src |

## Scope and gates

Moved the existing `interpolation_residual` (eos_mod:405) and `knot_residual` (toolkit_mod:983) bodies into their modules, using private saved context as in rotational_law_mod:5–8 and its spin_updates_mod callers. No new functions. The census commands locate the existing bodies and their callers.
The inverse EOS callback calls only cell lookup and Hermite evaluation. `eos_cell_products` has two production callers (cell_green_mod:519 and perturbation_grid_mod:317). Both local models evaluate a fixed cubic. The host clears the saved procedure pointer even on an unsuccessful Brent return.
The previous cell-rule profile attributed most of the host's observed samples to setup in `eos_cell_products` (206/302 at SDIV 3201) and also identified `interp_eos`. The ray callbacks install once per ray pass, rotation wrappers are inactive in these uniform workloads, and the QNM/neutral callbacks install per setup or operator evaluation. These sites remain for profiling.
`eos_tail_state` and `assemble_qnm_field_band` retain their internal callbacks through recursive paths. A measured residual hot share would trigger review of the active contexts.
`/usr/bin/sample <pid> 120 1 -mayDie` was attempted before source edits. All five baselines ran successfully and the sandbox denied all five attachments (`sample cannot examine process … even though it appears to exist`). `build-test/trampolines/sample_all.sh` profiles retained before/after binaries and writes `build-test/trampolines/trampoline_shares.tsv`. The five shares and the 1% threshold remain unverified.
The script counts main-thread stacks under `gcc_nested_func_ptr_created` once each. The local libgcc disassembly places `__clear_cache` and both `pthread_jit_write_protect_np` calls under that symbol.
G4. `objdump -dr` on both production and CI objects shows `interp_eos` and `eos_cell_products` each go from one setup relocation to zero, have zero teardown relocations after, and pass module callback addresses. The EOS callers with inlined `eos_tail_state` still have relocations for `energy_residual`.

G1. `build-test/trampolines/identity.sh 5` returned 0 for all five pairs of all five workloads. Both equilibrium properties files, the printed QNM roots, and the neutral printed results, properties and mode export matched byte for byte.
Reviewed `test_eos` (inverse round trips and table boundaries), `test_green_rule` (native and cell equilibria), `test_qnm_surface_moments` (cell product quadrature), both QNM root tests and `physical_f_mode_relativistic`. Existing tests and the workload comparisons cover the changed routes. Added suite runtime from new tests is 0 s.
G2. `ctest --preset release --test-dir build-test/trampolines/cmake` under `/tmp/GRASS-suite.lock.d` with six workers reported `100% tests passed, 0 tests failed out of 75` in 123.26 s. Peak summed RSS was 4.18 GiB. Reference diff empty.

## Timings

[M] One thread, five adjacent before/after pairs per workload, alternating order. Shared machine 1-minute load average 6.78 at start and 6.90 at end. Wall and total CPU medians in seconds from `wait4`. Raw pairs in `build-test/trampolines/timings.tsv`.

| Workload | Wall before → after (s) | Wall change | CPU before → after (s) | Peak RSS (MiB) |
|---|---:|---:|---:|---:|
| Native | 0.246007 → 0.184094 | −25.17% | 0.244052 → 0.181237 | 20.8 |
| Cell rule | 0.772133 → 0.623927 | −19.19% | 0.769529 → 0.621808 | 41.5 |
| Displacement QNM | 38.562986 → 37.960259 | −1.56% | 38.549377 → 37.934761 | 678.8 |
| IL QNM | 9.163564 → 9.133305 | −0.33% | 9.160098 → 9.124591 | 373.5 |
| Relativistic neutral | 9.383565 → 8.826959 | −5.93% | 9.377521 → 8.820584 | 828.1 |

The QNM and neutral before/after wall ranges overlap. The trampoline shares require the dispatcher rerun to distinguish the remaining setup cost.
