# Block-tridiagonal sweep behind `solve_band_system`: falsifier — 2026-11-19

Lane: Fable, brief `~/.celephais/briefs/brief_qnm_blocksweep_fable_20261119.md` (with the acceptance rulings on
checks d, e and the new test). Detached worktree `/Users/horay/ptmp/GRASS.wt/qnm_sweep`, base
`2d0597f3a692d7ca5ed124f7d64976e2441e5e02` (dev tip). Not merged; nothing re-pinned; dev untouched.

## Problem (what is tested)

- Claim under test (`qnm_algorithm_research.md` sections 2.3, 5.2): the assembled QNM metric operator is block
  tridiagonal for blocks of three radial nodes, so a block LU can replace the real 2N band LU behind the same
  interface without changing any result beyond rounding.
- Inputs: the operators the two QNM closures assemble (`assemble_qnm_metric_band`), N=1 K=100 polytrope, the CI
  parameter files, single thread. Fixed: assembly, row scaling, residual norm, closures, root driver. Varied: the
  factorisation route only.
- Measured: roots, band residual, rcond, status, wall and peak memory, base build against sweep build.
- Reference: the base commit built once in `build-base` of the same worktree; it reproduces its own CI rows (9/9).

## What was built (commit 1a575a5, worktree line numbers)

- `solve_band_system` (`src/perturbation/perturbation_grid_mod.f90:222-282`): one new optional argument
  `block_first(:)` (:231). Absent: the band route, statements unchanged. Present: `solve_block_system` (:241-245).
- `solve_block_system` (:286-348): same row scaling, same refusals (non-finite input, zero row scale, rcond below
  64 eps or `min_rcond`), same residual lines (`dgbmv` on the scaled real band), `factorizations = 1`.
  rcond = 1/(anorm x estimate) on the real embedding with the same anorm as the band route; the estimate is
  LAPACK `dlacn2` driven by block solves with A and A^H (:320-330), replacing `dgbcon`.
- `factor_block_tridiagonal` (:353-418): extracts the complex blocks from the real band, block LU with `zgetrf`,
  `zgetrs`, `zgemm`. Structure guard (info = -1, status `NEUTRAL_LINEAR_FAILURE`, `factorizations = 0`): invalid
  partition or band, any nonzero outside the block-tridiagonal pattern (:397-398), any 2x2 block that is not
  [Re,-Im;Im,Re] (:388).
- `apply_block_inverse` (:421-474): forward/backward block substitution, plain and adjoint.
- `qnm_radial_blocks` (`src/qnm/qnm_tensor_grid_mod.f90:226-238`): the partition, from the layout of
  `qnm_unknown_index`: block 1 = centre values + nodes 2..7, then three nodes per block, last block 7..9 nodes.
- Selection: both closures always pass the partition (`potential_qnm_mod.f90:240-242`,
  `displacement_qnm_mod.f90:282-284`). `stationary_f_mode_mod.f90:726` and `test_qnm_tensor_grid.f90:205` do not
  pass it and stay on the band route. No environment variable, no parameter.
- Interfaces only: `zgetrf`, `zgetrs`, `zgemm`, `dlacn2` (`src/tool/lapack_interfaces_mod.f90:121-148`).
- New row `test_qnm_block_sweep` (`tests/qnm/test_qnm_block_sweep.f90`, `tests/CMakeLists.txt`), 20 assertions.
- Functions added and the reuse search (`rg -i 'zgetrf|zgetrs|zgemm|dlacn2|zlacn2|block.?tridiag' src` at base: only
  `dgetrf` on a 4x4, `stationary_metric_mod.f90:102`): `qnm_radial_blocks` (nearest `qnm_unknown_index`, an index,
  not a partition); `solve_block_system`, `factor_block_tridiagonal`, `apply_block_inverse` (nearest the band
  route of `solve_band_system`, real and banded; no complex or block solver existed).
- Also committed (05115b6): one-line correction of `qnm_algorithm_research.md` section 5.2 (no rcond gate refuses
  the metric resonance).

## Results

Rows run once per build as CTest rows under `/tmp/GRASS-suite.lock.d`; outputs compared from the two
`LastTest.log` files (disposable `compare.py`, scratch).

### (a) Byte identity of rows that do not use the sweep — PASS

| row | lines | differing lines | of which cpu-time fields |
|---|---|---|---|
| `test_qnm_tensor_grid` | 46 | 0 | 0 |
| `test_m0_radial_qnm` | 74 | 1 | 1 |
| `test_static_tide` (reaches `stationary_f_mode_mod.f90:726` through `solve_static_tide` :476) | 51 | 2 | 2 (`STATIC_CPU_SECONDS`) |

### (b), (f) Four QNM CI rows on the sweep — PASS

Every assertion passes with its existing bar (100 % of 10 rows). Root shift = |omega_new - omega_old| / |omega_old|,
largest over the printed roots of the row; residual ratio = band residual new/old, largest.

| row | largest root shift (bar 1e-9) | largest residual ratio (bar 2) | rcond old / new | wall old -> new, s |
|---|---|---|---|---|
| `test_potential_qnm` | 4.7e-12 | 0.96 | 2.931e-6 / 2.931e-6 | 52.4 -> 33.2 |
| `test_potential_qnm_rotating` | 8.7e-12 | 0.94 | 2.988e-6 / 2.988e-6 | 29.9 -> 19.5 |
| `test_displacement_qnm` | 2.2e-12 | 1.085 | 1.353e-6, 1.868e-6, 3.243e-6 identical | 104.5 -> 54.1 |
| `test_m0_rotating_qnm` | 1.5e-12 | 1.084 | 1.868e-6 .. 1.866e-6 identical | 79.7 -> 43.5 |

Muller iteration counts are equal in every row. The four rows together: 266.4 -> 150.2 s (1.77x; 201x6, backgrounds
and scans included). rcond agrees to the four printed digits everywhere. Outputs are not byte-identical (roots
move at 1e-12), so the byte-pinned rows of these four would need a re-pin if the sweep lands: owner decision.

### (c) Wrong partition — PASS (detected)

`test_qnm_block_sweep`, vacuum operator, flat background, 201x6, m = 2, omega = 0.9 + 0.1 i:

| case | status band / sweep | residual band / sweep | rcond band / sweep | solution gap |
|---|---|---|---|---|
| 3 right-hand sides | 0 / 0 | 6.8e-16 / 6.0e-16 | 2.883e-6 / 2.883e-6 | 4.1e-13 |
| 1 right-hand side | 0 / 0 | 9.7e-16 / 8.5e-16 | 2.883e-6 / 2.883e-6 | 2.4e-13 |
| 0 right-hand-side columns | 0 / 0 | 0 / 0 | 2.883e-6 / 2.883e-6 | — |
| two radial nodes per middle block | — / 4 (`NEUTRAL_LINEAR_FAILURE`), `factorizations` 0 | | | |
| one entry of a 2x2 block changed by 1e-8 | — / refused, `factorizations` 0 | | | |

### (d) Metric resonance — PASS on the two barred items

Displacement closure, nonrotating, 201x6, m = 0, trials (8,1) without the monopole family (the model of report
section 3.2), disposable driver linked against each build:

| omega | status base / sweep | rcond base | rcond sweep | ratio |
|---|---|---|---|---|
| 1.679 + 0.589 i | 0 / 0 | 9.5652e-8 | 9.5652e-8 | 1.000 |
| 1.679 (real axis) | 0 / 0 | 1.3498e-6 | 1.3498e-6 | 1.000 |

Same status and rcond within 10x: pass. Reported, not barred: rcond at the resonance is 14x below the real-axis
value, not 100x; the resonance is known to four digits only, and neither route refuses it.

### (e) One 401x8 rotating root, displacement closure, axis 0.80, trials (5,3) — PASS

Model e_c = 2.45333e15 (the highest-e_c model of the stage 3c near-neutral window, `m0_rotating_qnm.md:163-166`), Omega_e
0.79993, 45 trials, seed omega = 0.0608276 for both builds, each run alone under `/usr/bin/time -l`.

| | base (band) | sweep |
|---|---|---|
| root | 6.435561431001e-2 + 4.46245e-9 i | 6.435561429078e-2 + 4.46250e-9 i |
| relative shift (bar 1e-9) | — | 3.0e-10 |
| rows 3, 4 defects (bar 1e-8) | 7.9e-15, 3.7e-16 | 6.9e-13, 4.0e-16 |
| Muller iterations / evaluations | 3 / 6 | 4 / 7 |
| root-solve wall, user CPU of the run | 84.7 s, 80.9 s | 39.7 s, 37.7 s |
| wall per evaluation | 14.1 s | 5.67 s |
| peak RSS | 2.96 GB | 1.66 GB |
| band residual, rcond | 6.1e-12, 6.965e-7 | 6.6e-12, 6.965e-7 |
| reduced residual; Lorenz; TT; Euler interior, band | 5.8e-16; 8.09e-3; 0.194; 0.670, 0.817 | 7.7e-16; same four digits |

- Predictions tested: wall about 2.4x per evaluation -> measured 2.49x per evaluation, 2.13x for the root because
  the sweep run took one more Muller iteration; memory 2.87 -> about 1.5 GB -> measured 2.96 -> 1.66 GB.
- The extra iteration: both runs stop on the 1e-10 relative step at |omega| = 0.064, i.e. an absolute step of
  6e-12, the size of the difference between the two routes; not investigated.
- Re(omega)^2 here is 4.1416e-3 against the record's 3.700e-3 for "2.45333e15": the record's model is quoted to
  six digits and came from its own continuation path, so this is the same window, not the identical model.

## Verdict

The falsifier did not fire. On every operator tried the block sweep returns the band route's status, its rcond to
four digits, residuals within 8.5 %, and roots within 3.0e-10 (CI rows within 9e-12); the structure guard detects
a wrong partition; rows that do not select the sweep are byte-identical.

## What direct block assembly would add [P], out of scope here

The closures still assemble the real band (1.15 GB at 401x8) and the residual still runs `dgbmv` on it. Assembling
straight into the blocks would remove that array (peak about 1.66 -> 0.5 GB) and the extraction pass, and a block
residual would replace the band product (5 % of the old wall, about 0.65 s of the 5.67 s per evaluation).

## Resources [M]

| job | wall | peak RSS |
|---|---|---|
| base build, sweep build (`-j 2`, seven and eight test targets) | not recorded | not recorded |
| base rows (9 CTest rows incl. fixtures) | 318 s | 0.85 GB |
| sweep rows (10 CTest rows) | 210 s | 1.37 GB (the new row; the four QNM rows stay below 0.85 GB by the base run) |
| `test_qnm_block_sweep` alone | 5.3 s | 1.37 GB |
| check d, two runs | under 10 s each | not recorded |
| check e, base / sweep | 85.0 s / 40.1 s | 2.96 GB / 1.66 GB |

One job at a time; swap 1482 MB used before and after. `build-base` and the scratch driver deleted at the end; the
worktree and its `build` directory are left for the dispatcher.

## Not checked

- Byte identity of the full label set; only the three rows of (a).
- n_mu other than 6 and 8, n_s other than 201 and 401, the IL closure at 401, m other than 0 and 2.
- A nearly singular diagonal block with a regular A (pivoting is confined to blocks); rcond seen 9.6e-8..3.2e-6.
- `min_rcond` on the sweep route (no caller passes it with `block_first`).
- Odd-reflection sector partitions (the closures use the even sector only).
- Iterative refinement was not needed (no root shift above 1e-9).
