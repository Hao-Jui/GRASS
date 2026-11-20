# Direct block assembly (step A) and sampled matrix model of S(omega) (step B) — 2026-11-19

Lane: Opus, brief `~/.celephais/briefs/brief_qnm_blockasm_smodel_opus_20261119.md` (accepted design and rulings
R1-R3; acceptance rulings 1-6 of the same day). Detached worktree `/Users/horay/ptmp/GRASS.wt/qnm_alg2`, base
`084d8a2391cf6d0579f43a0dc1d891ac3506fd37` (dev tip at dispatch; QNM code identical to b672c77). Base binaries:
`build-base` of the same worktree, built before any edit. Single thread (`VECLIB_MAXIMUM_THREADS=1`), every run alone
under `/tmp/GRASS-suite.lock.d`. Not merged.

## Step A — the QNM operator assembled straight into the complex blocks

Problem (8 lines). Inputs: the operators of the IL and displacement closures (`assemble_qnm_metric_band`), N=1 K=100,
the CI parameter files and the 401 x 8 model of `qnm_blocksweep_falsifier.md` check (e). Active path: closures ->
assembler -> block LU (`factor_block_tridiagonal`, `apply_block_inverse`, unchanged arithmetic). Fixed: node loop,
row scaling, refusals, residual norm, root driver. Varied: the storage the node loop writes (band then extraction
vs blocks) and the residual product (dgbmv on the band vs block products). Measured: roots, band residual, rcond,
status, wall, peak RSS. Reference: the base build, same worktree, same rows. Band-route callers must stay
byte-identical.

### What was built (worktree line numbers)

- `assemble_qnm_metric_band` (`src/qnm/qnm_tensor_grid_mod.f90:249-426`): optional `block_first`, `blocks`. One node
  loop; `add_entry` (:389-413) writes the band (statements unchanged) or the complex diagonal, sub- or
  super-diagonal block; a nonzero entry two or more blocks away sets the refusal (:404, status `NEUTRAL_BAD_INPUT`,
  same skip-zero rule as the removed guard), as does a partition not covering 1..N (:293-311). Row scale per complex
  row, max(|Re|, |Im|) over the row (`add_row_scale` :416-425), i.e. exactly the band's value for both real rows.
  The band array is not allocated on this route.
- `solve_band_system` (`src/perturbation/perturbation_grid_mod.f90:218-272`) is back to its pre-b672c77 text
  (`git diff b672c77^` shows no change inside it). `block_row` (:23-26) is public.
- `solve_block_system` (:278-382) takes the blocks, the partition, the complex-row scale and a complex rhs(N, nt):
  same refusals (non-finite input, zero row scale, rcond below 64 eps or `min_rcond`), anorm from block column sums
  of |Re|+|Im| (:340, the 1-norm of the real embedding), dlacn2 estimate as before, residual b - A x from unfactored
  copies of the diagonal and super-diagonal blocks (sub-diagonal blocks are never overwritten), same 2-norm (:360).
  No new procedure: the block product replaces the dgbmv loop in place.
- `factor_block_tridiagonal` (:386-423) factors the blocks in place; the band extraction and the 2x2-embedding guard
  are gone (R1).
- Closures: `potential_qnm_mod.f90:230-245`, `displacement_qnm_mod.f90:272-287` fill the complex rhs directly, pass
  the partition to the assembler, call `solve_block_system`, and `move_alloc` the solution.
- `tests/qnm/test_qnm_block_sweep.f90` re-pointed (R1): band route vs block route of the same operator (row scale
  equality, status, residual, rcond, solution gap) for 3, 1, 0 right-hand sides; the two-node partition and a first
  block holding only the centre value are refused by the entry writer; the broken-embedding case is dropped. 22 checks.
- Functions added: none (searches and nearest bodies in the acceptance reply; the residual product is inline).

### A1 byte identity, rows off the sweep (once) — PASS

| row | lines | differing | of which cpu-time fields |
|---|---|---|---|
| `test_qnm_tensor_grid` | 49 | 0 | 0 |
| `test_m0_radial_qnm` | 77 | 2 | 2 (`QNM_COST cpu s`) |
| `test_static_tide` (reaches `stationary_f_mode_mod.f90:726`) | 54 | 2 | 2 (`STATIC_CPU_SECONDS`) |

### A2 rows on the sweep (once) — PASS

All assertions pass with their existing bars. Every printed root, eigenvalue, overlap, defect and rcond is
byte-identical to base; only band residuals and cpu fields differ. Root shift 0 in every row (bar 1e-9).

| row | largest residual ratio new/base (bar 2) | rcond base / new | wall base -> new, s |
|---|---|---|---|
| `test_qnm_block_sweep` (re-pointed) | — (22/22 pass) | 2.883e-6 / 2.883e-6 | 5.3 -> 6.1 |
| `test_potential_qnm` | 1.008 | 2.931e-6 / same | 30.3 -> 27.1 |
| `test_potential_qnm_rotating` | 1.005 | 2.988e-6 / same | 17.5 -> 15.6 |
| `test_displacement_qnm` | 1.010 | 1.353e-6, 1.868e-6, 3.243e-6 / same | 47.5 -> 40.6 |
| `test_m0_rotating_qnm` | 1.014 | 1.868e-6 .. 1.866e-6 / same | 36.3 -> 27.7 |

The scaled blocks are bitwise the blocks the old route extracted (complex division by the real row scale is
componentwise), so factors, solutions and roots coincide; only the residual product and anorm summation order changed.

### A3 one 401 x 8 root (displacement closure, axis 0.80, trials (5,3) = 45, e_c 2.45333e15, seed 0.0608276) — PASS

Disposable driver (scratch, linked against each build), background sphere -> `rotation_solver` at r_ratio 0.80
(Omega_e 0.7999264), Muller start seed (1, 1 + 1e-3, 1 - 1e-3); each run alone under `/usr/bin/time -l`.

| | base | step A |
|---|---|---|
| root | 6.4355614290780e-2 + 4.4624965970626e-9 i | identical (shift 0; bar 1e-9) |
| Muller iterations / evaluations | 4 / 7 | 4 / 7 |
| root-solve wall; run wall, user CPU | 30.21 s; 30.71, 28.93 s | 22.31 s; 22.74, 21.13 s |
| wall per evaluation | 4.32 s | 3.19 s |
| peak RSS (footprint) | 1.658 GB (1.641) | 0.746 GB (0.727) |
| band residual, rcond | 6.604e-12, 6.965e-7 | 6.660e-12, 6.965e-7 |

The base root reproduces the falsifier's sweep root (`qnm_blocksweep_falsifier.md:106`) to all printed digits.
Prediction tested: peak 0.7-0.8 GB (acceptance ruling 6; the brief's ~0.5 GB omitted the unfactored copies) ->
0.746 GB. Wall per evaluation 4.32 -> 3.19 s (-26 %; the brief's 5.67 -> ~5.0 s was measured on a slower run).

### A4 structure guard — PASS

`test_qnm_block_sweep`: two radial nodes per middle block -> status 1 (`NEUTRAL_BAD_INPUT`) from the entry writer;
centre value alone in block 1 (centre rows reach node 7, two blocks away) -> status 1. Both run through
`assemble_qnm_metric_band` with `blocks`, the only route the closures use.

### Resources step A [M]

| job | wall | peak RSS |
|---|---|---|
| base build, step-A build (8 targets, `-j 2`) | 18.8 s, 18.5 s | 0.28 GB |
| base rows (10 CTest rows incl. fixtures) | 186 s | 1.25 GB |
| step-A rows (10) | 166 s | 1.43 GB (`test_qnm_block_sweep` holds band and blocks) |
| A3 base / step A | 30.7 / 22.7 s | 1.66 / 0.75 GB |

Swap 1466 MB used before (unchanged by this lane). Not checked in step A: the Makefile route; n_mu other than 6, 8;
the IL closure at 401; `min_rcond` on the block route (no caller passes it).
