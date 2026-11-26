# GRASS full suite trim · 2026-11-25

Baseline `c53d40b` (79 entries). Release, GNU Fortran 15.2 with Accelerate. The detached worktree used the main checkout's existing panel and one solver/BLAS thread per test.

## Assertion and reference map

| Old CTest entry | Current entry and checks |
| --- | --- |
| `physical_f_mode_fixed_mass` | Same name. Cold fixed-M shooting at 201×41, enriched acceptance, successful status and result, finite diagnostics, mode export. Capture/replay compares the successful export exactly. |
| `physical_f_mode_reject_continuity` | `physical_f_mode_fixed_mass`. Same candidate, original conservation threshold, finite residual and shift diagnostics, only conservation fails, full production error and nonzero exit, no rejected file. |
| `physical_f_mode_reject_point` | `physical_f_mode_fixed_mass`. Same candidate, original point threshold, finite residual and shift diagnostics, only enrichment shift fails, full production error and nonzero exit, no rejected file. |
| `test_dirac_qnm` | `test_dirac_qnm_spectrum`. Setup/solve, real/imaginary root classification, pole/equator agreement, node counts F–H3, pinned F/H1, optional empty band, wrong lapse, production entry root equality, invalid setup and ST refusals. |
| `test_dirac_qnm_spectrum` | Same name. Existing spherical and five-field root solves, parity, field count, residual, spherical F/H1 agreement and rotating F overlap on the same 1/.998/.8 ladder. |
| `test_nonradial_block` | Same name. Original enabled cold process, exactly one output block and original 27-line oracle with the same frequency/damping/shift checks and signed rows. |
| `test_nonradial_block_off` | `test_nonradial_block`. Separate cold MODE_DEFAULT process, cleared properties file, exactly one block and both lines of the original disabled oracle. |
| Other 72 entries | Same checks and pins. Output-directory setup now creates isolated paths for the existing fixtures. |

`git diff --exit-code c53d40b -- tests/reference` passed. No reference file moved, no pinned number or tolerance changed. The Dirac CTest inputs use the same two rotating axis ratios from `dirac_qnm_five_field.nml`; its single cold monopole solve serves both sets of checks. Loose Dirac, unstable Dirac and the rotating nonradial check remain independent. Every grid and every solver run's root/mode selection is retained. Two redundant fixed-M shooting trajectories and the duplicate Dirac monopole solve are removed.

## Output paths and byte checks

Paths derive from the single `test_runtime_paths` CMake function, extracted from the old output fixture and CTest working-directory setup. Test working directories alias the existing relative paths to `artefact/Cont/<test>/` and `artefact/Res/<test>/`. The three EOS producers use explicit fixture dependencies, and the restart integration test writes its own input. The four working-directory-relative pinned inputs are copied byte for byte. Production path modules are identical to base.

Acceptance and replay use `accept_stationary_candidate` from `src/neutral/neutral_constraint_mod.f90`. The replay candidate's continuity residual was 0.01899416397464322 and the axis-ratio shift was 1.145046580987305e−5. The conservation probe used limits (0.0093, 0.001), and the shift probe used (0.05, 3.6e−6). Both used the production gates and writer, required the full error line and a nonzero process exit, and checked no rejected export. The old three entries cost a median 108.61 s. The merged targeted entry took 38.80 s.

`cmp` passed for the full fixed-mass export (1,746,524 bytes, SHA-256 `5c87d1c446e5ae9b68ab69e08505fd720337dce1a19336c4a757f77cdb1a11c2`) and the deterministic success diagnostics. A disposable 401×41 probe on the established rotating m=0 root at axis ratio .99 called the production finish entry with fixed baryon mass. Its export (1,129 bytes, SHA-256 `b941132b9abe560079f760907bbdb374d4812a456351e6722d1744b86d254158`) and finish diagnostics were also byte-identical. The positive replay matched the original export within the merged test.

A production-style 201×41, fixed-baryon-mass MPA1 run with QNM output disabled produced the same paths before and after. `Cont/{checkTOV,moment_tail,properties,velocity}.dat`, `Res/1dprofile.dat`, `Res/res.rst`.

Added functions found by `rg -n 'create_output_dirs|finish_neutral_constraint|write_stationary_f_mode|measure_dirac_spectrum|read_binary_restart' tests src`. `test_runtime_paths` extends the previous output fixture. `check_strict_monopole` and `accept_stationary_candidate` move their existing bodies. Test-only `candidate_snapshot` uses the existing restart stream-I/O pattern but carries exact in-memory stationary acceptance and writer inputs. The equilibrium restart schema and the formatted eigenfunction export cannot restore that candidate exactly.

The paired Dirac run passed 29 checks. The old counts were 14 and 19, with four shared setup/root assertions. The nonradial checker passed the 2-line disabled output and both unchanged 27-line oracles. The merger keeps the independent disabled startup by giving it its own executable process and starting it before the enabled case.

Exact refusal reasons are `neutral: null candidate fails physical conservation; increase trial space or resolution` and `neutral: trial enrichment shifts the neutral axis ratio beyond neutral_point_tol`.

## Locked timing

Each full Release run used `ctest --test-dir build -j N --output-on-failure` under `/tmp/GRASS-suite.lock.d`. Wall is CTest real time. CPU is `/usr/bin/time -l` user plus system time. RSS is peak sampled sum across descendants (0.25 s cadence). The baseline timer recorded per-process max RSS only, up to 2.07 GiB. Logs and load, swap and peak samples are in `build/evidence/`.

| Suite | Median wall (s) | Median CPU (s) | Peak tree RSS (GiB) |
| --- | ---: | ---: | ---: |
| Baseline, 1 worker | 594.78 | 590.36 | — |
| Final, 1 worker | 542.24 | 540.19 | 2.163 |
| Final, 2 workers | 275.43 | 546.19 | 2.212 |
| Final, 4 workers | 145.50 | 578.48 | 3.046 |
| Final, 6 workers | 100.75 | 601.18 | 3.290 |

Medians use the last three runs. A spread above 5% triggered two extra runs at 2 workers and one at 4 workers. The accepted windows were 2.9% (baseline), 2.7% (1), 4.8% (2, marginal), 3.8% (4) and 4.3% (6). The RSS column uses the largest sample over all matrix repeats.

Selected `ctest --preset release` with 6 jobs. It cuts wall by 30.8% versus 4 workers with 3.9% additional CPU and cuts wall by 83.1% versus the serial baseline. Six was the fastest measured choice. Data beyond six workers remain unmeasured.

| Run log | Wall (s) | CPU (s) | RSS (GiB) | Start load, 1/5/15 min |
| --- | ---: | ---: | ---: | --- |
| baseline-serial-1 | 600.96 | 590.36 | - | 7.40/5.71/4.48 |
| baseline-serial-2 | 594.78 | 590.91 | - | 3.64/4.32/4.34 |
| baseline-serial-3 | 583.81 | 579.96 | - | 5.05/4.64/4.33 |
| final-j1-1 | 549.84 | 542.37 | 1.932 | 5.12/4.65/4.13 |
| final-j1-2 | 535.51 | 532.92 | 2.163 | 4.58/7.79/6.42 |
| final-j1-3 | 542.24 | 540.19 | 2.086 | 4.58/5.09/5.47 |
| final-j2-1 | 297.09 | 590.56 | 2.129 | 8.69/7.39/6.46 |
| final-j2-2 | 314.45 | 623.18 | 2.019 | 7.41/7.59/6.83 |
| final-j2-3 | 285.91 | 567.43 | 2.009 | 7.03/7.23/6.86 |
| final-j2-4 | 275.43 | 546.19 | 2.186 | 7.06/7.09/6.90 |
| final-j2-5 | 272.86 | 541.37 | 2.212 | 6.80/6.75/6.78 |
| final-j4-1 | 140.47 | 558.08 | 2.574 | 5.66/6.46/6.66 |
| final-j4-2 | 145.50 | 578.48 | 3.046 | 7.33/6.85/6.79 |
| final-j4-3 | 148.64 | 591.74 | 3.022 | 7.84/7.29/6.97 |
| final-j4-4 | 143.13 | 569.62 | 2.611 | 6.89/7.13/6.96 |
| final-j6-1 | 97.20 | 578.57 | 3.156 | 6.56/6.94/6.91 |
| final-j6-2 | 100.75 | 601.18 | 3.230 | 8.58/7.58/7.16 |
| final-j6-3 | 101.41 | 605.13 | 3.290 | 9.95/8.38/7.52 |
| chosen-j6-4 | 96.63 | 576.21 | 3.276 | 6.08/7.72/7.46 |
| chosen-j6-5 | 99.47 | 594.36 | 3.342 | 9.14/8.43/7.77 |

After the changes, all 75 entries passed each full run. The final three matrix runs and the two additional six-worker runs form a five-pass streak. Their 96.63–101.41 s range is a marginal 4.95% spread, with peak summed RSS 3.342 GiB. Adding the other lane's stated 3.6 GiB allowance gives 6.942 GiB against the 20 GiB cap.

Targeted step wall times and start load (1/5/15 min) were isolation 4.32 s (4.34/3.38/3.61), Dirac 15.08 s (6.62/3.90/3.80), nonradial 28.64 s (6.31/3.97/3.82), and stationary 39.32 s (7.41/4.69/4.10).

The 12 root Cont/Res files retained paths, hashes and metadata through the matrix and the streak. Two simultaneous `ctest -j 2` runs in distinct detached worktrees both passed 75/75 with distinct artifact inodes. The pair took 299.05 s wall and 1177.71 s CPU, starting at load 8.55/8.63/7.95, with 3.909 GiB summed RSS. The fresh worktree created neither root output directory.
Deferred shared S/B donors [C] save roughly 1 s serial (six duplicate builds × the ~0.18 s cold sphere/off case as a proxy). Reopen if a profile shows material donor time. Linux and the legacy Make suite were outside this validation. Commits are `bac6376`, `ef9d16d`, `79ad5e2`, `109e77a` and `e004725`.
