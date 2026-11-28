# Real-plane block LU landing and the rounding-fragile model-query count

_GRASS `85ed8a5` → `ceccf19` (worktree `plane_lu`), M4 Max, Accelerate, one thread, gfortran Release. Rows as in [the schedule design](qnm_schedule_design.md): disp-ci, il-ci (both signs), disp-mpa, il-mpa (MPA1_SR χ 0.50, 801 × 8, (12,2) / (12,3) m = +2). Base and landed builds carry the same print-only patch (`measure.pl`: per-root certificate, query count, pencil probe). [M] measured, [D] derived._

## Part 1: why the survey model-query count moves with rounding (cause found, not fixed)

- **Observation** [M]: disp-mpa, base + logging, row scales × 1 against × 3 (exact-arithmetic invariant, rounding only). Queries 2 132 → 3 244. Passes (2), changed / unresolved windows and accepted-polish iteration counts are identical. Roots are 41/41 (gaps ≤ 8.8e-13 |ω|), true evaluations 53 / 50. The whole difference is pass-2 polish starts on the primary Hermite model. Its candidates went 175 → 309 and its rejected polishes 134 → 268 (5–6 Muller steps each, rejected by the locality test). They come in clusters of exactly n_t = 67 at 2 → 4 points (ω ≈ 7.98, 10.99; then 0.79, 2.14 as well).
- **Second observation** [M]: every cluster member has a denominator cancellation |d(x)| / Σ|w_jk/(x−x_j)^k| between 6e-12 and 1.1e-7. Isolated in-band eigenvalues have ≥ 2.8e-3. All of them pass the 128 ε = 2.8e-14 pole filter. The two extra clusters are absent from the base spectrum, so the pass-2 fit itself differs. The added print alone moved the base count 2 132 → 2 732.
- **Cause** [M]: the pass-2 confluent Hermite fit has Froissart doublets: n_t-fold eigenvalues at near-common zeros of the barycentric numerator and denominator. The denominator filter at `qnm_mode_mod.f90:2428` admits them, because its bar `pole_tolerance` = 128 ε (`:2329`) is a rounding-level constant. Their number and position follow the rounding of S. Each admitted cluster costs n_t polish starts (`polish_all` `:1130` → `polish` `:1111`) at ≈ 8 model queries each; for displacement each query also makes an exact-part closure call. The fit tolerance 1e-13 at `:1571`, below the noise of S, is the likely source of the doublets. [Unverified: the support size and stop reason of that fit were not printed.]
- **Not fixed.** Each option needs a new threshold, a new argument, or both, and may drop a genuine root near a pole of S. (a) Reject eigenvalues whose cancellation is below the fit's own training gap; this needs a new argument to `barycentric_spectrum`. The separation measured here is 1.1e-7 (clusters) against 2.8e-3 (isolated), and it is unproven near genuine poles of S. (b) Polish one start per cluster; this needs a cluster radius and can merge a genuine root. (c) Stop the fit at the measured floor of S; this changes the model and possibly the roots. Payoff [D]: base disp-mpa spends 1 072 of its 2 132 queries on doublet polishes, about 4 s at ≈ 3.7 ms per query (design: +4 242 queries cost +15.8 s); other roundings spend more. Reopen on owner approval of (a).

## Part 2: landed `ceccf19`, block LU on real and imaginary planes (LU form)

- **Change** (`perturbation_grid_mod.f90`, net +39 lines):
  - At the row scaling, each block row moves to `planes` (2s rows: real, then imaginary), with 2s trailing columns that hold the LU of the real embedding [Dr −Di; Di Dr] of the Schur block (`dgetrf`, `pivots`) (`:886`).
  - `factor_block_banded` (`:983`) forms the upper blocks D⁻¹A₁₂ by `dgetrs` in place; Schur updates are `plane_product` (`:1031`).
  - `apply_block_inverse` (`:1061`) sweeps planes in place, with one product per block and side and the embedding solve for D.
  - DLACN2 runs on its own [Re; Im] vector with no copies (`:908`). The right-hand side is moved into planes once, together with the row scaling.
  - Removed: the complex `zgetrf` / `zgetrs` / `zgemm` path, the `part` / `neighbour` copies and the interleaved estimator vector.
- **Inverse form measured and rejected** [M]: `34b3ea2` used an explicit D⁻¹, as designed, and failed the root bar.
  - il-mpa root 16 (ω = 8.9677 + 4.66e-6 i) moved 6.7e-11 / 1.0e-10 |ω|, which is 8.5× / 12.9× its allowance; disp-mpa root 28 moved 7.6× / 2.7×.
  - At root 16's frequency, the rounding-only scatter (row scales × 3) of S is 1.4e-14 for the base, 3.1e-11 for the inverse form and 2.1e-14 for the LU form. The explicit inverses lose accuracy there: their forward error grows like κ(D_b)², against κ(D_b) for LU solves.
  - Prototypes A and B shift root 16 the same way (2–2.6e-11 |ω|). Against the inverse form the LU form costs −1 to +6 s of wall (below).

| Row | Wall, s: base (two runs) → landed (two runs) | Change | Inverse form, s | Model queries base / landed | Peak RSS GiB base / landed |
|---|---|---:|---|---|---|
| disp-ci | 44.73, 44.63 → 22.26, 22.62 | −49.8 % | 19.91, 19.90 | 756 / 757 | 0.42 / 0.48 |
| il-ci | 74.52, 74.48 → 52.63, 55.20 | −27.6 % | 52.36, 52.31 | 2 606 / 2 438 | 0.75 / 0.79 |
| disp-mpa | 165.25, 167.01 → 97.41, 98.88 | −40.9 % | 98.79, 98.89 | 2 132 / 3 202 | 1.99 / 2.16 |
| il-mpa | 150.25, 150.47 → 106.81, 110.32 | −27.8 % | 103.73, 104.10 | 3 394 / 3 029 | 2.13 / 2.09–2.31 |

- **Roots** [M]: 135/135 one to one, with equal labels and node counts; repeated runs are bitwise equal.
  - Worst gap as a fraction of max(certificate × |ω|, 1e-12 |ω|): disp-ci 0.090, il-ci 0.096, il-mpa 0.84 (root 16: 0.015). Certificates (relative Newton estimates) span 1.6e-16 … 9.8e-11.
  - disp-mpa misses on one root: root 28 (ω = 2.31804 − 6.34e-5 i, certificate 1.05e-14) at 1.82 (Re) and 1.00 (Im). This is the rounding floor of that root, not a loss of accuracy. At its frequency S differs from the base by 9.6e-15 (the base's own × 3 scatter is 3.4e-15, the LU form's 1.6e-14), and the base's own × 3 run moves the root by 0.88× the allowance.
  - CI tables: every frequency is equal in all 10 printed digits; Im moved by ≤ 1.2e-11 Hz, which is ≤ 3.3e-5 of Im on the weakest-damped disp-ci root (2.8e-7 Hz).
- **Report-only** [M]: S / S′ / S″ gaps at 1/8, 1/2, 7/8 of the band + 0.0125i, normalised by max(1, ‖S_base^(k)‖_F), are ≤ 6.4e-14 / 2.1e-12 / 4.1e-11 (largest at the disp-mpa midpoint). Swapouts are zero in every run.
- **Condition estimate** [D]: it is still DLACN2's 1-norm estimate of the inverse of the row-scaled operator's real 2N embedding.
  - The vector is now ordered [Re; Im], a symmetric permutation that leaves both norms unchanged. A_s⁻¹ and A_s⁻ᴴ are applied through LU solves of the embedded diagonal blocks, with no explicit inverses. The column sums are the same entrywise sums.
  - [M] At every certified root the rcond ratio new / old is within 1 ± 1e-10. The `test_qnm_block_sweep` rcond equals the band route (2.883e-6). Its solution gap against the independent band solver is 4.19e-13 / 2.41e-13, against 4.53e-13 / 1.18e-13 for the base.
  - Both refusal controls still fire: the IL corotation refusal (`test_potential_qnm.f90:1242`) at rcond 8.502470e-15 (base 8.502673e-15), and the shared-survey near-singular refusal (`test_qnm_band_survey.f90:166`) at 4.4408921e-16. The singular-LU sample refusal also still fires (status 4, 1 LU, rcond −1).
- **Names**:
  - `plane_product` is the approved helper; its nearest body is `subtract_block_product` (`:960`, `zgemm` on the unfactored complex operator), which stays for the residual replay.
  - `block_row%planes` is the L2 factor store of the approved design (§3), read here as part of stage 2; `block_row%pivots` is the existing component, reused for the embedding pivots. Nothing else is new.
- **Call sites served by the one body** (`solve_block_system` → `factor_block_banded` / `apply_block_inverse`):
  - `qnm_tensor_grid_mod.f90:594`, reached from `displacement_qnm_mod.f90:1094`, `potential_qnm_mod.f90:1012, 1899` and `dirac_qnm_mod.f90:355, 360`;
  - `displacement_qnm_mod.f90:1117, 1135` and `potential_qnm_mod.f90:1933, 1953`;
  - `test_qnm_block_sweep.f90:67` and `test_qnm_band_survey.f90:510`. The neutral solvers do not use the block LU.
- **Suite**: `ctest --preset release` on `ceccf19`: 75/75 passed in 112.5 s. **Not checked**: any BLAS other than Accelerate; stages 3–4; the residual replay at survey scale (exercised only by the block-sweep and band-survey tests); a quad-precision reference for roots 16 and 28; il-ci and disp-ci root-frequency probes.

[TSV](plane_lu_landing.tsv) · [evidence](plane_lu_landing_evidence.tar.zst) · [MD5](plane_lu_landing_evidence.tar.zst.md5)
