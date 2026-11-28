# Storage-order QNM jets and chunked IL weak projection

2026-11-28. Baseline `8015a87`, arm64 gfortran 15.2 Release with Accelerate and one BLAS thread. [Schedule design](qnm_schedule_design.md) · [Plane-LU recipes](plane_lu_landing.md)

- **B retained** in `6b40572` (+28 lines, 88 added and 60 removed). `potential_qnm_mod.f90:1800,1989,2071` batches consecutive wet points in slices of up to 256 per ray. Two `dgemm` products per slice and derivative order read the full trial matrix in place. The filled operand absorbs signs and volume.
- **A removed** (+63 candidate lines, zero landed). Each of its four wall-time ranges overlapped B's. The 3.16 s first IL MPA gain shrank to 0.51 s on the repeat, within the 3.61 s A spread.
- A candidate anchors in the archived patch. `qnm_tensor_grid_mod.f90:805,917,1022` batched radial-order derivatives, packed one node panel per frequency-derivative product, and read diagnostic values directly from X.
- `potential_qnm_mod.f90:1093,1808` adapted the pointwise interpolation and coefficient-form projection to the packed derivatives with compact centre and surface storage. `displacement_qnm_mod.f90:952,1107` batched the two radial jet sets. `test_displacement_qnm.f90:309` adapted the assembled-operator comparison.
- Zero new production routines. `rg` over the projection and jet call sites found the in-place BLAS precedent and point update in `potential_qnm_mod.f90:769,1784` and the single-field derivative precedent in `perturbation_grid_mod.f90:1125`. The solve still returns complex X.

| Part | Row | K1 roots | K1 worst Re / Im allowance | K2 before → after, seconds |
| --- | --- | ---: | ---: | --- |
| B | il-ci | 39/39 | 0.035622 / 0.003092 | 52.95, 51.99 → 51.63, 51.10 |
| B | il-mpa | 20/20 | 0.059878 / 0.079957 | 104.73, 103.94 → 96.91, 97.87 |
| A | disp-ci | 35/35 | 0 / 0 | 21.91, 22.60 → 21.91, 22.17 |
| A | il-ci | 39/39 | 0.027608 / 0.003117 | 51.63, 51.10 → 49.69, 52.51 |
| A | disp-mpa | 41/41 | 0.062646 / 0.028731 | 92.97, 96.34 → 94.64, 95.68 |
| A | il-mpa | 20/20 | 0.099809 / 0.027573 | 96.91, 97.87 → 93.75, 97.36 |

K1 pairs roots in survey order against `8015a87`, with allowance `max(certificate, 1e-12)*abs(omega_base)`. All node counts equal, zero rounding-level misses. K2 compares B to baseline and A to B. IL MPA query counts were 3029 → 1302 → 1301, and displacement MPA counted 3202 → 3873 for B → A.
K3 max Frobenius gaps for S, S′, S″ divided by `max(1, norm(base))`. B 3.393e-15 / 2.715e-15 / 1.083e-14. A 3.393e-15 / 1.539e-13 / 5.573e-12. Three band probes per row, first sign for IL CI.
K4 `ctest --preset release` passed 75/75 on retained B under the suite lock in 112.61 s. All pins passed their tolerances.
Rotating displacement pins unchanged. Across 39 rotating IL rows, printed f / Im / df / dIm changes were 0 / 33 / 9 / 35 with maxima 0 / 8.1e-12 / 1.0000008e-8 / 6.4e-11 Hz against base. Reference files unchanged.

Peak single-survey RSS 2.31 GiB. Zero swapouts during surveys and suite. `wait4` supplied RSS when Darwin `time -l` was blocked by the sandbox. A faulty initial lock handoff overlapped B report-only probes and the first A compile for about 17 s. K2 and K4 ran independently.
Not checked outside Accelerate. Jet and weak phase shares unavailable from the production clocks. A was removed before the release suite.

[Evidence](stage3_jets_weak_evidence.tar.zst) · [MD5](stage3_jets_weak_evidence.tar.zst.md5)
