# MPA1_SR low-spin anchor, 2026-11-29

Both χ=.100 poles on GRASS `9c5dc659e7cc6cb7aff7653c22ff1eac16bb5f64` missed the v2 table tolerance. Stopped before χ=.067 and .083. No new rows or flags.
GR, uniform, GREEN_CELL, Mb = 2 M☉, equilibrium 801 × 41 Legendre, LMAX 10, stop 1e-12. QNM 801 × 8, background refinement 1. Archived EOS and panel hashes and all three anchor namelists matched.
The cold equilibrium reached χ=0.09999995245238032 with final update 9.3261e-13. Both direct Müller solves converged in two iterations with reduced residuals below 4e-16.
Tolerance per component is max(final relative Müller step, 1e-12) × |ω|. Both components failed for each mode. Using the archived steps gives the same verdict. [v2 table](qnm_f_spin_mpa1.tsv)

| Mode | v2 Re | v2 Im | Replay Re | Replay Im | abs ΔRe | abs ΔIm | Tolerance |
|---|---:|---:|---:|---:|---:|---:|---:|
| F (8,3) | 2.431328831606875 | 1.712085410719872e-07 | 2.4313288316912884 | 1.7112051869389647e-07 | 8.44134e-11 | 8.80224e-11 | 6.24113e-11 |
| H1 (10,3) | 5.608643250178279 | 1.985397120641010e-08 | 5.6086432502406645 | 1.9867946742856526e-08 | 6.23857e-11 | 1.39755e-11 | 5.60864e-12 |

| Run | Wall (s) | Peak RSS (GiB) |
|---|---:|---:|
| χ=.100 equilibrium | 10.618 | 0.089 |
| χ=.100 F | 26.486 | 1.817 |
| χ=.100 H1 | 27.090 | 2.021 |

Build jobs (wall s / peak GiB): initial configure 1.417 / 0.086 (omitted tracked EOS generator), configure 0.305 / 0.016, build 35.944 / 0.768, Green object 1.115 / 0.096, test utilities 0.204 / 0.039.
Link jobs (wall s / peak GiB): F 0.507 / 0.069, H1 0.711 / 0.101, census 0.912 / 0.090, strict-stop object 0.912 / 0.133, strict-stop link 0.507 / 0.071.
Single-thread solves, build −j 2, zero measured swapouts across 13 locked jobs. Reused the archived drivers and switched the Green adapter import to the current EOS quadrature module. No new Fortran procedures.
[Replay and logs](qnm_f_spin_mpa1_lowspin_evidence.tar.zst) · [MD5](qnm_f_spin_mpa1_lowspin_evidence.tar.zst.md5)
