# MPA1 high-spin displacement trial sets

_2026-11-29 · GRASS `1ed6b6d` · χ=.55 and .60_

[C] **Yes**, changing only the trial set reverses the negative tracked pole Im in all three delivered v3 rows, from −7.98e−6 to +1.59e−4 for F and from −1.09e−4 / −4.12e−4 to +7.77e−6 / +8.71e−6 for H1 with (5,2).

[M] The v3 801 × 41 CELL equilibria at χ=.50/.55/.60 are SHA-256 identical to the archive. Largest final update 9.12e−13, a marginal pass of the 1e−12 stop. QNM 801 × 8, refinement 1, one seed per mode and spin for all sets, direct Müller seed × (1, 1.001, .999), tolerance 1e−10, 30 iterations.
[M] First high-spin solve, F χ=.55 (8,3), reproduced v3 to the requested digits. Measured 2.306505975171855 − 7.983740667e−6i versus archived 2.306505975171617 − 7.983740627e−6i.
[M] All 12 high-spin poles and six χ=.50 references passed the direct certificate. High-spin maxima were 7.81e−11 for the last relative step and 1.63e−13 for the reduced residual (full values in TSV).

[M] Pole Im and TT errors follow the order (5,2), (12,2), tracked (F (8,3), H1 (10,3)). Frequencies are in code units. TT error is |Im − TT|/|TT|. Spreads are max − min over the three returned poles.

| Mode, χ | Pole Im in trial order | Im sign flip, spread | TT errors in trial order | Within 10% of own TT | Re spread (relative to tracked Re) |
|---|---|---|---|---|---|
| F, .55 | +1.587e−4, +2.995e−3, −7.984e−6 | Yes, 3.003e−3 | 0.443%, 1841%, 105% | (5,2) | 1.609e−3 (0.0698%) |
| F, .60 | +2.140e−4, −2.662e−2, −2.924e−3 | Yes, 2.684e−2 | 0.105%, 24710%, 1534% | (5,2) | 2.479e−2 (1.078%) |
| H1, .55 | +7.766e−6, +1.132e−5, −1.089e−4 | Yes, 1.202e−4 | 11.28%, 60.20%, 1688% | None | 2.805e−3 (0.0518%) |
| H1, .60 | +8.708e−6, +9.367e−5, −4.117e−4 | Yes, 5.054e−4 | 16.96%, 975.2%, 4838% | None | 2.479e−3 (0.0458%) |

[M] Each Im spread exceeds 10% of even the largest |Im| in its row. At F χ=.55, (5,2) and tracked both have zero nodes and leading ℓ=0, overlap ≥.99917 to their same-set χ=.50 references, and |ΔRe|=2.24e−5.
[M] F (12,2) is ℓ=2-led at both spins. F χ=.60 (8,3) is also ℓ=2-led, with one equatorial node and χ=.50 overlap 0.99461. These three poles fail the v3 F branch rule. H1 has one equatorial node and overlap ≥.9591 for all sets, with leading ℓ=4 in (10,3) and ℓ=2 in the others.
[C] For the spin table at these two spins, use (5,2) for F. For H1, (5,2) gives the closest pole to TT and both widths should be shown with the measured discrepancy. The (12,2) starting set is sensitive in the seeded measurement. Root selection by the production survey remains unverified. [Survey trial order](../../src/qnm/qnm_survey_route_mod.f90#L9)
[M] 294.2 s active wall, 315.7 s CPU, peak 2.782 GiB overall and 2.548 GiB for (12,2), zero swapouts. Reused the v3 equilibrium, overlap and seeded driver plus the existing TT routine. No new Fortran procedures. [Direct solver and TT routine](../../src/qnm/quasiradial/displacement_qnm_mod.f90#L1511)

[18-row TSV](trial_set_high_spin.tsv) · [Logs and replay](trial_set_high_spin_evidence.tar.zst) · [MD5](trial_set_high_spin_evidence.md5)
