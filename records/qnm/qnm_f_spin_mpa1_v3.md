# MPA1_SR F and H1 spin sequence with TT widths

2026-11-29. One GRASS build at `adf0a0087d6c4bda4cb415f1e462bb0dca32fbe4` produced 26 F and 28 H1 rows. All 54 poles passed the v2 acceptance rules and have finite TT widths.
GR, uniform rotation, GREEN_CELL and Mb = 2 M☉. Equilibria used the archived adapter with 801 × 41 Legendre, LMAX 10 and a 1e−12 stop. All 31 equilibrium jobs converged. The largest final update was 9.388e−13, a marginal pass.
QNM used 801 × 8 with refinement 1, F (8,3), H1 (10,0) on the sphere and H1 (10,3) when rotating. Direct Müller used seed × (1, 1.001, .999), tolerance 1e−10 and 30 iterations.
Existing targets used the complex v2 pole as seed. The new targets used the zero-Im Ωₑ² secant through the regenerated χ=.050 and .100 poles. Their equilibria used successive warm starts from χ=.050.
The pole and TT readout shared the coefficient-form setup. `displacement_tt_width` used the accepted native trial vector. The archived overlaps and node diagnostics use the original trial coordinates. No new Fortran procedures were added. [TT readout](../../src/qnm/quasiradial/displacement_qnm_mod.f90#L1604)

| Mode | χ target | Spin (Hz) | Re ω (code) | Im ω (code) | TT width (code) |
|---|---:|---:|---:|---:|---:|
| F | .067 | 133.643 | 2.43526273419 | 3.13637211e−8 | 3.47689986e−8 |
| F | .083 | 165.348 | 2.43354184120 | 7.89219680e−8 | 8.19972466e−8 |
| H1 | .067 | 133.643 | 5.62061215478 | −4.12430574e−9 | 5.16485427e−9 |
| H1 | .083 | 165.348 | 5.61534708359 | 3.40396143e−9 | 1.22354413e−8 |

Relative pole drift exceeded 1e−8 at 10 F and 11 H1 targets. The largest F drift was 1.1030e−4 at χ=.837. The largest H1 drift was 6.0597e−4 at χ=.825, with |ΔRe| = 3.1631e−3 and |ΔIm| = 6.7292e−4.
The v2 flag rules marked H1 at χ=.650, .675, .692, .712, .800, .812 and .825. No F row met the v2 overlap-drop or node-change flag against its v2 values. The evidence records every overlap change and retains the v2 flags.
H1 χ=.825 changed its sixth ray from two nodes to one. Its overlap was 0.94592 against the regenerated χ=.819 midpoint and 0.75677 against the preceding delivered χ=.812 row. The χ=.819 auxiliary pole itself moved from 5.365484724 + 0.010188738i to 5.362009606 + 0.009964677i.
F χ=.692 uses its preceding delivered χ=.550 row for the overlap (0.82578). V2 reported 0.82839 against the χ=.575 midpoint.
Excluded v2 targets (χ×1000) were F 600, 650, 675, 687 and H1 818, 837.

All 151 watched jobs together used 1,172 s of wall time inside the suite lock. Peak RSS was 2.788 GiB (H1 χ=.250), with zero observed swapouts. Per-job wall, CPU and RSS are in `observed/resources.tsv`.
The evidence contains per-row |ΔRe|, |ΔIm|, adjacent and branch overlaps, node comparisons and flags in `observed/row-diagnostics.tsv`. The archived capture reproduced the TSV and diagnostics byte for byte.

[54-row TSV](qnm_f_spin_mpa1_v3.tsv) · [Evidence and replay](qnm_f_spin_mpa1_v3_evidence.tar.zst) · [MD5](qnm_f_spin_mpa1_v3_evidence.tar.zst.md5)
