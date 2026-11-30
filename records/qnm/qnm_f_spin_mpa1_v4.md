# MPA1_SR F and H1 spin sequence at sixteen solver rays

[M] 2026-11-29. GRASS `04e9cc6cf53f3a456289aaa3c791757283b1335e`. One build, 26 F and 28 H1 rows.
[M] v3 equilibria recipe, 801 × 41 Legendre, LMAX 10, GREEN_CELL, uniform GR, Mb = 2 M☉, stop 1e−12.
[M] Donor SHA-256 sets matched v3 at 31/31 targets.
[M] QNM used 801 × 16, refinement 1, F (8,3), H1 (10,0) at χ=0 and (10,3) when rotating.
[M] Müller used v3 Re + i·TT times (1, 1.001, .999), tolerance 1e−10 and 30 iterations, once per row.
[M] F χ=.550 control at eight rays matched the archived printed pole with its original seed. At sixteen rays the relative difference from the trial-grid (8,3) pole was 9.07e-14.

[D] d = |Im − TT|/TT for positive TT. χ values below are targets. Percentages compare eight to sixteen rays.
[D] F median d 686.3% → 1.996%. Maximum rotating d 3.743e+04% → 2.993e+04%. Largest relative Re change 6.805% at χ=.750.
[D] F d > 5% at 8 rays (17) χ 0, .025, .050, .067, .500, .550, .692, .700, .706, .712, .725, .750, .800, .812, .818, .825, .837.
[D] F d > 5% at 16 rays (10) χ 0, .025, .050, .067, .725, .800, .812, .818, .825, .837.
[M] F rule and run flags none.
[D] H1 median d 629.1% → 17.86%. Maximum rotating d 1.503e+04% → 1.502e+04%. Largest relative Re change 1.136% at χ=.750.
[D] H1 d > 5% at 8 rays (20) χ 0, .025, .050, .067, .083, .100, .500, .550, .600, .650, .675, .687, .692, .700, .706, .712, .725, .750, .800, .825.
[D] H1 d > 5% at 16 rays (20) χ 0, .025, .050, .067, .083, .100, .550, .600, .650, .675, .687, .692, .700, .706, .712, .725, .750, .800, .812, .825.
[M] H1 rule and run flags `branch_overlap` (4) at χ .750, .800, .812, .825.
[D] At the F χ=.550 anchor, d fell from 105.1% to 0.5672%.
[D] The sphere has near-zero TT. Its d is 8.565e+17% → 5.564e+17% for F and 1.18e+18% → 2.131e+18% for H1.
[M] F at χ≥.692 uses direct convergence. The smallest adjacent overlap there was 0.002223 at χ=.750.
[M] H1 χ=.825 used the archived .819 branch vector. Overlap failures retained the rows and their available values.
[M] H1 overlap flags measured χ=.750 0.8776 (v4 χ=.725), χ=.800 0.751 (v4 χ=.725), χ=.812 0.7879 (v4 χ=.725), χ=.825 0.0486 (v3 χ=.819).
[M] Watched jobs used 42.2 min inside the suite lock, with peak RSS 6.84 GiB and zero swapouts.

[Table](qnm_f_spin_mpa1_v4.tsv) · [Flags and signed changes](qnm_f_spin_mpa1_v4_flags.tsv) · [Evidence and replay](qnm_f_spin_mpa1_v4_evidence.tar.zst) · [MD5](qnm_f_spin_mpa1_v4_evidence.tar.zst.md5)
