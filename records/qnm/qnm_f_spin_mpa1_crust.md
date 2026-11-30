# MPA1 crust F and H1 spin sequence at sixteen solver rays

[M] 2026-11-30. GRASS `d449499bba9e897a25a73673a91f94db7005c484`. EOS `MPA1_crust.dat`, MD5 `272fa03c0d97cdb82fc255675daad27e`.
[M] GR, uniform rotation, Mb = 2 M☉, 801 × 41 Legendre, LMAX 10, cell Green. The warm-start chain converged at all 21 targets through χ=.700.
[M] Scope. Current equilibrium stop 1e−9 (v4 used 1e−12). Largest accepted final update 9.896e-10. [Solver](../../src/theory/rotation_solver_mod.f90#L49)
[M] The divergence guard stopped the single χ=.706 equilibrium shoot. Both mode rows retain the failure status. [Divergence guard](../../src/theory/spin_relaxation_mod.f90#L377)
[M] QNM used 801 × 16, refinement 1, F (8,3), H1 (10,0) at χ=0 and (10,3) when rotating.
[M] Real spherical Dirac seeds selected by node count. Rotating seeds used the last accepted crust Re + i·TT. Müller starts × (1, 1.001, .999), tolerance 1e−10, 30 iterations.
[M] TT from displacement_tt_width. Branch overlap and nodes from the v4 replay. Legacy flags columns compare archived MPA1_SR v3 with this crusted sequence.

[M] F returned 17/18 poles, 16 eligible continuation rows. Flags `equatorial_nodes` at χ .550. `leading_l` at χ .550.
[M] F uses direct convergence from χ=.692. Overlaps by target were .692 0.98354, .700 0.99681. Leading harmonics were .692 l=2, .700 l=2.
[M] F χ=.550 had 1 equatorial node and leading l=2. The next F seed came from χ=.500.
[M] F sphere raw Im ω +0.007716406, TT 2.554594e-24 in code units.
[D] F |Im − TT|/TT exceeded 5% at 16/17 rows with positive TT. Median 16682%.
[M] H1 returned 21/22 poles, 13 eligible continuation rows. Flags `branch_overlap` at χ .500, .550, .600, .650, .675, .687, .692, .700.
[M] H1 sphere raw Im ω -0.0009975501, TT 8.07707e-25 in code units.
[D] H1 |Im − TT|/TT exceeded 5% at 21/21 rows with positive TT. Median 3070.1%.

[M] OscillationTub used the same EOS knots and GRASS tail at central energy density 8.666965541e+14 g cm⁻³. Pressure-scaled RK4 steps reached a positive tail cutoff.
[M] Converted-table TOV mass 1.7641558808 M☉ against 1.764155945 M☉ (-3.642e-06%).
[M] The scratch OscillationTub RKF45 guard was adjusted to allow a final grid-aligned step below 1e−12 km after H1 hit a 1.12e−13 km endpoint remainder. The radial run reproduced the validated mass.
[D] χ=0 F Re frequency 3152.242803 Hz versus 3167.979938 Hz, -0.49676% relative to OscillationTub.
[D] χ=0 H1 Re frequency 7261.318005 Hz versus 7276.040083 Hz, -0.20234% relative to OscillationTub.
[M] 29.92 min summed watched wall, peak RSS 6.847 GiB (h1-200), zero observed swapouts.

[Table](qnm_f_spin_mpa1_crust.tsv) · [Flags](qnm_f_spin_mpa1_crust_flags.tsv) · [Evidence and replay](qnm_f_spin_mpa1_crust_evidence.tar.zst) · [MD5](qnm_f_spin_mpa1_crust_evidence.tar.zst.md5)
