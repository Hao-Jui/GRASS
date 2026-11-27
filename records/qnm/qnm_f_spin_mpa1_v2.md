# MPA1_SR F and H1 spin sequence

2026-11-27, GRASS `b63fd77b62f7a5f8d4865c402dc1336e42a56f5c`. GR, uniform rotation, GREEN_CELL, Mb = 2 M☉, equilibrium 801 × 41 Legendre, LMAX 10. QNM 801 × 8, background refinement 1.
The archived scratch adapter sets the equilibrium stop to 1e-12. Sphere and χ=0.10 use the archived cold-start controls. Other starts follow the archived member list.
The exact Green supply and surface-power readout are active. F uses (8,3) throughout. H1 uses (10,0) on the sphere and (10,3) when rotating. Primary seeds are the same-mode, same-target real parts of the previous table, with zero imaginary part.
The scratch-only `transfer_green_state` procedure moves the converged Green representation between jobs. The closest routine, `green_state_save`, retains it in memory. The sphere sidecar and restart round trips were byte-identical, and a mismatched sidecar was rejected. [In-memory state](../../src/theory/green_evaluation_mod.f90#L40)

| Check | Im × 10⁹ | Reference | ΔIm × 10⁹ | ΔRe (code) |
|---|---:|---:|---:|---:|
| F χ=0.000 | -1.940992723 | -1.940243781 | -0.000748943 | -1.1453061e-12 |
| F χ=0.100 | +171.208541072 | +171.208253234 | +0.000287838 | -7.8947826e-10 |
| H1 χ=0.000 | -12.832197117 | -12.831918316 | -0.000278801 | -1.6742163e-12 |

All three |ΔIm| are below 0.05 × 10⁻⁹. [F references S12 and R12](../core/equilibrium_stop_cell.md) · [H1 reference C-H801](weak_readout_evidence.tar.zst)

Equilibrium failures 0/28. Maximum accepted final update 9.1160e-13, a marginal pass at the 1e-12 stop.
F rows 24. Flagged targets (χ×1000) are 692, 700, 706, 712, 725, 750, 800, 812, 818, 825, 837. Missing targets (χ×1000) are 600, 650, 675, 687. The χ=0.692 overlap uses the χ=0.575 midpoint vector.
H1 rows 26. Flagged targets (χ×1000) are 650, 675, 692, 712, 800, 812, 825. Missing targets (χ×1000) are 818, 837. χ=0.825 passed marginally against the χ=0.819 midpoint (0.93872). Overlap against the preceding delivered row was 0.73262.
F χ=0.600 unresolved after retries (last candidate overlap 0.99855, equatorial nodes 1, leading ℓ=2).
F χ=0.650 unresolved after retries (last candidate overlap 0.94052, equatorial nodes 1, leading ℓ=2).
F χ=0.675 unresolved after retries (last candidate overlap 0.89094, equatorial nodes 1, leading ℓ=2).
F χ=0.687 unresolved after retries (last candidate overlap 0.84919, equatorial nodes 3, leading ℓ=2).
H1 χ=0.818 unresolved after retries (Müller status 5 after 30 iterations).
H1 χ=0.837 unresolved after retries (final overlap 0.86256 below 0.900).

Im in mHz uses the raw angular pole divided by 2πt₀, with t₀ = 1.2241e−4 s.

| χ target | F old | F new | H1 old | H1 new |
|---:|---:|---:|---:|---:|
| 0.000 | +0.056020 | -0.002524 | -0.025951 | -0.016684 |
| 0.025 | +0.025376 | -0.010416 | -0.035350 | -0.019229 |
| 0.050 | +0.008828 | -0.000939 | -0.031225 | -0.024688 |
| 0.100 | +0.276960 | +0.222602 | +0.018620 | +0.025814 |
| 0.150 | +1.203990 | +1.137667 | +0.164290 | +0.171244 |
| 0.200 | +3.711619 | +3.628865 | +0.553033 | +0.559159 |

| Job class | Jobs | Peak RSS (GiB) | Sum wall (s) | Sum CPU (s) |
|---|---:|---:|---:|---:|
| Sidecar refusal check | 1 | 0.016 | 0.103 | 0.015 |
| Build/link | 9 | 0.793 | 37.261 | 56.444 |
| Equilibrium shooting | 37 | 0.088 | 200.158 | 197.027 |
| F roots and controls | 41 | 2.551 | 2505.983 | 2485.466 |
| H1 sphere | 1 | 1.374 | 22.142 | 21.955 |
| H1 rotating roots | 39 | 2.703 | 3666.013 | 3641.158 |
| Fluid point census | 50 | 0.127 | 43.721 | 40.439 |
| Cached root overlap | 2 | 0.135 | 1.822 | 1.713 |

Elapsed 4211 s including build-lock wait. System swapout growth 0 pages. At most two concurrent single-thread measurement jobs. Build used −j 2.
Evidence `qnm_f_spin_mpa1_v2_evidence.tar.zst`, 100410 bytes, MD5 `a08d29812c7be3d4622d42709c431956`. [Table](qnm_f_spin_mpa1.tsv) · [Evidence](qnm_f_spin_mpa1_v2_evidence.tar.zst)
