# What sets the spherical F-pole width

_2026-11-26 · GRASS `4737dc9f` · MPA1_SR at \(e_c=8.6622797046284025\times10^{14}\) g cm⁻³ · scratch prototype_

**Mixed.** At 801 nodes the width responds strongly to surface resolution, element degree and
the finite outer condition. The surface test passes its local-refinement discriminator.
The degree test passes the factor test at 801. Its two measured convergence orders are
3.91 and 2.83 versus 3.78 and 5.10 for quadratics. The outer-radius test exceeds 20%.
The quadratic ladder falls below one unit of Im × 10⁹ at 1601 and changes sign at 3201.
These measurements leave the source of the finest-grid remainder open.

All poles use mapped TOV and trial order 8. Im column entries are multiplied by 10⁹ unless
otherwise stated. [Measurements including Re, reduced residual and B1 for every mesh](l0_discriminators.tsv)

| K0 and surface pin | Re ω | Im × 10⁹ |
|---|---:|---:|
| Unchanged archived replay, 801 | 2.438511940925907 | −17.14749085 |
| Extended build, unpinned | 2.438511940926425 | −17.14810626 |
| Same extended build, pinned | 2.438511940926138 | −17.14768250 |

The \(+5\times10^{-10}\) pin moved Re by −2.87e−13 and Im × 10⁹ by +0.000424 in the
same build. The unpinned builds differ by 0.000615 in Im × 10⁹, so the sign is unresolved
at that precision. Pinning moves only the middle native node to \(s=0.5\).

| R1 nodes | 401 | 801 | 1601 | 3201 |
|---|---:|---:|---:|---:|
| Quadratic Im | −235.15234 | −17.14768 | −0.49954 | +0.73248 |
| Order of absolute width from previous size | | 3.778 | 5.101 | −0.552 |

| R2 nodes | Linear Im | Quadratic Im | Cubic Im | Quartic Im |
|---|---:|---:|---:|---:|
| 401 | | −235.15234 | −74.52136 | |
| 801 | −3658.81496 | −17.14768 | −4.94737 | +0.75327 |
| 1601 | | −0.49954 | +0.69394 | |

At 801, successive degree increases reduce the absolute width by 213.4×, 3.47× and
6.57×. The shared mapped Lagrange body handles quartic elements. One short element per
half of each cubic mesh is near \(s=0.25\) or \(0.75\).

| R3 split | Surface s ≈ 0.49–0.51 | Interior s ≈ 0.24–0.26 | Exterior s ≈ 0.74–0.76 |
|---|---:|---:|---:|
| 2 (8 added elements) | −1.01321 | −17.15064 | −17.14307 |
| 4 (24 added elements) | +0.50374 | −17.14720 | −17.14203 |

Surface-only refinement reduces the width by 16.9× and 34.0×. Each control changes
Im by at most 0.0330% of the shared 801 baseline.

| R4 endpoint \(s\) | Kept nodes | \(r/r_\star\), isotropic | \(R/R_\star\), areal | \(r/(2\pi/\mathrm{Re}\,\omega)\) | Im × 10⁹ |
|---|---:|---:|---:|---:|---:|
| 0.999999999 | 801 | 1.0000e9 | 7.6810e8 | 9.7624e7 | −17.14768 |
| 0.94999999905 | 761 | 19.0000 | 14.8113 | 1.85469 | +582888.56627 |
| 0.98999999901 | 793 | 99.0000 | 76.2585 | 9.66482 | −21869.25656 |

Truncation preserves all retained elements. On the 801-node mesh, volume-weighted
\(r_\star\|C_{t,r}\|/\|h\|\) is (6.33e−6, 4.25e−5) in the core, (5.56e−5, 3.25e−5)
near the surface and (5.51e−8, 5.03e−8) in the exterior. Peak sampled \(C_t,C_r\) occur
at \(s=0.49502,0.08949\). Endpoint \(\lvert C_{t,r}\rvert/\|\nabla h\|\) is (4.53e−8, 5.74e−8),
(5.95e−4, 6.06e−4) and (3.22e−5, 3.67e−5) in table order. Imaginary boundary work per
fluid Gram norm is +5.60e−8, −1.91e−3 and +7.14e−5 in the same order.

The full determinant and metric block count (1, 0) zeros inside \(\lvert\omega-\omega_F\rvert<0.5\)
at 401, 801 and 1601, and (4, 3) at 3201. The three extra full zeros at 3201 are
\(2.24980010+0.44228171i\), \(2.39240887+0.45674571i\), \(2.53933162+0.47115042i\)
(Im in code units). Local contours each counted one at 32 and 64 samples. They are
0.459–0.482 from F and 0.000396–0.000622 from matching metric zeros. No approach to
F was resolved. Approximate Schur vectors have constraint ratios 0.18–0.23 and
metric rcond 1.37–1.55e−15. This supports a constraint-sector identification.

R5 at 801 gives \(\lvert\mathrm{Im}\rvert\times10^9\) of **0.05682** (\(q=1\), \(K=218.1527353\)
km²) and **0.0004121** (\(q=2\), \(K=1.5\) km). Both reuse the same analytic EOS and
TOV integrator at the baseline central energy density. Element, point and quadrature
order are held fixed, with fitted weights using the EOS exponent. Compactness differs.

Report-only H1 at 801 and 1601 gives (Re, Im × 10⁹) of (5.63083648949, −7.78502) and
(5.63083711489, −5.48253). Across the F/H1 rows the maximum reduced residual is 1.91e−14.
B1 maxima are 1.95e−17 (volume), zero (transfer) and 2.02e−14 (Schur identity).
Peak numerical-job RSS was 174 MiB with zero swapouts. Rotating stars and production
changes were outside the measurement scope.

[Replay, prototype diff, routine reuse and logs](l0_discriminators_evidence.tar.zst) · MD5 `b3a9bf994a12909306742cc3b5637b3f`
