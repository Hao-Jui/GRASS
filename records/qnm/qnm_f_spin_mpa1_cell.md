# MPA1_SR F and H1 spin sequence with the cell Green rule

2026-11-26, GRASS `a6645971306a9274f3283fbe92e3709ab28123d2`. GR, uniform rotation, target baryon mass 2 M☉, SDIV 801, MDIV 41 Legendre, LMAX 10. Donor and receiver use the same radial nodes with eight QNM rays.
MPA1_SR.dat SHA-256 `5f850d4a4f1f1de0530798629e0f9259fb177919acf1c90bbab1408d91e54e92`.
Production shooting uses Mb_goal on the sphere and Mb_goal/chi_goal when rotating. K2 selects the 1.e-12 equilibrium stop. The sphere and χ=0.10 use the paired control results. Other rotating members use regenerated CELL neighbours.
F uses trials (5,3). H1 uses trials (10,0) on the sphere and (10,3) when rotating. Raw complex poles use the archived direct displacement driver and seeds. H2 and H3 would require separate root solves and are omitted.

K1 against R1 CELL 801 nested. Production sphere (ΔRe, ΔIm) = (-1.054948e-07, -8.062712e-08). With the strict stop at the same achieved central density the gaps fall to (+9.537260e-12, -3.306192e-13). The production stop is isolated as the cause of the miss. [Stop source](../../src/theory/rotation_solver_mod.f90#L51) · [Reference](green_rule_im.md)
K2 strict minus production Im = +8.062679e-08 at χ=0 and +8.957086e-11 at χ=0.10, in code units. The sphere exceeds the 3.0e−8 switch threshold.
K3 F (ΔRe, ΔIm), sequence minus R3 CELL 401 evaluator in code units. χ=0.05 (-7.338203e-08, -1.507449e-09) and χ=0.1 (-1.438546e-06, -1.562199e-09). [R3 values](green_rule_im.tsv)

Equilibrium failures 0/28. Maximum accepted final update 9.1160e-13.
F rows 28. No delivered rows are flagged. No targets are missing.
H1 rows 26. Flagged targets (χ×1000) are 650, 675, 692, 725, 800, 812, 818. Missing targets (χ×1000) are 825, 837.
H1 at χ=0.825 remained unresolved after the retries. The final Müller result was status 5 after 30 iterations.
H1 at χ=0.837 remained unresolved after the retries. The final Müller result was status 5 after 30 iterations.
At χ=0.837 the secant and midpoint overlaps were 0.69690 and 0.84517. Rejecting the midpoint left the same inputs as the primary, whose result was reused.
The F primary at χ=0.500 passed identity on the first seed.

Im values in mHz from the raw pole using ω/(2πt₀), t₀=1.2241e−4 s.

| χ target | F old | F CELL | H1 old | H1 CELL |
|---:|---:|---:|---:|---:|
| 0.000 | -0.817432 | +0.056020 | -0.731024 | -0.025951 |
| 0.025 | -0.907029 | +0.025376 | -0.711509 | -0.035350 |
| 0.050 | -0.971513 | +0.008828 | -0.684339 | -0.031225 |
| 0.100 | -0.694601 | +0.276960 | -0.626024 | +0.018620 |
| 0.150 | +0.273312 | +1.203990 | -0.463728 | +0.164290 |
| 0.200 | +2.878277 | +3.711619 | -0.043616 | +0.553033 |

| Job class | Jobs | Peak RSS (GiB) | Sum wall (s) | Sum CPU (s) |
|---|---:|---:|---:|---:|
| Build/link | 15 | 0.784 | 40.810 | 64.140 |
| Equilibrium shooting | 32 | 0.080 | 160.125 | 159.150 |
| F roots and controls | 30 | 2.238 | 930.391 | 929.980 |
| H1 sphere | 1 | 1.352 | 21.939 | 21.820 |
| H1 rotating roots | 32 | 2.672 | 2264.086 | 2264.540 |
| Fluid point census | 54 | 0.088 | 22.604 | 21.450 |
| Cached root overlap | 1 | 0.085 | 0.511 | 0.450 |

Elapsed monitoring window 2658 s. Swapout page growth 0. Jobs used one thread, with two concurrent sequence jobs and three concurrent K2 controls. The locked library build used −j 2.
The wrapper was interrupted after the χ=0.837 H1 primary solve. Its restart matched byte for byte and the completed log was reused to resume tracking.
Evidence `qnm_f_spin_mpa1_cell_evidence.tar.zst` (93453 bytes, MD5 `cbbc1a298dcae309d9ce279636688431`). Includes raw logs, input namelists, scripts, row-diagnostics.tsv and full-precision K1–K3 deltas. [Table](qnm_f_spin_mpa1.tsv) · [Evidence](qnm_f_spin_mpa1_cell_evidence.tar.zst)
Scratch Fortran adds zero functions. The archived shoot and direct-root bodies, parsers and retry code were reused.
One receiver grid was measured. Grid convergence, additional overtones and manuscript rendering remain unchecked.
