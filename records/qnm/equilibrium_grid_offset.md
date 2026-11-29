# Equilibrium-grid contribution to the low-spin F pole

_2026-11-29 · MPA1_SR uniform GR. Pole Im and TT widths are in \(10^{-9}\) code units._

[M] Native displacement pencil from `639defd`. GREEN_CELL equilibrium, fixed central density and axis ratio per spin, 41 equilibrium angles, radius stop \(10^{-12}\), eight QNM rays and trials (8,3). QNM stays at 801 radial nodes for the equilibrium comparison.

[P] Before the runs, (a) the 401→801 steps at χ=.025 and .05 were expected within 0.05 of −1.53 and of the sphere and χ=.10 steps, (b) the 801→1601 steps were expected to agree with the sphere within the pole certificates, and (c) the bilinear TT change was expected below 0.001.

| [M] χ | Im, eq 401 | Im, eq 801 | Im, eq 1601 | 401→801 | 801→1601 | Observed \(p\) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | −0.649966 | −2.175246 | −2.277344 | −1.525280 | −0.102099 | 3.9010 |
| .025 | −6.339014 | −7.849991 | −7.951781 | −1.510978 | −0.101789 | 3.8918 |
| .05 | +0.873090 | −0.618787 | −0.719289 | −1.491877 | −0.100502 | 3.8918 |
| .10 | +172.647012 | +171.119218 | +171.017286 | −1.527794 | −0.101932 | 3.9058 |

[M] Sphere 401 and 801 reuse `801_to_1601_donor401_coarse` and `receiver801_donor801`. Sphere 401 TT has an identical native record in the TT diagnostic. Sphere 801 has pole and certificate only. χ=.10 donor 401 and 801 reuse `anchor` and `r2-801`. [Three exchanges](im_fourterm_design.md#step-0-what-the-grid-exchanges-measure) · [TT diagnostic](tt_width_diagnostic.md) · [Pole vs TT](pole_vs_tt_width.md)

[M] All four QNM-801 runs on the 1601 equilibrium hit a rounded zero-width EOS panel at Green cell 775. The trace measured a one-ULP wet clip of \(5.5511\times10^{-17}\) with zero enthalpy span at `eos_product_quadrature_mod.f90:518` on `639defd`. The four retries use only the approved `c8e9de0` EOS change. The control `025-401` preserved its printed native certificate and Re = 2.4380583477321687, Im = −6.339014 and TT = 0.696784. [EOS fix](../core/knot_zero_width_panel.md)

[C] (a) meets the 0.05 tolerance. The low-spin steps differ from the sphere by +0.014302 and +0.033403, above the summed final solver-step scales 0.004626 and 0.003719. The χ=.10 difference is −0.002514 against 0.005239. The first step is approximately shared at the stated tolerance and spin-dependent at the solver-step scale.

[C] (b) meets the comparison scale. Fine-step gaps from the sphere at χ=.025/.05/.10 are +0.000309/+0.001597/+0.000167 against summed scales 0.004579/0.003152/0.003297. The scale uses \(|\omega|\) times the final relative Müller step per pole.

[M] (c) passes wherever both readouts exist. The largest bilinear TT differences over available donor pairs are \(4.33\times10^{-17}\), 0.00000174, 0.00001369 and 0.00019882 at χ=0/.025/.05/.10.

[C] With \(h\propto(n_s-1)^{-1}\) and signed steps \(\Delta_1,\Delta_2\), the table uses \(p=\log_2(\Delta_1/\Delta_2)\). The three-level fit \(I_\infty=I_{1601}+\Delta_2/(2^p-1)\) gives −7.959133 and −0.726549 at χ=.025 and .05, at fixed QNM 801. A fine-pair fit forced to \(p=2\) gives −7.985710 and −0.752790.

[C] Against TT [0.654, 0.698] and [10.48, 11.18], the signed pole deficits after extrapolation are [−8.657133, −8.613133] and [−11.906549, −11.206549]. The directly measured finest-donor deficits are [−8.649781, −8.605781] and [−11.899289, −11.199289]. The coarse equilibrium masks 1.620120 and 1.599638 of the fitted deficits, about 19% and 13–14%. The design must address the residual native error at fixed QNM as well as the equilibrium contribution. [TT reference](pole_vs_tt_width.md)

[C] Matching radial grids misses 10% at χ=.05 (801/801 gives −0.618787 with ≥105.5% error) and χ=.025 (801/801 gives −7.849991 and 1601/1601 gives −2.364522 with ≥1224.6% and ≥438.8% errors).

[M] Nine fresh nodeless poles plus the patch control. Maximum fresh reduced residual \(9.35\times10^{-16}\), peak 3.817 GiB and zero swapouts. Re, Im, certificates, bilinear TT and resource measurements are in the TSV. Zero new Fortran procedures. The evidence maps the reused bodies and contains the exact inputs, trace, anchor comparison and replay.

[TSV](equilibrium_grid_offset.tsv) · [Evidence and replay](equilibrium_grid_offset_evidence.tar.zst) · [MD5](equilibrium_grid_offset_evidence.md5)
