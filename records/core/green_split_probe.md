# Directional cumulative Green split probe

2026-11-21. Detached `fa74c4d`, MDIV 41, `s_pwr=1`. B1 failed for gama and omega. Keep the patch as scratch evidence. Reopen the equilibrium probe when a centre-regular rule clears 3.5 in all five routes and the archived replay clears 1% in every column.
[Last attempt with product integration](green_split_product.md).


## Kernel order

The synthetic grids use a common `SMAX=0.875`, with `s(i)=(i-1)SMAX/(SDIV-1)` ([grid](../../src/core/grid_mod.f90#L15), [spacing](../../tests/CI/para_panel.f90#L223)). This keeps the synthetic Bessel argument at or below 7. The nested ladder is 65/129/257/513. The two orders use the ratios of successive absolute maximum differences on common nodes. Write `t=s/(1-s)`, `J=dt/ds`. The source is `t² exp(-t²)` for rho monopole, gama, omega and Bessel monopole. The rho and Bessel `n=1` sources gain a factor `t²`.

| [M] Route, radial index | Native orders | Scratch orders | Scratch peak nodes |
|---|---:|---:|---|
| [M] ρ, 0 | 1.9995 / 2.0001 | 4.4131 / 4.2982 | 52 / 103 / 206 |
| [M] ρ, 1 | 1.9998 / 1.9999 | 3.9761 / 4.0193 | 54 / 107 / 213 |
| [M] gama, 1 | 1.9993 / 2.0001 | 3.1562 / 3.0784 | 2 / 2 / 2 |
| [M] omega, 1 | 1.9990 / 2.0000 | 2.3223 / 2.1685 | 2 / 2 / 2 |
| [M] Bessel, 0 | 1.9994 / 2.0001 | 3.9968 / 4.0190 | 52 / 103 / 205 |
| [M] Bessel, 1 | 1.9997 / 1.9999 | 3.8601 / 3.9546 | 54 / 107 / 213 |

Gaussian rho exact target `sqrt(pi) erf(t)/(4t) - exp(-t_max²)/2`, with the quotient equal to `1/2` at the centre.

| [M] SDIV | Native max absolute error | Scratch max absolute error |
|---|---:|---:|
| [M] 65 | 9.16528e-5 | 2.57063e-6 |
| [M] 129 | 2.29234e-5 | 1.21142e-7 |
| [M] 257 | 5.73037e-6 | 6.18545e-9 |
| [M] 513 | 1.43258e-6 | 3.52082e-10 |

[M] Gaussian exact-error orders native 1.9994 / 2.0001 / 2.0000, scratch 4.4073 / 4.2917 / 4.1349.

The native split sites are [rho 0](../../src/theory/spin_integration_mod.f90#L291), [rho higher](../../src/theory/spin_integration_mod.f90#L307), [gama and omega](../../src/theory/spin_integration_mod.f90#L323), and [Bessel](../../src/theory/spin_integration_mod.f90#L362). From [the radial factors](../../src/theory/spin_workspace_mod.f90#L69), the regular-source inner integrands lead with powers `t²`, `t^(4n+2)`, `t^(4n-1)`, `t^(4n)`, and `t^(4n+2)` respectively. All outer integrands are `O(t)` for smooth regular projected sources. The centre uses zero inner integral and the outer limit, with nonzero outer evaluation factors for rho/Bessel `n=0` and gama/omega `n=1`.

The cause is the inner kernel at node 2. The two shifted cells have quartic integration defects `19h⁵/30` and `-11h⁵/30`. At the first common off-centre node the coarse-minus-fine quartic defect is `5h⁵/8`. Gama's lowest inner integrand starts `s³+5s⁴` and its evaluation scales as `h⁻²`. Omega's starts `s⁴` and its evaluation scales as `h⁻³`. The expected `h³` and `h²` terms agree with the measured order and node. The regular suffix and outer closure cannot remove these terms. Changing only the first two cells cannot restore order at all fixed near-centre indices because each subsequent backward cubic cell adds a nonzero quartic defect. A second stencil attempt would leave the same obstruction.

The scratch test shifts the two outer end stencils left for cubic exactness. They have only three and two in-domain samples at or above the respective lower nodes. This is a provisional exception to directional support. The native weighted split is retained at the last evaluation node. The outermost sample never enters the prefix used at any earlier evaluation node.

## Archived SDIV 97 replay

One frozen source reconstruction per scheme from the archived uniform GR snapshots, with stored `ww` and `omg` multiplied by `r_e` as in the solver map. The rotating replay uses the production `SMAX=1-1e-9`. The GR scalar source is identically zero. The Bessel path was invoked with a dimensionless mass of `1e-7` and separately tested with nonzero synthetic sources.

Both `max|new-native|/max|native|` and `max(|new-native|/|native|)` are reported, with one-based radial peak nodes. For identically zero columns the reported difference is zero. Both measures fail the 1% replay bar.

| [M] Route | Mode | Column relative @ node | Pointwise relative @ node |
|---|---:|---:|---:|
| [M] gama | 1 | 0.000405606 @ 19 | 0.000542298 @ 27 |
| [M] gama | 2 | 0.00224185 @ 35 | 0.114828 @ 2 |
| [M] gama | 3 | 0.00778196 @ 45 | 13.2061 @ 2 |
| [M] gama | 4 | 0.0315016 @ 46 | 2025.42 @ 2 |
| [M] gama | 5 | 0.127088 @ 47 | 139281 @ 2 |
| [M] gama | 6 | 0.35332 @ 46 | 18072 @ 96 |
| [M] gama | 7 | 0.881761 @ 47 | 3.30797e+06 @ 96 |
| [M] gama | 8 | 0.982966 @ 46 | 5.77048e+07 @ 96 |
| [M] gama | 9 | 0.46711 @ 48 | 2.31494e+08 @ 96 |
| [M] gama | 10 | 0.942609 @ 47 | 7.9933e+10 @ 96 |
| [M] omega | 1 | 0.000527632 @ 2 | 0.000918421 @ 96 |
| [M] omega | 2 | 0.00347932 @ 45 | 0.288047 @ 2 |
| [M] omega | 3 | 0.0248905 @ 47 | 37.302 @ 2 |
| [M] omega | 4 | 0.133795 @ 48 | 4882.94 @ 96 |
| [M] omega | 5 | 0.576136 @ 48 | 10799 @ 2 |
| [M] omega | 6 | 0.673197 @ 47 | 69261.1 @ 96 |
| [M] omega | 7 | 0.641982 @ 46 | 4.39769e+06 @ 96 |
| [M] omega | 8 | 0.504187 @ 47 | 1.54358e+07 @ 96 |
| [M] omega | 9 | 0.588557 @ 47 | 2.27594e+07 @ 96 |
| [M] omega | 10 | 1.23827 @ 2 | 1.34347e+09 @ 2 |
| [M] rho | 1 | 0.00280634 @ 44 | 0.0163589 @ 2 |
| [M] rho | 2 | 0.0153293 @ 46 | 2.37585 @ 2 |
| [M] rho | 3 | 0.0754751 @ 48 | 65.1815 @ 96 |
| [M] rho | 4 | 0.400198 @ 48 | 2168.57 @ 96 |
| [M] rho | 5 | 0.668191 @ 47 | 215101 @ 96 |
| [M] rho | 6 | 0.919465 @ 46 | 910092 @ 96 |
| [M] rho | 7 | 0.39994 @ 48 | 738941 @ 96 |
| [M] rho | 8 | 0.758248 @ 47 | 2.92661e+07 @ 96 |
| [M] rho | 9 | 0.406002 @ 48 | 9.22614e+07 @ 96 |
| [M] rho | 10 | 1.01379 @ 2 | 2.49604e+10 @ 96 |
| [M] rho0 | 0 | 0.000167871 @ 2 | 0.000191559 @ 32 |
| [M] Bessel | 0–10 | 0 throughout | 0 throughout |

[M] 24/42 columns exceed 1% by the column norm and 28/42 pointwise. The largest column-norm change is omega `n=10`, 1.2383 at node 2. Gama peaks at 0.9830 at node 46 (`n=8`).

| [M] Route | Max `abs(kernel ratio × panel weight)` | Mode, panel, sample, evaluation node | Max shares of shifted centre panels 1 / 2 |
|---|---:|---|---:|
| [M] ρ, 0 | 8.24653e-3 | 0, 51, 52, 1 | 3.54876e-4 / 1.17596e-3 |
| [M] ρ, higher | 7.09770e6 | 10, 1, 4, 2 | 464.259 / 464.730 |
| [M] gama | 2.31609e6 | 10, 1, 4, 2 | 437.109 / 437.583 |
| [M] omega | 7.09770e6 | 10, 1, 4, 2 | 1769.73 / 1770.20 |
| [M] Bessel | 2.31609e6 | 10, 96, 94, 96 | 0 / 0 |

The reported ratio normalizes each sample by the same-side evaluation factor at its own node. The centre shares divide each shifted panel's absolute contribution by the absolute scratch output at the evaluation node. Shares above one indicate cancellation. The Bessel weight above operates on a zero snapshot source. Its maximum on the nonzero manufactured inputs was 0.0237633 at 65, mode 1, panel 1, sample 3, evaluation node 2.

[M] Maximum column-normalized final-node change was `8.58e-26` (rho `n=1`).

| [M] Spherical rho monopole `out(1)-out(2)` | Native | Scratch |
|---|---:|---:|
| [M] N1_K100 | 0 | +9.79348e-5 |
| [M] SLy_SRq | 0 | +1.49228e-4 |

## Reproduction and disposition

[Patch](green_split_probe.patch) · [TSV](green_split_probe.tsv) · [Wolfram check](../../wolfram/green_split_probe.wls). The scratch build and full logs are in `/tmp/grass-green-split.HTRtl38x`. To reproduce from this worktree, extract `scratch/green_split/reproduce_green.sh` via `git -C <scratch-export-of-fa74c4d> apply --include=scratch/green_split/reproduce_green.sh --unidiff-zero <absolute-patch>` and run it with this worktree and the audit root `/tmp/grass-radial-audit.VCDb3zxh`. It exports and patches scratch source only.

Reuse search `rg -n 'd01gaf|interp_stencil|barycentric_terms|barycentric_weights|integrate_at_gauss_nodes|replace_radial_weights|prefix|suffix' src /tmp/grass-radial-audit.VCDb3zxh/measure`.

- `compute_radial_interval_weights` calls the existing [unit-vector extractor](../../src/theory/spin_workspace_mod.f90#L142) on a four-node unit panel. It integrates each stencil cardinal by mapping it to that unit panel, using [barycentric weights](../../src/tool/spectral_hub_mod.f90#L175) and [barycentric terms](../../src/tool/toolkit_mod.f90#L189). Cubic exactness makes this the same cell functional as the [Gill–Miller interval terms](../../src/tool/nag_compat_mod.f90#L68). The audit's `replace_radial_weights` is the nearest composition, with degree eight and global accumulation. Its `interp_stencil` depends on nine samples.
- `cumulative_green_integrals` replaces the weighted sums in the three existing Green functions with directional cell sums. [The Gauss-node cumulative routine](../../src/tool/spectral_hub_mod.f90#L224) requires a callable source at off-grid abscissae and returns values at Gauss nodes. The probe takes values tabulated at the solver nodes.
- Scratch `initialize_grid`, `kernel_probe`, `replay_snapshot` and `write_column` reuse the audit's `equilibrium.f90` and `analyze.f90:181` setup and stream layout. The probe calls the actual Green routines. `record_green_stats` reduces their stencil weights and centre shares. C++ `Maximum::add`, `read_green_log`, `row` and `main` follow the audit's `summarize.cpp:21,50,55` log, order and TSV reducers on nested node samples. Build, link, lock and watchdog follow `measure/REPRODUCE.md` and its scripts.

Optional-output instrumentation of `d01gaf` changed legacy weights by one ulp even after restoring the original expressions on the default path. The same synthetic nodes reproduced the difference. The mapped cubic cardinal approach restored equality of every logged legacy weight. The native link script's empty Bash array and a symbolic identity's structural equality check were diagnosed and fixed. Originals and earlier logs are retained in the scratch root.

[M] `./reduce_green` accepted exact node nesting, all five weight vectors, finite columns and 42 replay columns. The Wolfram watchdog returned `GREEN_SPLIT_SYMBOLIC {True, True, True, True, True, True, True, True}`. `./green_new kernel 66` rejected the unexpected SDIV with exit 1. Peak RSS 477 MiB, zero additional host swapouts.

S2 and S3 were gated off by B1. No new equilibrium or reference data, test pins, or changes to dev. The two-method comparison may reopen with an approved centre-weighted formulation that controls both the low-mode local error and the high-mode replay.
