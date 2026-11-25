# MPA1_SR spherical F-pole equilibrium split

_2026-11-25 · GRASS `acbae1348b537c09bac282f41211f218934fdf8d` · redistributed 401 receiver_

---

**No dominant region.** The projected shift is $(-11.480911388, +0.655614119)\times10^{-6}$ in (Re, Im) code units. The polished shift is $(-11.480950840, +0.655607285)\times10^{-6}$. The production decision stays open.

| Piece | Re $10^{-6}$ | Im $10^{-6}$ | Signed Im share |
|---|---:|---:|---:|
| Direct fluid | −17.139938508 | +2.477213701 | +377.8463% |
| Readout | +3.291265922 | −1.475454929 | −225.0493% |
| Wet bulk | +2.621119977 | −0.400967824 | −61.1591% |
| Product support | −0.514617459 | +0.514365405 | +78.4555% |
| Exterior | +0.261260303 | −0.459537696 | −70.0927% |
| Centre | −0.000001623 | −0.000004539 | −0.0006924% |
| Terminal | 0 | 0 | 0% |
| **Total** | **−11.480911388** | **+0.655614119** | **100%** |

Shares divide by the signed projected Im total. The registered rule requires a row-set share above 70% and all other absolute shares below 20%. The five metric row counts are 15,760 wet, 1,280 support, 14,880 exterior, 3 centre and 80 terminal. [Full-precision TSV](m0_equilibrium_locator.tsv)

## 🧪 Checks

| Check | Result |
|---|---|
| K0 GRASS | $\omega=2.4385955600132427-6.9349975165033904\times10^{-7}i$. Archived complex relative gap $1.53\times10^{-14}$. Rounded Im relative gap $1.02\times10^{-13}$. |
| K0 TOV | $\omega=2.4385840790624029-3.7892466305397361\times10^{-8}i$. Archived complex relative gap $3.04\times10^{-14}$. Rounded Im relative gap $2.19\times10^{-13}$. |
| K1 | Relative gap $2.6912\times10^{-10}$. Split action $(-5.752434038442,-1.914210678142)\times10^{-7}$, direct action $(-5.752434036820,-1.914210677970)\times10^{-7}$. |
| K2 | Projected minus polished $(+3.9452\times10^{-11},+6.8332\times10^{-12})$. Im relative gap $1.0423\times10^{-5}$, or 0.0010423%. |
| K3 | GRASS against itself gave $\lvert\delta\omega\rvert=0$. |

The two setups used the 1601 × 41 donor, central energy density $8.6622797046284025\times10^{14}$ g cm⁻³, eight rays, displacement (5,3), receiver jets and landed five-hat moments. Compact nodes, rays, helicity powers and row starts matched exactly. The partition takes the union of both donors’ support per ray. Each donor retains its own outgoing carrier in the unscaled equations and readout.

At the GRASS pole, the split uses $\Delta F x+\Delta C u_T+C_G A_G^{-1}(\Delta B x-\Delta A u_T)$, with $u_T=A_T^{-1}B_Tx$ and $\Delta=\mathrm{TOV}-\mathrm{GRASS}$. The centred real increment was $2.43859556\times10^{-5}$. The row-scaled metric reciprocal condition estimates were $1.6783334\times10^{-7}$ (GRASS) and $1.6783278\times10^{-7}$ (TOV). The GRASS pencil isolation was $8.55\times10^{11}$.

Initial K1 gap $9.8349\times10^{-9}$. The diagnostic measured a $6.04\times10^{-15}$ projected metric-field discrepancy and a $1.19\times10^{-17}$ difference between donors’ weak-integration discrepancies. One scratch correction used each native LU with a 128-bit unscaled residual. The independently assembled native actions received their own corrections. The row responses reused the GRASS LU. [Initial split](../../build-test/five_hat/audit/locator/pre-refinement/split.log) · [Diagnostic](../../build-test/five_hat/audit/locator/diagnose.log) · [Checked split](../../build-test/five_hat/audit/locator/split.log)

## 🛠️ Replay

```sh
cd build-test/five_hat/audit/locator
./watch_rss 2.0 600 bash ./build.sh > build.log 2>&1
bash ./run.sh 401 GRASS 2 > k0-grass.log 2>&1
bash ./run.sh 401 TOV 2 > k0-tov.log 2>&1
awk -f check-k0.awk ../next/cases/{GRASS,TOV}-401-2/root.log cases/{GRASS,TOV}-401-2/root.log > k0-check.log
./watch_rss 2.0 600 bash ./build-instrument.sh > build-instrument.log 2>&1
bash ./run-locator.sh > split.log 2>&1
```

Serial K0 GRASS 13.593 s / 1.225 GiB peak RSS, K0 TOV 13.358 s / 1.218 GiB, checked split 13.723 s / 1.609 GiB. Initial split 9.190 s, diagnostic 5.472 s, and individual builds 0.946–5.477 s. The jobs totalled 67.146 s wall. The watchdog recorded zero swapout growth in each job. Scratch compiler invocations ran serially under the suite lock.

Scratch routine ports are `sample_pencil` and `modal_probe` from archived `replay/residual_probe.f90:201–222,346–375`, and `quad_residual` from `qnm_rotating_dirac_stage2_evidence/closure/solve.f90:35–65` adapted to the current packed blocks. Searches used `rg -n 'solve_block_system|subtract_block_product|displacement_projection_column' src` and `rg -n -i 'iterative.refinement|quad_residual|real128' src tests records/qnm`, plus the archived refinement at `6b5de59:src/perturbation/perturbation_grid_mod.f90:481–490`.

**Not checked.** The TOV-pole evaluation and the global mass/radius scale control were skipped under the registered conditions. The origin of the equilibrium difference and its behaviour on other stars or receivers are outside this measurement.
