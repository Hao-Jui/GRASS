# Surface attribution of the production m = 0 pole width

2026-11-27 · base `8779f8d4` · **WEAK-EULER**. For spherical MPA1_SR F, the weak Euler readout of the radial derivative of the $tt$ field contributes +11.989185 of the +14.653204 first-order change in Im. Replacing that readout alone moves the native pole by +11.988969. The leading fractional power fits the field but misses the spatial pattern of that load around the EOS join.

## L0 · Native poles

All widths and Im shifts below are in $10^{-9}$ code units. The continuum Im is zero. Both receivers use the same `GREEN_CELL` 801 equilibrium, evaluator fill, eight rays, central density $8.6622797046284025\times 10^{14}$ g cm⁻³, `MDIV=41` and strict $10^{-12}$ stop. The achieved stop is $5.21657\times 10^{-13}$.

| Mode (trial set) | Receiver | Re | Im | Reduced residual | Nodes on each ray |
| --- | ---: | ---: | ---: | ---: | ---: |
| F (8,3) | 801×8 | 2.4385118946122462 | −16.622067 | $8.73\times 10^{-16}$ | 0 |
| F (8,3) | 1601×8 | 2.4385117955515105 | −1.969726 | $8.43\times 10^{-16}$ | 0 |
| H1 (10,0) | 801×8 | 5.6306748693009263 | −15.517262 | $9.35\times 10^{-16}$ | 1 |
| H1 (10,0) | 1601×8 | 5.6306745878731199 | −1.693401 | $2.81\times 10^{-15}$ | 1 |

The untouched F 801 pencil reproduces the registered pole. The 1601 F width is 8.439× smaller, clearing the 5× reference bar. The only scratch setup change for this pole is the receiver grid. The fine Green supply still uses the saved 801 equilibrium. [Exact supply](exact_supply_landing_evidence.tar.zst) · [Grid setup](../../src/perturbation/perturbation_grid_mod.f90#L591).

## L1 and L5 · Signed row budgets

At the coarse pole frequency and trial vector, solve for the fine metric and restrict it to the common nodes. Contract the Schur change using independently computed coarse left/right vectors and the centred frequency slope, $-y^{H}\delta Sx/(y^{H}S'x)$. The physical-row projection uses the adjoint of the coarse metric solve. The weak term holds the restricted metric fixed and changes the weak readout. Shares divide each signed Im contribution by the sum. [Archived complex projection](qnm_m0_im_residual.md#L11) · [Current pencil port](im_attribution_cell.md).

| Row class | F Im shift | F share | H1 Im shift | H1 share |
| --- | ---: | ---: | ---: | ---: |
| Centre and first neighbours | −0.000000044 | −0.0000003% | +0.000000224 | +0.0000016% |
| Wet interior outside surface rows | −6.695945 | −45.696% | +3.363306 | +24.329% |
| Surface metric rows | +9.668951 | +65.985% | +11.543089 | +83.500% |
| Exterior below outer row | −0.347583 | −2.372% | +0.036594 | +0.265% |
| Outer row | −0.004865 | −0.033% | +0.000748 | +0.005% |
| Weak Euler | +12.032646 | +82.116% | −1.119632 | −8.099% |
| First-order whole | +14.653204 | 100% | +13.824106 | 100% |
| Native polished change | +14.652341 | | +13.823861 | |

F complex class closure is $5.21\times 10^{-20}$ code units. The independently evaluated native Schur change agrees within $2.22\times 10^{-18}$, with a 0.00588% Im gap to the polished change. Both field and distance partitions close against the physical rows within $3\times 10^{-21}$. The TSV lists `tt,tz,zz,C0,t+,t-,z+,z-,++,--` by class and coarse-cell offsets −8 through +8, with an aggregate for the remaining metric rows. The weak rows are global trial tests.

H1 complex class closure is $1.09\times 10^{-19}$, with a 0.00177% Im gap to polish. The surface metric rows dominate H1 (83.50%), where F also has a +65.99% contribution. F's leading weak Euler class contributes −8.10% to H1. [Field conventions](../../src/qnm/qnm_tensor_grid_mod.f90#L19) · [TSV](production_limiter.tsv).

## L2 · Loads inside the leading class

| Weak Euler load | F Im shift |
| --- | ---: |
| Static fluid | −0.200388114 |
| Gram | +0.000035567 |
| Metric value return | +0.243810430 |
| Metric radial-derivative return | +11.989185457 |
| Sum | +12.032643340 |

The radial-derivative contribution is entirely $tt$ and uses the derivative of the native interpolation at weak quadrature points. The first monopole test gives +13.027205 and carries 86.15% of the absolute trial-row contributions. The second gives −1.566471. Holding the fine quadrature and all readout weights fixed gives +11.993164 for the derivative interpolation difference alone. The complex weak sum closes against L1 to $3.82\times 10^{-15}$ code units. [Weak projection](../../src/qnm/quasiradial/displacement_qnm_mod.f90#L704) · [Lapse return assembly](../../src/qnm/quasiradial/displacement_qnm_mod.f90#L828) · [Trial order](../../src/perturbation/trial_functions_mod.f90#L149).

The surface metric rows provide the four-load comparison. Hats on the resolved stress use the fine fitted quadrature and metric. Each reported load is a signed adjoint projection.

| Surface metric load | F Im shift |
| --- | ---: |
| Perturbed metric jets, coarse minus restricted fine | −1,337,355.417433 |
| Stress resolution with coarse hats held fixed | −0.348426 |
| Resolved nodal stress minus coarse hats | +9,936,043.163778 |
| Fine native stress minus resolved nodal stress | −8,599,545.337229 |
| Coefficient/background row | +867.608242 |
| Fine row remainder | −0.000050 |
| Sum | +9.668883 |

The two resolved stress representation terms are the old third load and sum to +1,336,497.826550. The native coarse collocated stress and its explicit nodal subtraction each have magnitude 380,348,721.941473 in Im and cancel exactly in this split. The largest perturbed-jet channel is $C_0$'s $rr$ jet (−554,652.927230), followed by the $rr$ jets of $tt$ and $zz$. The reconstructed native stress matches to $5.68\times 10^{-14}$ in each receiver, and the split closes against L1 to $7.21\times 10^{-14}$ code units. [Native hats and subtraction](../../src/perturbation/perturbation_grid_mod.f90#L452) · [Four loads](qnm_m0_im_residual.md#L54).

The background term is small relative to the gross stencil and stress loads. Its +867.608242 is large relative to the net surface change. Background values agree at the common rows to machine precision (zero in the sampled rows), while the receiver-differenced $\rho_{rr}$ gap reaches $2.1700\times 10^{-2}$. [Background jets](../../src/perturbation/perturbation_grid_mod.f90#L591).

## L3 · Leading surface powers

On each ray fit a smooth cubic plus $A z_+^p$ to the carrier-removed fine metric, with $z=(s_*-s)/\Delta s_{801}$, over the symmetric tail-width window. Use $p=q+1$ in $tt$ and $(zz+4C_0)/3$, and $p=q+2$ in momentum and spatial anisotropy. The join is 4.101277 coarse cells wet. At the first ray the $q+1$ amplitudes are $(-1.33111-1.45212i)\times 10^{-4}$ for $tt$ and $(-4.04058-4.45736i)\times 10^{-4}$ for the trace average. RMS residual relative to the fractional term is 0.273–0.369% for the first sector and 0.136–0.140% for the second. Exponents and all component amplitudes are in the captured fit logs and TSV.

Apply the production first and second derivative matrices to the fitted power, use a cubic Taylor continuation at the inward join, and take derivatives of that same profile for the analytic defect. Evaluate the five hats on its second derivative with the native exact power moments, splitting at the join and surface. The continuation gives a linear second derivative, integrated by the endpoint product of two linear functions. The weak check applies each receiver's native interpolant derivative to the $tt$ model on the same fine fitted points, with the original weak weights and left vector. [Radial jets](../../src/perturbation/perturbation_grid_mod.f90#L660) · [Exact moments](../../src/tool/toolkit_mod.f90#L899) · [Weak interpolant](../../src/tool/toolkit_mod.f90#L382).

| Dominant weak channel support | Fixed-quadrature measured Im | Power model Im |
| --- | ---: | ---: |
| First global test row | +13.032201 | +16.866781 |
| Cell −5 | +21.426395 | −0.197195 |
| Cell −4 | −41.916807 | +0.709204 |
| Cell −3 | +29.421343 | −1.479602 |
| Cell −1 | +21.342292 | +26.786244 |
| Total | +11.993164 | +15.924741 |

The model marginally meets 30% on the first global trial row (29.42% error, 86.15% coverage). The listed four spatial bins carry 86.19% of the absolute spatial load. Only −1 meets 30%. The largest contributions alternate across the EOS join, within the nine-node weak interpolant's reach. The whole is 32.8% high. The fitted power accounts for the secondary **metric** stencil's signs and sizes to within 4.7% at offsets 0, +1 and −1 (85.37% of its absolute perturbed-jet load). Its hat defect misses the resolved stress representation change at offset 0 by 464.5%. The TSV gives the projected first and second derivative defects separately at every surface metric row.

## L4 · One intervention

Install only the restricted fine $tt$ derivative action on the coarse weak test rows at fixed trial vector, then repolish. Predicted and measured Im shifts are +11.989185457 and +11.988969122 (0.001804% gap). Remaining Im is **−4.633097917**. The measured shift falsifies a metric-row-only attribution of the leading signed F contribution. [Captured command and output](production_limiter_evidence.tar.zst).

## Evidence and scope

The lane reused the archived complex adjoint, single-load polish, strict equilibrium harness and native weights. It used the older mechanism's lapse readout and checked the exact Green inputs against the current code. The only new numerical body is `fit_fractional_terms`, using the DGELS route from `src/tool/cheb_mod.f90:48` for a cubic plus a wet fractional power. Searches and all ports with nearest bodies are in `reuse.tsv` inside the bundle. The initial class-total logger reused an accumulator, and the coarse hat logger queried a fine-only point array. Both were corrected in scratch. The coarse hat binary's SHA-256 matched before and after the logging fix. Every measured job used one thread, zero swapouts and at most 4,098,392,064 bytes peak RSS. The watchdog used `vm_stat` after the sandbox denied `sysctl vm.swapusage`.

Wolfram checks **NOT RUN** this lane. The existing stencil/hat identity is reused. Fresh full replay, grids beyond 1601 and other modes or stellar models were unverified. [Archived identity](../../wolfram/surface_basis/stencil_pair.wls) · [TSV](production_limiter.tsv) · [Evidence](production_limiter_evidence.tar.zst) · [MD5](production_limiter_evidence.md5).
