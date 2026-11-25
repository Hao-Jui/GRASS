# Remaining imaginary part of the MPA1_SR quasi-radial F pole

On the rebuilt GRASS sphere the 801-point F pole has Im ω = **+1.76250340×10⁻⁶ in displacement and +1.64566435×10⁻⁶ in IL**. The physical value is zero for the time convention exp(+iωt). At fixed donor, the surface rows carry **98.18% / 100.80% of the measured receiver change**. Replacing their coarse action by the restricted fine-field action changes Im by −2.44049108×10⁻⁶ / −2.34339013×10⁻⁶. The competing terms are the second radial derivative of the vacuum metric and the discrete net stress on the product-corrected rows.

The independently polished spherical endpoint is **−4.26608×10⁻⁸ / +2.76154×10⁻⁸**. The absolute unassigned shares are **2.42% / 1.68%**, below the two 5% bars. This closure is relative to the explicitly refined TOV surface and donor representation. The immediately preceding uniform reference leaves substantially larger signed gaps.

## Known poles and attribution

Detached GRASS `9c2f282ca5f6bf71c6628ffb3276889020939a06`, MPA1_SR, target baryon mass 2, measured 2.00000470383, central energy density 8.6622797046284×10¹⁴ g cm⁻³. The rebuilt 1601×41 donor, scalar sidecar and EOS match their SHA256 references. Both 801 receivers use eight rays. The displacement trials (5,3) give ω = 2.438592871435364 + 1.762503395955×10⁻⁶ i, zero radial nodes on all eight rays, relative difference from the landed pole 2.64×10⁻¹³. Scratch IL (8,2) gives 2.438512728717939 + 1.645664353843×10⁻⁶ i. Native reduced residuals are 3.37×10⁻¹⁵ and 5.37×10⁻¹⁵. [Known inputs and commands](qnm_m0_im_residual_evidence/REPLAY.md)

For the eliminated pencil S(ω) = F + C A⁻¹ B, use Sx = 0 and yᴴS = 0 with separately computed x and y. The signed prediction is −yᴴ δS x/(yᴴ S′ x), with the centred real frequency increment 10⁻⁵ max(1,|ω|). The nonsymmetric manufactured shift is (−1+2i)/3. On the archived test loads iμG at μ = 5×10⁻⁶ and 10⁻⁵, both complex predictions and all four polished shifts reproduce the original printed numbers. The largest Im prediction–polish difference is 1.60×10⁻¹². The left/right slope, contraction and independent calibration-polish code are identical across builds. [Displacement calibration](qnm_m0_im_residual_evidence/calibration-D.tsv) · [IL calibration](qnm_m0_im_residual_evidence/calibration-IL.tsv) · [Source comparison](qnm_m0_im_residual_evidence/calibration-body-check.txt)

A native discretisation change rebuilds and polishes the changed pencil. To localise a receiver defect, restrict the fine solution at the coarse pole, form the selected physical row load d, and add d xᴴ/(xᴴx) to the coarse source matrix. The fixed fine field and fixed rank-one extension specify the finite intervention during an independent polish. The exact first-order projection depends only on its action on x. Finite isolated shares depend on that extension and on the order of intervention.

## Signed spherical budget at 801

All pole tables below use **10⁻⁶ code units** unless labelled otherwise, with displacement first. The tabulated change is endpoint minus source. Its contribution to the starting sphere width is minus that change. A share divides this signed contribution by the corresponding native 801 width. The endpoint has its own sign. A centred dot indicates a prediction below 2% in both closures. The [TSV](qnm_m0_im_residual.tsv) gives both complex components, the two named discretisations, base frequency, source lines, status, signed share and evidence for every contrast.

| Ordered edge | D predicted / measured | D share | IL predicted / measured | IL share |
| --- | ---: | ---: | ---: | ---: |
| GRASS receiver 801 → 1601, donor 1601 fixed | −2.485612 / −2.485629 | +141.03% | −2.324754 / −2.324767 | +141.27% |
| GRASS → matched TOV at R1601, donor 1601 fixed | +0.653625 / +0.653621 | −37.08% | +0.663831 / +0.663811 | −40.34% |
| TOV donor representation 1601 → 3201 at R1601 | +0.173256 / +0.173254 | −9.83% | +0.181616 / +0.181617 | −11.04% |
| TOV radial derivative samples 3201 → 6401 at R1601 | +0.149720 / +0.149721 | −8.49% | +0.146961 / +0.146962 | −8.93% |
| Halve receiver spacing in surface band at fixed total 1601 | −0.296133 / −0.296132 | +16.80% | −0.285670 / −0.285671 | +17.36% |
| **Signed endpoint** | −0.042661 | −2.42% | +0.027615 | +1.68% |

The uniform TOV3201 / R1601 reference has Im +0.103750 / +0.166325. Finer TOV radial jets alone move it to +0.253471 / +0.313287. For the final receiver, 80 alternate nodes were removed from the exterior band s/sₘₐₓ = 0.70–0.80 and 80 inserted across 0.475–0.525, halving the surface spacing at fixed outer radius and total point count. Removing the exterior nodes alone predicts −6.71×10⁻¹⁴ / −2.83×10⁻¹³ code units. The cut is solved anew on each ray. It agrees exactly for exterior thinning and moves by at most 7.78×10⁻¹⁵ in compact coordinate for the refined receiver. The entire support of each source hat and its reconstruction neighbours lies on a uniform local lattice. The absolute closure bars are 0.088125 / 0.082283. The endpoint is a measured finite-grid residual. No continuum error bound follows from it. [Receiver cut coordinates](qnm_m0_im_residual_evidence/local-receiver-cuts.tsv) · [Local receiver intervention](qnm_m0_im_residual_evidence/local-receiver.patch)

The independent OscillationTub equilibrium holds central density fixed and gives M = 2.60336503954 km, areal R = 12.0176827403 km. Reordering the first three edges changes their individual shares. For example, changing the equilibrium at receiver 801 gives a negative correction in both closures, whereas changing it at receiver 1601 gives a positive correction. The following path reaches the same uniform TOV3201 / R1601 poles.

| Alternative order to uniform TOV3201 / R1601 | Displacement prediction / polish | IL prediction / polish |
| --- | ---: | ---: |
| GRASS → TOV at 801, donor 1601 | −0.968017 / −0.967997 | −0.862858 / −0.862852 |
| TOV donor 1601 → 3201 at 801 | +0.729146 / +0.729145 | +0.704989 / +0.704988 |
| Receiver 801 → 1601 at TOV donor 3201 | −1.419894 / −1.419901 | −1.321471 / −1.321475 |

The reordered path passes through TOV1601 / R1601, where both gaps are inside the bars (−0.069504 / −0.015292). The independently polished TOV3201 / R1601 endpoint was already available from the alternative order and exceeds both bars. The finer donor-jet comparison holds every original nodal potential bit for bit, differentiates the same mapped TOV profile on 6401 samples, and keeps the receiver fixed. Reusing the unchanged donor density first reproduces the native projection within 5×10⁻¹¹ in Im. These radial sampling changes exceed the weak-sum roundoff scale.

## Which receiver objects carry the change

| Fixed GRASS donor, 801 → 1601 | Displacement prediction / polish | IL prediction / polish |
| --- | ---: | ---: |
| Centre and first three neighbours | +0.018320 / · | +0.018323 / · |
| Remaining wet interior | −0.006237 / · | −0.006768 / · |
| Product-corrected surface rows | −2.440482 / −2.440491 | −2.343383 / −2.343390 |
| Exterior below the outer row | +0.042821 / +0.042821 | +0.042792 / +0.042792 |
| Sixth-difference outer row | −0.020968 / · | −0.020981 / · |
| Fine weak readout on restricted fine field | −0.079066 / −0.079066 | −0.014736 / −0.014736 |
| Whole native receiver | −2.485612 / −2.485629 | −2.324754 / −2.324767 |

The six contributions agree with the whole-receiver prediction to 4.84×10⁻¹⁵ / 6.50×10⁻¹⁶ code units. [Signed sum and reverse-order checks](qnm_m0_im_residual_evidence/signed-sum-checks.tsv) The direct 1601 poles on this GRASS donor have Im −0.723125 / −0.679103. Their change exceeds the native width, so treating the whole change as a direct estimate of the absolute spherical error gives the wrong sign at the endpoint.

Let P restrict the fine metric u to common nodes, J map metric values to their six jets, N denote the vacuum coefficient row, T the collocated net stress Bx−MJu, and Hₕ(T𝒇) the fine stress integrated and deconvolved on the coarse hats. The surface residual NₕJₕPu−Tₕ(Pu) splits into four loads, using the fine equation N𝒇J𝒇u = T𝒇(u).

1. Nₕ(JₕPu−PJ𝒇u), evaluated separately for all six jets.
2. Hₕ(T𝒇)−Tₕ(Pu), extra stress resolution at the original hat width and positions.
3. PT𝒇(u)−Hₕ(T𝒇), changing from those hats to the native fine collocated stress at common sites.
4. (Nₕ−PN𝒇)PJ𝒇u, including floating-point evaluation of the fine equation.

The second derivative in load 1 predicts −1486.06394 / −1523.45031. Load 3, read directly from fine and coarse source and matter columns, predicts +1483.63900 / +1521.02684. The first radial derivative gives +0.001795 / +0.001630. The other four jets give zero on the spherical comparison. The coefficient and fine-equation remainder is below 0.0000009 in magnitude. Load 2 predicts −0.017336 / +0.078462. These are subdivisions of the same surface correction.

| Surface comparison | Displacement prediction / polish | IL prediction / polish |
| --- | ---: | ---: |
| Second derivative first | −1486.064 / −1484.680 | −1523.450 / −1527.190 |
| Stress representation second | +1480.874 / +1482.255 | +1528.478 / +1524.767 |
| Stress representation first | +1483.639 / +1485.033 | +1521.027 / +1517.264 |
| Second derivative second | −1488.855 / −1487.458 | −1515.896 / −1519.687 |
| Joint change in either order | −2.424941 / −2.424949 | −2.423474 / −2.423482 |
| Whole surface | −2.440482 / −2.440491 | −2.343383 / −2.343390 |

Each second step uses the left/right slope at its own intermediate pole. The measured joint shift minus the sum of isolated shifts is −2.7781 / +7.5028. The seven-node derivative and coordinate transform are at `src/core/ope_eq_mod.f90:275` and `src/perturbation/perturbation_grid_mod.f90:799`. The vacuum row consumes Drr at `src/qnm/qnm_tensor_grid_mod.f90:507`. The opposing source and moment enter at `src/qnm/quasiradial/displacement_qnm_mod.f90:578,627` and `src/qnm/potential/potential_qnm_mod.f90:1022`. The nine-hat deconvolution and the zeroth and first metric moments are at `src/perturbation/perturbation_grid_mod.f90:471,625,639,640`.

On the original 801 rows, changing only the vacuum second derivative from seven nodes to nine, at fixed stress, **increases** Im by +0.186388 / +0.190260 (polished). Translating the integration hats half a coarse cell at fixed width, physical surface and fine stress gives +136.879 / +141.852. The actual defect is the mismatch between how a steeply varying metric is differentiated and how its net stress is represented over those same surface cells. Reducing the common receiver contribution requires their *combined* discrete action to approach that of the resolved surface row. Neither isolated large shift is an estimate of physical damping. [Same-grid stencil patch](qnm_m0_im_residual_evidence/surface-stencil.patch)

| Closure | R401 | R801 | R1601 | Difference order | Last slope of absolute Im vs h |
| --- | ---: | ---: | ---: | ---: | ---: |
| D | +11.509775 | +1.762503 | −0.723125 | +1.971 | +1.285 |
| IL | +10.119186 | +1.645664 | −0.679103 | +1.866 | +1.277 |

On this one GRASS donor the crossing of zero precludes interpreting the last absolute-width slope as an asymptotic order. The difference order is log₂ of the ratio of the two successive signed-change magnitudes. The net surface change alone predicts −9.126887 / −8.255687 at 401 → 801, then −2.440482 / −2.343383 at 801 → 1601. Their three-grid difference orders are 1.90 / 1.82. The older factor of about seven used a different donor and weak rule.

## Other terms and floating-point scale

- Replacing just the physical cut-cell integration on fixed coarse hats gives −0.059841 / +0.076774 (polished). Moving the six product abscissas by 0.03 panel widths at fixed cut, hats and polynomial moments predicts −0.003720 / +0.000002. Replacing the coarse zeroth moment's nodal metric jet gives 0 / +0.046417. For displacement the load vanishes before the polynomial root polish, whose observed change is 1.08×10⁻¹³ code units. The first-moment substitution predicts −0.000035 / +0.001604.
- Sampling the restricted fine metric with the fine nine-node interpolant at the same weak points predicts +0.011617 / +0.000859. The return-path radial jet contributes 0 / −0.003189. Native seven- versus nine-node weak interpolation and coarse/fine return sampling are distinct controls. See `src/tool/toolkit_mod.f90:232`, `src/qnm/quasiradial/displacement_qnm_mod.f90:1126` and `src/qnm/potential/potential_qnm_mod.f90:1083`.
- Doubling the native weak panel order gives +0.000402 / +0.000351. Splitting at every sixteenth eligible interior EOS knot gives +0.000822 / +0.000367. This measures that partition change only. With the same eight Gauss nodes per panel the ordinary fourth-power tail map and native weighted rule agree to about 6×10⁻¹² code units in both closures. The much larger four-point fourth-power-map shift disappears on resolving that alternative. See `src/perturbation/perturbation_grid_mod.f90:94,205`.
- Forming background radial jets after stride-two sampling in place of differentiating the 1601 donor first gives −2.392590 / −2.417777. This deliberately coarsens the derivative. The native receiver comparison holds donor jets fixed at shared sites. Repeating all 41 equilibrium columns from the equator gives zero. Eight → twelve points in the sine-kernel gama projection gives +0.000138 / +0.000138. See `src/perturbation/perturbation_grid_mod.f90:764` and `src/tool/toolkit_mod.f90:320`.
- Eight → ten perturbation rays gives −1.29×10⁻¹² / +1.57×10⁻¹² code units. An early independent displacement polish gave −7.59×10⁻¹³, below the 2% screening threshold. Projecting out the nonspherical helicity components in the restricted fine-field action gives −3.01×10⁻¹³ / −4.47×10⁻¹⁴. Changing the centre slope from seven points to six predicts +0.000114 in each closure. Changing the outer difference from sixth to fifth at the original endpoint predicts −0.002073 / −0.002074. Moving the boundary gives +0.002733 / +0.002735 with bitwise-identical shared jets. See `src/qnm/qnm_tensor_grid_mod.f90:464,477`.
- The angular-trial Schur contraction gives less than 6×10⁻²⁵ code units. In the archived displacement trials the Gram condition rises from 134.74 at (8,0) to 9.731×10⁸ at (8,3). The native (5,3) Gram condition is 3.012×10⁷. D radial enrichment 5 → 12 predicts +0.042548 and measures +0.072787. The nonlinear split at 8 measures +0.071817 then +0.000971. IL 8 → 12 measures +0.000948. The (8,0), (10,0), (12,0) D widths are +1.834320, +1.835444, +1.835291. See `src/perturbation/trial_functions_mod.f90:22` and `overtone/diagnosis/sphere_pointwise.tsv` in the existing spin archive.
- Reversing the weak sum changes the signed prediction by +1.08×10⁻¹⁶ / +4.02×10⁻¹⁵ code units. The residual Newton corrections to Im are +3.40×10⁻¹³ / −1.52×10⁻¹³. For a unit Frobenius-relative disturbance of the projected pencil the condition scales times machine epsilon are 5.73×10⁻¹⁴ / 5.93×10⁻¹⁴. The independently reproduced D baseline differs from the landed Im by 3.30×10⁻¹³. Together these measure a native double-precision Im floor of order 10⁻¹³–10⁻¹² code units for these poles.

## Constraint content

| Normalised observation at the base pole → after just the surface second-derivative intervention | Displacement | IL |
| --- | ---: | ---: |
| Lorenz residual | 6.7211×10⁻⁴ → 1.2342×10⁻³ | 6.8089×10⁻⁴ → 1.2571×10⁻³ |
| Areal mass/current, geometric derivative | 6.4892×10⁻⁵ → 8.4631×10⁻⁴ | 2.0842×10⁻⁴ → 8.5281×10⁻⁴ |
| Radial lapse, RMS over contributing terms | 6.3794×10⁻⁴ → 6.7533×10⁻⁴ | 1.7688×10⁻⁶ → 1.4959×10⁻⁴ |

The native Lorenz norm samples interior metric nodes at `src/qnm/qnm_tensor_grid_mod.f90:781,793`. The mass/current sign-reversal control is unity, the unit-mass normalisation error 1.11×10⁻¹⁶, and the pure-gauge control 2.45×10⁻¹¹. Actual constraint leakage is measured at both poles. A constraint norm supplies no separate signed pole shift. [Constraint observer and normalisation](qnm_m0_im_residual_evidence/replay/constraint_observer.f90)

## Rotation at χ = 0.10 and the six-member scatter

| χ = 0.10, 801 → 1601 | Displacement prediction / polish | IL prediction / polish |
| --- | ---: | ---: |
| Surface second derivative | −997.734791 / −997.121130 | −1014.312224 / −1015.969259 |
| Restricted fine minus native coarse net stress | +997.624364 / +998.240790 | +1014.218404 / +1012.551576 |
| Whole surface defect, same donor | −0.109053 / −0.109053 | −0.092508 / −0.092509 |
| Whole receiver, same donor | −0.059341 / −0.059343 | −0.097147 / −0.097145 |

The native χ = 0.10 widths are −0.555649 / −0.467318. Changing only the surface rows moves them to −0.664702 / −0.559827. The independently polished whole-receiver poles have Im −0.614992 / −0.564464. Thus the conditional change from the surface-only pole to the whole-receiver pole is +0.049710 / −0.004637. These differences close the signed receiver comparison in each closure. The physical rotating width is unknown, so the absolute numerical error at this spin remains undetermined.

The six rebuilt restarts and scalar sidecars match the archived hashes. F uses (5,3) at every spin and H1 uses (10,3). Values in the next table are **mHz**, 1 code unit = 1300.2 Hz. The whole-receiver column uses the fixed donor. The surface-only column uses an independently polished pole at every spin.

| χ target | F native | Surface Δ | F after surface | F fine receiver (prediction) | H1 native | Active panels | Mean cut fraction | Mean join, cells |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.000 | +2.2916 | −3.1731 | −0.8815 | −0.9402 | −1.0064 | 3176 | 1.000 | 395.899 |
| 0.025 | +1.4936 | −2.4790 | −0.9854 | −1.0007 | −0.9292 | 3176 | 0.946 | 395.843 |
| 0.050 | −0.4533 | −0.6465 | −1.0999 | −1.0170 | −0.7468 | 3176 | 0.783 | 395.675 |
| 0.100 | −0.7225 | −0.1418 | −0.8642 | −0.7996 | −0.6404 | 3169 | 0.631 | 395.003 |
| 0.150 | +0.2480 | −0.1443 | +0.1038 | +0.1606 | −0.4752 | 3160 | 0.540 | 393.878 |
| 0.200 | +2.7522 | −0.0618 | +2.6904 | +2.7247 | −0.0431 | 3148 | 0.504 | 392.295 |

The measured surface response accounts for **94.1% of the first sign-changing step**. Between χ = 0.025 and 0.05 the native F width falls by 1.94694 mHz. After changing only the surface rows it falls by 0.11447 mHz, with both poles now negative. Across χ = 0 through 0.10 the full range contracts from 3.01406 to 0.23561 mHz. For the second reversal, χ = 0.10 → 0.15, the native increase is +0.97047 mHz and the surface-replayed increase is +0.96801 mHz. Only 0.25% of that step follows the same surface correction. The whole-receiver predictions retain this second sign crossing as well.

Over all six spins the raw sample standard deviation is 1.4561 mHz before the surface change and 1.4680 mHz afterwards. Removing a fitted constant and χ² trend from each sequence gives residual standard deviations of 1.3771 and 0.4453 mHz. The covariance of the native residual with its measured surface contribution, divided by the native residual variance, is 0.713. This is an empirical trend-removal diagnostic. Assigning a physical damping law would require an independent rotating reference. [Six polished replays](qnm_m0_im_residual_evidence/six-spin-replay.tsv) · [Raw, detrended and first-difference statistics](qnm_m0_im_residual_evidence/six-spin-variation.tsv)

The isolated surface contribution (native minus surface-replayed Im) correlates with the eight-ray mean of cos(2π × cut fraction), r = +0.987 in levels, +0.913 in successive differences and +0.976 after removing χ². Its raw correlation with the independent donor map residual is −0.117, whereas that residual correlates +0.793 with the native poles. The controlled pole change attributes the first reversal to the surface rows. Its size tracks the cut-cell phase. The individual causal shares of tail join, cut fraction and donor error remain inseparable across these six covarying setups. The +0.96801 mHz surviving step, including any physical damping and common equilibrium error, remains unassigned. A paired tighter-donor comparison at χ = 0.10 and 0.15 at fixed receiver would measure the donor part of that step. [Correlations with the isolated surface contribution](qnm_m0_im_residual_evidence/six-spin-source-correlations.tsv)

| Quantity versus native F Im | Pearson (6) | Successive differences (5) | After linear removal of χ² (6) |
| --- | ---: | ---: | ---: |
| F_trial_j | constant | constant | constant |
| mean_cut_phase | +0.195 | +0.691 | +0.994 |
| mean_cos_cut_phase | +0.417 | +0.587 | +0.923 |
| total_weak_panels | −0.339 | −0.928 | −0.276 |
| mean_tail_join_in_cells | −0.326 | −0.949 | −0.815 |
| mean_join_phase | +0.412 | +0.439 | +0.891 |
| shoot_error | +0.034 | +0.090 | +0.228 |
| map_max_normalized | +0.793 | +0.909 | +0.870 |
| last_solver_dif | +0.682 | +0.811 | +0.818 |
| surface_delta_Hz | −0.460 | −0.863 | −0.979 |

The cut-cell index and active panel count change in integer steps. The physical tail join moves inward, and its fractional cell position wraps. On ray 5 the cut moves from cell 399 at fraction 0.744 to cell 398 at fraction 0.973 between χ = 0.05 and 0.10. The first F sign reversal occurs with the same total panel count, 3176, and unchanged trials. The donor map residual is one application of the existing equilibrium residual to the frozen donor, normalised by the maximum packed field magnitude. The shooting error and last relaxation change are distinct measurements. See `src/theory/rotation_solver_mod.f90:249` and `src/perturbation/perturbation_grid_mod.f90:94,312`. [All 48 ray geometries](qnm_m0_im_residual_evidence/six-spin-rays.tsv) · [Setup and donor diagnostics](qnm_m0_im_residual_evidence/six-spin-setup.tsv) · [Correlations including ranks and individual rays](qnm_m0_im_residual_evidence/six-spin-correlations.tsv)

## Reproduction and scope

Scratch patches, source, checksums and compressed plain-text case logs are in the [evidence directory](qnm_m0_im_residual_evidence/REPLAY.md). The TSV uses `archive::member` for compressed evidence. The pre-run estimates and `/usr/bin/time -l` outputs are in those logs. The largest receiver has 1601 nodes. Sampling a 1-D TOV donor at 3201 or 6401 points changes no receiver size. All reported damping values come from complex poles.

Reuse search: `rg -n 'surface_moment_rows|qnm_node_block|helicity_field_jets|barycentric_diff_matrices|prepare_radial_stencil|smallest_qnm_eigenvalue|classify_qnm_root' src build-test/im_residual/archive`. The old `modal_probe`, `sample_pencil`, `prepare_mesh_sample`, `collect_hat_load`, `finish_mesh_sample`, `apply_tov_profile` and charge observer supply the operators and solves. Added scratch measurements are `export_surface_jets`, `export_collocated_stress`, `sample_weak_metric_delta`, the six-jet contraction, and the rotating geometry/frozen-donor readout. The local receiver uses `select_receiver_nodes` and `receiver_local_weights` with the existing barycentric matrix and weights. The independent donor sampling uses `sample_potentials`, factored from the archived TOV mapping. No production functions were added. [Scratch bodies and source lines](qnm_m0_im_residual_evidence/reuse.tsv)

Symbolic checks prepared for the dispatcher: `wolfram/im_residual_1.wl` (nested residual), `_2.wl` (normalised hats on cut subcells), `_3.wl` (complex frozen load and path order), `_4.wl` (radial chain rule and nonuniform stencil moments). Each exits on PASS/FAIL. The command is `bash wolfram/run_im_residual.sh`. Dispatcher results are pending.

[M] **Dispatcher 2026-11-25.** The four symbolic checks ran under the RSS watchdog: PASS, exit 0 each (`wolfram/egal_m0_im_residual.wl <1..4>`). Evidence directory is `qnm_m0_im_residual_evidence.tar.zst` (108 entries).
