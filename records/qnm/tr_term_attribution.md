# Time–radial work from Green point supply

The SDIV 801 pole moves by **−120.730465**. The surface product supply contributes **−84.315399**, almost entirely from `rho_r`. Switching that derivative only in the last eight cells generates **−86.924630** of the **−94.737535** change in interior \(tr\) work at fixed N displacement and frequency. The metric solve carries the surface stress change inward. An isolated move to Green point supply fails this F-mode check. The surface density-response moments and the receiving metric rows need to preserve the same \(tr\) cancellation in the reconstructed interior field.

Sphere, MPA1_SR, cell equilibrium, F displacement (8,3), 801 × 8, consistent lapse form at `18bfd663`. N is nodal throughout. G uses exact Green evaluation at fitted and product points and at the cut, with nodal finite-difference metric rows. Work and Im are in \(10^{-9}\) code units. [TSV](tr_term_attribution.tsv) · [Evidence](tr_term_attribution_evidence.tar.zst) · [Checksum](tr_term_attribution_evidence.md5)

## Reproduction and site split

| State | Re | Im | \(tr\) with compression (interior / last \(8h\)) | \(rr\) | Gauge test | Areal lapse |
|---|---:|---:|---:|---:|---:|---:|
| N | 2.4385115728417954 | +43.357895 | +22.550234 (+25.479357 / −2.929123) | −1.493930 | +5.678150 | +16.578889 |
| G | 2.4385119512833655 | −77.372571 | −79.345433 (−69.258177 / −10.087256) | +16.012308 | −13.778864 | −0.263788 |

The archived left/right contraction is \(-y^\dagger(S_{\mathrm{target}}-S_N)x/(y^\dagger S'_N x)\), using N's polished pole and a centred \(10^{-4}\) frequency step. The nodal switch gives zero and the joint switch matches direct gb4 to the printed digits. The first-order minus polished Im change is +0.000576 (0.00048%). The 801 site subtotal differs from the joint by \(2.22\times10^{-14}\) in Im and \(7.59\times10^{-15}\) in Re in code units. Explicit interactions close both site splits. The 801 comparison required zero extra polishes.

| Site or interaction | 801 \(\Delta\mathrm{Im}\) | 802 \(\Delta\mathrm{Im}\), report only |
|---|---:|---:|
| Fitted metric values and jets | −39.434202 | −49.409274 |
| Fitted log-enthalpy / EOS with wet-panel guard | +3.019730 | +1.844694 |
| Fitted joint | −36.414473 | −47.564587 |
| Product metric values and jets, native \(u^t\) | −84.315399 | −104.798272 |
| Product first-integral pressure ratio | 0 | 0 |
| Surface cut \(s_*\) | +0.000003158 | +47.509026 |
| EOS tail join | +0.000000005 | +0.000005978 |
| Cut and join joint | +0.000003541 | +47.509033 |
| Joint minus fitted, product and cut/join subtotal | −0.000022207 | +0.057970 |
| All joint | −120.729890 | −104.795857 |

At 801 the cut moves \(-6.66\times10^{-16}\) in \(s\), with maximum product-weight change \(4.18\times10^{-12}\) and equal point counts. The pencil uses the endpoint through the cut and the fitted and product rules it sets. At 802 the cut moves from 0.5000000024291 to 0.4999999999999. On the old cut the new fitted H made a Gaussian point dry. The scratch guard uses the selected H and merges one terminal panel for the H-only switch (1592 → 1588 points per ray). The joint switch has 1592. The 802 reference is the archived N pole +52.323239. [Fitted rule](../../src/perturbation/perturbation_grid_mod.f90#L68) · [Setup](../../src/qnm/quasiradial/displacement_qnm_mod.f90#L251) · [Local-map guard](../../src/neutral/axisymmetric/axisymmetric_fluid_rows_mod.f90#L195)

## Product channel and radius

The 24 value and jet channels are switched individually with \(u^t\) frozen. `rho_r` moves Im **−84.330289**. The other radial first jets give `gamma_r` +0.012637, `alpha_r` −0.006342, and `omega_r` zero. Every other channel is at most 0.028624 in magnitude. The jet interaction is −0.000053 and restoring native \(u^t\) adds +0.025499, for −84.315420. This agrees with the Q1 product row to \(2.13\times10^{-14}\) code units with the Q2 reference Im rounded by \(4.4\times10^{-20}\). At matched product abscissae \(H,p,e,n,c_s^2\), weights, and positions are identical. The pressure ratio returned by the point evaluator has no consumer in this path. [Product data](../../src/perturbation/perturbation_grid_mod.f90#L345) · [Product consumers](../../src/qnm/quasiradial/displacement_qnm_mod.f90#L416)

The maximum product \(\rho_r\) difference is \(+1.05538\times10^{-5}\) at \(s=0.4995241365\). Over product support the maximum errors against independent mapped TOV jets are \(1.05030\times10^{-5}\) for N and \(6.02\times10^{-8}\) for G. At bulk fitted points the two supplies differ in \(\rho_r\) by at most \(6.26\times10^{-9}\) and both maximum TOV errors round to \(6.55\times10^{-8}\). The TSV gives signed maxima and their locations for every quantity in each sampled band at both sites. TOV uses the archived isotropic map at matched physical radii and reconstructs matter with the common GRASS EOS. [TOV map](../core/green_jets.md#L119)

The radial controls hold N's trial coefficients, real frequency and Rayleigh slope fixed and re-solve the metric equations. Fitted-only supply leaves the metric coefficients identical and changes interior \(tr\) by +0.002839. Product points before and within the last \(8h\) give −0.074218 and −86.898095, with +0.000018 interaction. The joint fixed-mode remainder is +0.000016. G's own mode, frequency and slope contribute −7.768095, closing to −94.737535. The `rho_r`-only outer switch gives −86.924630. The last \(8h\) work changes by −7.158133, giving total \(\Delta tr=-101.895668\). The largest magnitude of the interior band change is 15.980304 at \(0.4410\le s\le0.4655\). The TSV includes mean density per unit \(s\) for each band.

| \(s\) band | N integral | G integral | G − N |
|---|---:|---:|---:|
| 0.0000–0.0245 | +0.000007 | +0.000002 | −0.000006 |
| 0.0245–0.0490 | +0.000222 | +0.000034 | −0.000188 |
| 0.0490–0.0735 | +0.001673 | +0.000010 | −0.001663 |
| 0.0735–0.0980 | +0.005722 | −0.001471 | −0.007193 |
| 0.0980–0.1225 | +0.014858 | −0.010643 | −0.025501 |
| 0.1225–0.1470 | +0.028910 | −0.042498 | −0.071407 |
| 0.1470–0.1715 | +0.045701 | −0.113019 | −0.158720 |
| 0.1715–0.1960 | +0.081123 | −0.267661 | −0.348784 |
| 0.1960–0.2205 | +0.141622 | −0.479718 | −0.621340 |
| 0.2205–0.2450 | +0.289102 | −0.839437 | −1.128539 |
| 0.2450–0.2695 | +0.530317 | −1.306727 | −1.837044 |
| 0.2695–0.2940 | +0.795213 | −1.875464 | −2.670677 |
| 0.2940–0.3185 | +1.175709 | −2.999440 | −4.175150 |
| 0.3185–0.3430 | +1.508164 | −4.210144 | −5.718308 |
| 0.3430–0.3675 | +2.208096 | −6.103347 | −8.311443 |
| 0.3675–0.3920 | +3.005528 | −7.893268 | −10.898797 |
| 0.3920–0.4165 | +3.445513 | −9.322025 | −12.767538 |
| 0.4165–0.4410 | +4.153087 | −11.611122 | −15.764209 |
| 0.4410–0.4655 | +4.239915 | −11.740389 | −15.980304 |
| 0.4655–0.4900 | +3.808874 | −10.441850 | −14.250724 |
| 0.4900–0.5000 | −2.929123 | −10.087256 | −7.158133 |

## Constraint pairing

With \(R=r e^\alpha\), \(a\) the areal metric displacement, and \(X=R_r\xi+a\), the native constraint \(q_{rr}-a_r/R_r-\Lambda_R a+(\nu_R+\Lambda_R)X\) has six paired terms \(q_{rr},\nu_R X,\Lambda_R R_r\xi,\xi_r,R_{rr}\xi/R_r,-X_R\). The TSV gives each term with native jets and derivatives of paired values, under the same \(tr\)-plus-compression test. The native sums recover the work to \(1.64\times10^{-15}\) code units. For N the comparison differentiates nodal interpolants of \(\gamma,\rho,\alpha\), \(\alpha_r\), and the reconstructed angular metric amplitude. G and TOV use same-supply analytic background jets and the differentiated metric interpolant. The jump column uses the symmetric one-sided test trace multiplying the jump of \(X\). [Derivation](im_remainder.md#L38) · [Geometry](../../src/perturbation/stationary_metric_mod.f90#L130)

| State | Native \(tr\) | Native − paired \(\nu_R X\) | \(\Lambda_R\) gap | \(a_r\) gap | \(X\) jump | Max local \(\lvert\nu_R+\Lambda_R-4\pi R e^{2\Lambda}(e+p)\rvert\) |
|---|---:|---:|---:|---:|---:|---:|
| N | +22.550234 | −2.70e−8 | −9.131393 | −0.009828 | +0.219250 | 6.70e−3 |
| G | −79.345433 | < 1e−15 | +1.37e−9 | −1.23e−9 | −0.378289 | 7.13e−7 |
| TOV points, N mode and node rows | −172.698244 | < 1e−15 | +3.17e−9 | −3.66e−11 | −0.378263 | 9.25e−7 |

N's main product defect is the pairing of \(R_{rr}\) with the derivative of the supplied \(R_r\) in \(\Lambda_R=(\alpha_r-R_{rr}/R_r)/R_r\). G and TOV close this local product pairing to numerical precision. G also reduces the background connection–matter gap. The homogeneous discrete \(tr\) constraint has residual work in both N and G. Its interior cancellation degrades when the surface \(-\xi\cdot\nabla\log u^t\) changes on the nodal metric rows. The \(\rho_r\) leg enters \(g_{tt,r}\), \(\partial_r\log u^t\), the density stress and the weighted moments. The global solution changes \(q_{rr}\) and \(a_r\) in the fitted constraint. An interior origin would give comparable bulk-only work. The bulk controls rule that out for this split. The TOV hybrid also retains residual work with locally paired jets. [Density stress](../../src/qnm/quasiradial/displacement_qnm_mod.f90#L479) · [Moments and nodal subtraction](../../src/perturbation/perturbation_grid_mod.f90#L397) · [Metric solve](../../src/qnm/quasiradial/displacement_qnm_mod.f90#L1019)

## Reuse and verification

Added scratch `compare_supply`, nearest archived `green_jets_probe.f90:468` `p1_jets` and `background_driver.inc:191` `sample_background_inputs`, for matched fitted and product bands. Reused `load_tov`, `tov_jets` and `e_of_p` from `green_jets_probe.f90:18,70,547` for the off-centre map. Extended the archived `mix_point`, `predict_targets`, `diagnose_real_work` and `work_grouped`. The evidence has the search commands, source diff, inputs, logs and TSV generator.

Wolfram **NOT RUN**, 30 s wall per script under the RSS watchdog. [Constraint product](../../wolfram/tr_term/tr_pair.wl) · [TOV connection pair](../../wolfram/tr_term/tov_connection_pair.wl)

Peak RSS 2.36 GiB with zero swapouts. Unchecked here are a polished 802 G pole, other modes and rotation, and a discretisation that preserves the joint pairing under a supply change.
