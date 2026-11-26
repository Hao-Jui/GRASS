# Metric–fluid work at the on-node sphere

**NOT-IDENTIFIED for a common scalar pairing.** The gradient exchanges meet the numerical M2 bars and the fixed-gradient test misses both M3 acceptance conditions. The primary mixed-work split locates the product-point trigger in the density stress, while the fitted share enters through the Hermitian direct fluid block. The two shifts therefore do not establish a common discrete gradient for the mixed blocks.

28e6c3ff3e4c · MPA1_SR sphere · cell-rule equilibrium · 801 × 8 perturbation nodes · F displacement (8,3). Im and work are in \(10^{-9}\) code units unless specified. N uses nodal point supply, G the Green evaluator, and TOV the independent isotropic map at the same physical radii. [TSV](metric_fluid_pairing.tsv) · [Evidence](metric_fluid_pairing_evidence.tar.zst) · [MD5](metric_fluid_pairing_evidence.md5)

## M0 and M1

| State | Re | Im | Reduced residual |
|---|---:|---:|---:|
| N | 2.4385115728417954 | +43.357895 | 1.845e−16 |
| G | 2.4385119512833655 | −77.372571 | 8.726e−16 |

Each entry gives the signed maximum by magnitude (product / fitted). The abscissa is compactified \(s\); the TSV gives locations and ray indices for both derivatives, and the evidence gives all 816 product and 12,704 fitted jets. Surface band is \(s\ge s_*-8h\).

| Difference | Outer \(\rho_r\) | Outer \(s\) for \(\rho_r\) | Interior \(\rho_r\) | Outer \(\partial_r\log u^t\) | Interior \(\partial_r\log u^t\) |
|---|---|---|---|---|---|
| G − N | +1.05538e−5 / +1.20446e−5 | 0.49952414 / 0.49941839 | −7.41259e−9 / −6.25916e−9 | −5.26623e−6 / −6.01316e−6 | +3.73100e−9 / +3.15663e−9 |
| TOV − N | +1.05030e−5 / +1.19942e−5 | 0.49952414 / 0.49941839 | −6.26790e−8 / −6.55206e−8 | −5.23682e−6 / −5.98392e−6 | +3.59208e−8 / +4.24961e−8 |
| TOV − G | −5.52194e−8 / −5.50887e−8 | 0.49004221 / 0.49021249 | −6.02140e−8 / −6.54872e−8 | +3.21612e−8 / +3.20854e−8 | +3.52269e−8 / +4.24791e−8 |

The fitted return and the product density stress both read native point jets. The radial interpolation derivative installed in the lapse return differentiates the perturbed metric envelope. The background gradient enters separately through the local fluid map and the frame coefficient. [Product stress](../../src/qnm/quasiradial/displacement_qnm_mod.f90#L479) · [Fitted coefficients](../../src/qnm/quasiradial/displacement_qnm_mod.f90#L712) · [Fitted scatter](../../src/qnm/quasiradial/displacement_qnm_mod.f90#L845)

## M2 · First order and mixed work

| Site | N → interpolant gradient | G → interpolant gradient | Exchange prediction | Reference shift |
|---|---:|---:|---:|---:|
| Product density gradient | −61.438544 | +22.874983 | −84.313527 | −84.315399 |
| Fitted gradient | −28.761846 | +10.675411 | −39.437256 | −36.414473 |
| Sum | | | −123.750784 | −120.730465 |

The exchange misses the observed total by −3.020318 (2.50%) and the fitted share by −3.022783 (8.30%). Switching all point inputs predicts −120.729890. At fixed N displacement and real frequency, the product density gradient alone changes interior \(tr\) work by −86.981541, and work within \(8h\) by −2.047921. The measured interior change follows the metric response to the local stress deposit. [Site reference](tr_term_attribution.md#L13) · [Moment deposition](../../src/perturbation/perturbation_grid_mod.f90#L397)

The trial-space transfer comparison is between the weighted stress deposition \(-LB\) and \(C^\sharp(\omega)=C(\bar\omega)^\dagger\), including the actual carrier, volume, and interpolation in each. The density factor of \(B\) is \(-[nh/c_s^2](\xi\cdot\nabla\log u^t)\) integrated by product moments. Its reciprocal comparison is with the scatter of the full fitted Euler test, including the compression test of the metric energy and the momentum test. For evolved metric work dual \(L=L^\dagger\), response \(U=A^{-1}B\), and \(E=C+B^\sharp L\), evaluate \(\operatorname{ah}(EU)=(EU-(EU)^\dagger)/(2i)\) at real frequency. At frozen \(U_N\) the source and fitted increments add. The complete real-axis split adds the change of \(U\) in \(EU\), metric Green work \(\operatorname{ah}(U^\dagger LAU)\), and direct work. The separate complex-pole shift uses \(-y^\dagger\Delta S x/(y^\dagger S'_N x)\), with centred step \(10^{-4}\). [Archived work dual and identity](im_mechanism.md#L23) · [Weak return](../../src/qnm/quasiradial/displacement_qnm_mod.f90#L665)

| Ingredient switched N → G | First-order Im increment | Frozen mixed modal increment | Frozen mixed trial Frobenius |
|---|---:|---:|---:|
| Product density gradient | −84.313525 | +44.443374 | 1.01235e−6 |
| Product other jets / values | −0.010520 / +0.008627 | +0.008346 / −0.003799 | 2.87428e−9 / 2.90314e−10 |
| Product matter in A | +0.000018 | 0 | 0 |
| Fitted gradient | −39.437249 | +0.009215 | 1.64777e−9 |
| Fitted other jets / values | −0.005219 / +0.000015 | +0.000354 / +0.000002 | 2.02970e−11 / 5.72089e−12 |
| Fitted EOS bulk at fixed \(nh/c_s^2\) | −0.089523 | +0.051300 | 6.84634e−9 |
| Fitted EOS response \(nh/c_s^2\) | +3.109257 | +0.000034 | 2.62598e−11 |
| Fitted geometric volume | +0.008239 | −0.000009 | 5.03479e−12 |
| Native cut and associated rule changes | −0.000003 | −0.000007 | 7.48168e−14 |

Frobenius norms scale each matrix entry by \((G_{ii}G_{jj})^{-1/2}\). Product rules and product values of \(e+p\), \(nh/c_s^2\) are bitwise unchanged in the matched-site stages. In N the mixed and metric Green works are +0.066593347539 and −0.066593304196 in code units. The product gradient shifts their cancellation through the frozen source (+44.443374), the response in mixed work (−28.352620), and the metric Green term (−88.186016). The frozen Rayleigh change is −72.095262. Direct work is below \(10^{-17}\) code units throughout the split. No other mixed ingredient carries either missing share.

For the fitted gradient, the separate complex-anchor direct and return changes are −39.446722 and +0.009473. The first is reproduced by the Hermitian part of \(\Delta D_0\) alone in the left/right contraction. Its skew part contributes less than \(4\times10^{-14}\) in displayed units. For the full fitted exchange the corresponding direct and return changes are −36.477102 and +0.062622. Continuity and the EOS insert the supplied gradient into both factors of the fitted compression product. This changes the real fluid operator on a pencil whose left and right F vectors differ. Thus the scalar gradient predicts the supply shift without making the transferred load the adjoint of the weak return or closing the metric Green form. [Continuity and EOS](../../src/neutral/axisymmetric/axisymmetric_fluid_rows_mod.f90#L85) · [Background slope](../../src/neutral/axisymmetric/axisymmetric_fluid_rows_mod.f90#L175) · [Direct fluid assembly](../../src/qnm/quasiradial/displacement_qnm_mod.f90#L743)

## M3 and M4 · Polished poles

All product density stresses use the derivative of the same nodal potential interpolant at their own abscissae. The cut stays within \(1.90\times10^{-14}\) of the same surface node. Fitted and product abscissae, fitted geometric weights, product weights, and the active node jets are bitwise fixed within each test. Point values and the fitted EOS state follow the named supply. S4 uses the same evaluator node jets and P2 curvature moments across the three supplies. [S4 reference](surface_metric_rows.md#L119)

| Node and curvature rows | Point supply | Re | Im | Reduced residual |
|---|---|---:|---:|---:|
| FD | N | 2.438511628632913 | −18.081245 | 3.85e−16 |
| FD | G | 2.438511930400222 | −54.505602 | 2.49e−16 |
| FD | TOV | 2.438511815772171 | −41.660239 | 3.73e−16 |
| S4 | N | 2.438511628484944 | −17.763494 | 1.96e−16 |
| S4 | G | 2.438511930251679 | −54.187672 | 3.54e−16 |
| S4 | TOV | 2.438511815622902 | −41.341913 | 2.33e−16 |

The supply spans are 36.424357 and 36.424178. Both evaluator magnitudes exceed 43.4. The numerical gradient prediction passes and the common-object test fails, an outcome with no exact combination in the preregistered labels. **NOT-IDENTIFIED** applies to the proposed pairing mechanism because the primary mixed-work split misses the fitted share and the fixed-gradient result misses the partial bars.

Reflecting the product density gradient about native evaluator G once gives Re 2.438511972301376, Im −100.254763, residual 6.54e−16. Relative to paired G the predicted shift is −45.749951 and the measured shift is −45.749161. The predicted shift from fixed unpaired G is −22.874975. Relative to native unpaired G the measurement is −22.882192, including the fixed-rule difference.

## M5 · Report only

| \(tr\) + compression | \(rr\) | EOS \(p\) | EOS \(e\) | Hydrostatic | Gauge | Areal lapse | Lapse identity | Weak sum | Jet | Remainder | Independent gap |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| −54.552591 | +9.946580 | −0.124145 | −0.051733 | −1.27e−7 | −9.643245 | −0.267876 | −1.34e−8 | −54.487047 | +0.062523 | +0.143439 | +0.205963 |

Paired evaluator FD momentum and energy on the radial normaliser are −0.166667768941 and +0.166667713910 code units. Rayleigh width −54.487051 and Newton width −54.505374. H1 sphere (10,0), same paired evaluator FD, Re 5.630674895909831, Im −10.594372, reduced residual 9.06e−16. [Budget conventions](im_remainder.md#L9)

## Reuse and verification

| Scratch body | Nearest existing body and use |
|---|---|
| `paired_point_radial_jet` | `toolkit_mod.f90:412` `interp_dual` for the analytic derivative. `perturbation_grid_mod.f90:963` `field_jets` differentiates at nodes. The adapter uses `interp_dual` at requested abscissae and applies the physical radial Jacobian. |
| `pairing_return_slopes` | `displacement_quadrature_point` at `displacement_qnm_mod.f90:651` and `circular_velocity` at `stationary_metric_mod.f90:118`. Batches alternate slopes using the native geometry. |
| `metric_work_dual`, `weight_metric_response`, `coupling_work` | First body copied from `im_mechanism` `pairing.f90.inc`. The two adapters extend its `measure_displacement_work` from one modal contraction to trial-response columns, using `displacement_qnm_mod.f90:764,801`. |
| `predict_pairing`, `paired_poles`, `polish_pairing` | Archived `measure_rows.f90` `predict_targets`, `prepare_state` and Müller polish. They apply block selectors, assert fixed rules, and contract the same pencil. |
| `compare_supply`, `sample`, `work_grouped` | Extended archived bodies for the native abscissae, full trial solutions, and evaluator diagnostic on the fixed quadrature. |

Peak 3,381,067,776 bytes (3.15 GiB versus the 2.8 GiB estimate), zero measured swapouts, at most two jobs, single solver threads. The two diagnosed scratch harness failures and fixed checks are in the evidence. Extraction reproduced the TSV and the six scratch source files byte for byte. No SDIV 802, rotation, alternate metric Green form, or fresh full numerical replay. Wolfram **NOT RUN**, 30 s wall under the watchdog. [Finite work split](../../wolfram/metric_fluid_pairing/finite_work_split.wls)
