# Remaining spherical F-mode width after the strong lapse change

_2026-11-26 · 5178af0 · MPA1_SR · 801 × 8 perturbation nodes · trials (8,3) · literal strong lapse patch._

The largest remaining work is the polar–areal lapse product, **+16.579491**. Background jets account for +16.234404, with +16.257386 of that work inside the last \(8h\). The next consistency target is the radial gauge and constraint treatment in the metric–fluid pairing. The frozen changes to the background jets in the executed weak Euler terms total +0.087431.

T0 mapped TOV pole Re **2.4385115127363912**, Im **+30.2841841205**. The differences from the requested targets are \(3.91\times10^{-13}\) in Re and +0.0001841205 in displayed Im units. Reduced residual \(8.36\times10^{-16}\). All work below is signed in \(10^{-9}\) code units unless stated otherwise. [Lapse patch](im_mechanism.patch) · [Numerical inputs and logs](im_remainder_evidence.tar.zst)

## 🧮 Work budget

Contract the real-axis pencil with its independently computed right mode and divide by \(-x^\dagger\partial_\omega\operatorname{Herm}(S)x\), using the centred pencil slope at \(\Delta\omega=10^{-4}\). The physical budget uses the polar–areal constraint work and the reconstructed weak tests. The measured tangential-to-radial displacement norm ratio is \(2.38\times10^{-12}\). [Original work identities](im_mechanism.md#L16)

| Contribution | TOV |
|---|---:|
| \(tr\) constraint with induced compression | +15.930336 |
| \(rr\) constraint | −5.579724 |
| EOS pressure and energy-density remainders | −0.124833, −0.045036 |
| Background hydrostatic identity | +0.000010 |
| Centre and material surface fluid boundary forms | 0, 0 |
| Polar–areal gauge test outside the fluid trial space | +3.313647 |
| Polar–areal lapse product | +16.579491 |
| Direct fluid part of the reduced pencil | −0.000003 |
| **Independent work subtotal** | **+30.073888** |
| Frozen background derivative mismatch in the executed weak terms | +0.087431 |
| Remaining difference from directly reconstructed panel work | +0.112655 |
| **Complete work** | **+30.273975** |

The independent subtotal differs from the complex pole by 0.69%. The complete budget differs by −0.010209 (0.034%) and closes to the direct real-axis contraction by \(+4.63\times10^{-17}\) code units. The separately formed left/right Newton width is +30.284241. The fluid endpoint values follow from regularity at the centre and vanishing material traction and number density at the surface. The first and last two interior Gaussian nodes give traction indicators of \(+2.93\times10^{-18}\) and \(+1.94\times10^{-11}\) code units with the archived radial normalisation. The panel comparison leaves +0.112655 assigned to weak imposition after the frozen derivative allocation. [Boundary weight](../../src/qnm/quasiradial/displacement_qnm_mod.f90#L1085)

In the operator identity the raw metric Green work is −0.0665933045200627 and the mixed reciprocity defect is +0.0665933347940419, both in code units. With the direct fluid term they close to the same Rayleigh width by \(+7.97\times10^{-16}\). The Green value comprises the two incident boundary columns (centre −0.000001737476, outer +0.000011184302) and the remaining columns (−0.0666027513466). The homogeneous centre and sixth-difference closure row residuals are \(2.64\times10^{-11}\) and \(7.62\times10^{-14}\) before row scaling. The closure column is part of the cancelling Green and reciprocity contractions. Its indirect effect on the pole is unresolved. [Green assembly](../../src/qnm/qnm_tensor_grid_mod.f90#L485) · [Full-precision budget](im_remainder.tsv)

## 📍 The two largest terms

In isotropic radius let \(R_r\) be the areal radius derivative and \(a\) the angular metric displacement. The areal change adds \(g=a/R_r\) to the test and subtracts \(\phi=(\partial_R\nu)a\) from the lapse. By linearity of the integration-by-parts work \(I\), the difference of the two lapse corrections, with the transformed test included, is \(I[\xi+g,\phi]=I[\xi,\phi]\). The imaginary self-work of \(g\) vanishes because \(\phi=(\partial_r\nu)g\) with a real coefficient. The algebraic equality closes to \(1.09\times10^{-16}\) code units. The meter differentiates the values of \(\partial_r\nu\) and \(R_r\) used in this map and compares them with the imposed jets. [Geometry jets](../../src/perturbation/stationary_metric_mod.f90#L139) · [Fitted interpolation](../../src/perturbation/perturbation_grid_mod.f90#L124) · [Stencil derivatives](../../src/tool/toolkit_mod.f90#L379)

| Work and region | Jet difference | One-sided jumps | Quadrature | EOS or other | Total |
|---|---:|---:|---:|---:|---:|
| Lapse product, surface \(8h\) | +16.257386 | +0.428254 | +0.085149 | −0.078658 | +16.692132 |
| Lapse product, centre \(8h\) | −1.42e−11 | −6.85e−12 | −3.18e−11 | −1.99e−15 | −5.29e−11 |
| Lapse product, rest | −0.022982 | +0.014967 | −0.112119 | +0.007493 | −0.112641 |
| \(tr\) constraint, surface \(8h\) | −9.184553 | +0.225389 | −0.000071 | +6.253464 | −2.705771 |
| \(tr\) constraint, centre \(8h\) | −1.01e−12 | −5.87e−12 | +1.18e−11 | +4.89e−8 | +4.89e−8 |
| \(tr\) constraint, rest | +0.043280 | −0.006140 | +0.000001 | +18.598967 | +18.636107 |

Regions use panel right endpoints and compactified radial spacing \(h\). The lapse product uses one-sided flux subtraction. Its jet work comprises +7.117786 from the divergence weight, +6.582508 from the second lapse derivative, +2.531422 from the areal Jacobian derivative and +0.002689 from \(a_r\). The \(tr\) decomposition freezes the constraint test while differentiating its reconstructed values. The largest derivative change is −9.131446 from the areal background connection. The jump estimate uses the symmetric coefficient trace multiplying the jump of \(X=R_r\xi+a\). Four versus eight fitted points on the same panels and frozen TOV mode give the signed quadrature estimate. The remaining \(tr\) work is the volume constraint residual. A small surface-layer share or a large quadrature change would have rejected the derivative explanation for the lapse product.

## 🔎 Background derivatives in the executed weak form

The weak tests use \(b=-\nabla_\beta\cdot\xi\) and \(d_j=-\xi\cdot\nabla j\). On the sphere \(E=h/u^t\) is constant by the first integral. Pressure and density entering the weak energy are EOS values at reconstructed enthalpy. The derivatives in \(b\) and in the \(u^t\) coefficient of the strong lapse still use jets. Values are frozen signed work differences against differentiating the paired interpolants. Derived gradients are included in the corresponding potential rows.

| Derivative | Source and use | TOV |
|---|---|---:|
| \(\partial_r\gamma\) | Interpolated jet in \(\partial_r\log\sqrt{-g}\), \(\ell_r=\partial_r\log u^t\), \(h_r=h\ell_r\) and \(n_r=n\ell_r/c_s^2\) ([fluid:55–71](../../src/neutral/axisymmetric/axisymmetric_fluid_rows_mod.f90#L55), [fluid:175–183](../../src/neutral/axisymmetric/axisymmetric_fluid_rows_mod.f90#L175)) | +0.000155 |
| \(\partial_r\rho\) | Interpolated jet through \(\ell_r\) in the same divergence ([geometry:118–144](../../src/perturbation/stationary_metric_mod.f90#L118)) | −0.011927 |
| \(\partial_r\alpha\) | Interpolated jet through the volume divergence ([geometry:175–201](../../src/perturbation/stationary_metric_mod.f90#L175)) | −0.000336 |
| \(\partial_r u^t\) in \(\partial_r f\) | Interpolated geometry jet. The envelope, frame and carrier are differentiated consistently ([patch:47–78](im_mechanism.patch#L47)) | +0.036618 |
| \(\partial n/\partial\log h\) | Imposed \(n/c_s^2\) versus EOS composition derivative ([fluid:180](../../src/neutral/axisymmetric/axisymmetric_fluid_rows_mod.f90#L180), [EOS:604–624](../../src/core/eos_mod.f90#L604)) | +0.062922 |
| \(\partial_\theta(\gamma,\rho,\alpha)\) | Interpolated angular jets in divergence and \(\ell_\theta\), individually zero by spherical symmetry. Analytic \(\cot\theta\) retained ([geometry:142–150](../../src/perturbation/stationary_metric_mod.f90#L142)) | +1.20e−19 combined roundoff |
| \(\nabla\Omega\), \(\nabla j\), frame-drag derivatives | Uniform angular velocity. The \(j\) and dragging terms vanish on this sphere ([fluid:55–72](../../src/neutral/axisymmetric/axisymmetric_fluid_rows_mod.f90#L55), [geometry:158–171](../../src/perturbation/stationary_metric_mod.f90#L158)) | 0 |
| \(\nabla E\), \(\nabla c_s^2\) | Energy gradient cancels on the uniform background ([fluid:71](../../src/neutral/axisymmetric/axisymmetric_fluid_rows_mod.f90#L71)). The fitted weak return uses sound-speed values ([displacement:1396–1420](../../src/qnm/quasiradial/displacement_qnm_mod.f90#L1396)) | 0 |

[Weak Euler projection](../../src/qnm/quasiradial/displacement_qnm_mod.f90#L681) · [Fitted background jet interpolation](../../src/perturbation/perturbation_grid_mod.f90#L124)

## ✅ Decision and replay

Q4 skipped. The dominant product involves \(\phi\) and the out-of-space test introduced by the diagnostic gauge transformation. Its derivative can be made consistent inside that diagnostic, where the corresponding constraint terms also change. A general pole intervention requires a gauge-compatible metric and fluid pairing with a specified test space and boundary action. The existing strong-lapse assembly has no such term to replace.

CELL top three at the archived +43.357981 pole, measured once at its real frequency. \(tr\) with compression +22.550207, areal lapse product +16.578889, areal gauge test +5.678159.

No new Fortran numerical functions. The evidence inventory lists the archived routines and tally helpers. The accepted jobs had zero swapouts and peak RSS 2,007,908,352 bytes. The earlier edge meter accessed coefficient storage on the pointwise path and was stopped after swapouts. The replay uses the active pointwise boundary assembly. [Replay and captured logs](im_remainder_evidence.tar.zst) · [Evidence MD5](im_remainder_evidence.md5)

Wolfram **NOT RUN**, 30 s wall per script. [Areal lapse product](../../wolfram/im_remainder/areal_lapse_product.wl) · [Weak jets](../../wolfram/im_remainder/weak_background_jets.wl) · [Constraint product](../../wolfram/im_remainder/tr_constraint_product.wl)

Unverified scope includes a corrected pole, alternative boundary conditions, rotating models and grid orders. The captured logs regenerate the TSV. Numerical replay from a fresh archive extraction was not run.
