# Exact enthalpy and metric work on the MPA1_SR sphere

2026-11-26 · base `26547ca5` · cell-rule background 801 · receiver 801 × 8 · F displacement trials (8,3) · current dev form. The continuum Im is zero. [Advisory opinion](neon_opinion_im_constraint.md)

## R1 CONFIRMED · \(10^9\operatorname{Im}\omega=-16.538853\)

| State | \(\operatorname{Re}\omega\) | \(10^9\operatorname{Im}\omega\) | Reduced residual |
|---|---:|---:|---:|
| K0 nodal | 2.4385115728417954 | +43.357895 | \(1.85\times10^{-16}\) |
| K0 S4 | 2.4385119511341378 | −77.054370 | \(5.03\times10^{-16}\) |
| K0 G | 2.4385119512833655 | −77.372571 | \(8.73\times10^{-16}\) |
| R1 S4 with evaluated \(H\) | 2.4385118946973221 | −16.538853 | \(1.10\times10^{-15}\) |
| R2 G with evaluated \(H\) | 2.4385118948450706 | −16.856448 | \(9.51\times10^{-16}\) |

K0 deviations from the known answers were at most 0.000430 against 0.01. R1 shifts S4 by +60.515516 and lies 0.038853 from −16.5, inside the 10-unit window. R3 was skipped. R2 shifts G by +60.516123. The −77 values include the nodal-sample PCHIP of \(H\) inside the surface product rule.

R1 input trace uses line numbers after applying the evidence diff to the archived surface-row sources.

| Product-rule input | R1 supply and code |
|---|---|
| Radial nodes, rays, cell widths and hats | Equilibrium \(s_{\rm gp},r_e\), Gauss \(\mu\), compactified radius and native cell endpoints. \(\Omega_e=0\). `perturbation_grid_mod.f90:646–667,296–308,388–398` and `toolkit_mod.f90:1064–1072,1145–1159`. |
| Cut \(s_*\), surface level | First-integral root at EOS \(\mathrm{enthalpy\_min}\) using Green point values even in the bracket scan. `perturbation_grid_mod.f90:124–127,153–158,209–247` and `displacement_qnm_mod.f90:270–276`. |
| Wet support, cell endpoints and EOS-knot brackets | Nodal samples of the evaluated Green values in R1, via `perturbation_grid_mod.f90:698–724,813–818`. They supply velocity checks, support, branch selection and endpoint \(H\) after floor subtraction. The cut endpoint is zero by definition. `perturbation_grid_mod.f90:357–398` and `toolkit_mod.f90:1023–1054`. |
| \(H(s,\mu)\), knot-root model, surface floor and slope | Evaluated Green potentials in the first-integral callbacks and analytic first jets at the cut. The PCHIP floor and slope are computed then overwritten. The first integral still reads equilibrium \(h_{\rm center}\) and the central nodal sum \(\gamma(1,1)+\rho(1,1)\). `perturbation_grid_mod.f90:296–308,368–375,406–449`. |
| EOS response \(w_1\sim nh/c_s^2\), enthalpy-density \(w_2\sim e+p\) | MPA1_SR table, EOS join and analytic tail. The crust uses evaluated \(H\), and tail moments use evaluated \(H\), cut and surface slope. Product stress maps use that enthalpy and Green geometry. `toolkit_mod.f90:941–982,1064–1072,1133–1195` and `displacement_qnm_mod.f90:440–455,467–485`. |

Exact here means evaluation of the saved discrete Green representation (`green_evaluation_mod.f90:41–64,84–95`). The weights have no PCHIP-of-nodal-\(H\) input in R1. Nodal Green samples still set support and endpoint brackets, and the central normalization still reads the equilibrium node.

## L WRONG · the work weight uses \(\gamma_\theta\) in place of \(\alpha\)

**V1.** On evolved unscaled rows \(L_i=w_iF_i^\dagger\mathcal D_iF_i\), where \(F_i\) reconstructs the covariant helicity tensor and the contraction is \(\bar h_{ab}g^{ac}g^{bd}q_{cd}-\overline{\mathrm{tr}_g h}\,\mathrm{tr}_g q/2\). This trace reversal and the Einstein \(1/(16\pi)\) give \(1/2\) against the \(8\pi\) trace-reversed source. The azimuthal integral supplies \(2\pi\). The weight is \(w_\mu\Delta s\,(dr/ds)|\chi|^2\sqrt{-g}/(8\sin\theta)\). At real \(\omega\), \(\chi=(1-s)e^{-i\omega\phi}\) gives \((dr/ds)|\chi|^2=r_e\). [Archived definition, `pairing.f90.inc:3–30`](im_mechanism_evidence.tar.zst)

The determinant of the \(t,\varphi\) block is \(-e^{\gamma+\rho}r^2\sin^2\theta\,e^{\gamma-\rho}\). Multiplying by \(g_{rr}g_{\theta\theta}=r^2e^{4\alpha}\) gives \(\sqrt{-g}/\sin\theta=r^2e^{\gamma+2\alpha}\) (`stationary_metric_mod.f90:139–140,163–182`, fitted volume `perturbation_grid_mod.f90:203–204`). The archive's line 21 uses `potentials(1,3)` for the second exponent leg. This is \(\partial_\theta\gamma\) (`perturbation_grid_mod.f90:817–818`), and \(\alpha\) is `potentials(3,1)`.

With \(Au=Bx\), \(E=C+B^\dagger L\), and \(S=D_0+CA^{-1}B\), one obtains \(x^\dagger Sx=x^\dagger D_0x+x^\dagger E u-\overline{u^\dagger LAu}\). The signed real-axis width uses minus the imaginary part over the Rayleigh slope (`real-work-basic.f90.inc:27–38`). The quoted −0.0666 is Green work and +0.0666 is mixed work, with their sum equal to the \(C\) return. For example the nodal pair is −0.066593304196 and +0.066593347539, giving \(+4.3343\times10^{-8}\). The continuum identity sets \(E=0\) on its compatible domain, where physical monopole flux also vanishes. A small finite-pencil pole constrains the combined work and yields no bound of \(4\times10^{-8}\) on either term. The archived Wolfram Schur check returned zero residuals. [Mechanism](im_mechanism.md#L87) · [Remainder](im_remainder.md#L30) · [Pairing](metric_fluid_pairing.md#L48)

**V2.** At real \(\omega=2\), \(x\) uses the first two radial trials with coefficients \(1,\,0.2-0.1i\). The same smooth physical spherical tensor in both conventions has profile \(\bar r^2e^{-4\bar r^2}\), \(\bar r=r/r_e\), with an extra \(\bar r\) in \(tr\). Phase-off retains the \(1-s\) envelope factor and the physical \(\omega\). For \(c=x^\dagger Cu\) and \(b=(Bx)^\dagger Lu\), the relative gap is \(|c+b|/(|c|+|b|)\).

| Phase | Native gap, archived \(L\) | Native gap, coordinate determinant | Constructed \(B=-L^{-1}C^\dagger\), archived \(L\) |
|---|---:|---:|---:|
| Outgoing | 0.386125469 | \(7.98965\times10^{-9}\) | \(3.57\times10^{-15}\) |
| Off | 0.386125469 | \(7.98966\times10^{-9}\) | \(2.94\times10^{-15}\) |

Outgoing \(c=0.00655367338+0.00257599112i\) and archived native \(b=-0.00286453952-0.00123865466i\). The constructed pair must close on evolved rows for the manufactured metric, whose centre value is zero. Reweighting the determinant contraction by the archived radial volume ratio (0.395991–0.594337) recovers the native archived result within \(7.5\times10^{-15}\) relative. This identifies the volume error independently of the pole and outgoing phase.

**V3.** The 0.341 TT ratio and −0.325 Re shift describe the intervened pole (`pairing.f90.inc:63–80` replaces the evolved RHS and `5178af0:displacement_qnm_mod.f90:1481–1499` classifies after root selection), and the manufactured paired monopole source stays spherical to \(3.18\times10^{-13}\), leaving angular leakage versus branch selection unresolved for that historical solve. [T3 rows](im_mechanism.tsv#L230)

**V4.** Dependence traced in archived code, without new historical budget runs.

| Record | Uses \(L\) | Independent of \(L\) |
|---|---|---|
| `im_mechanism` | `metric_LA_work`, `metric_reciprocity_work` and their regional splits. Paired and reflected transfer predictions and poles use \(L\) in the intervention. | `metric_C_work`, direct, Rayleigh and Newton quantities, grouped radial/constraint/lapse work, and poles and shifts with native transfer, including the separate lapse intervention. |
| `im_remainder` | Green total, centre and outer Green columns, Green interior, mixed reciprocity work, and the rounding in `green_minus_rayleigh`. | Pure return, independent constraint/EOS/gauge/lapse/panel work and closure-row residuals, Rayleigh, Newton and poles. |
| `surface_metric_rows` | None. | All reported curvature metrics, independent grouped work, fixed-pencil left/right shifts and polished poles. |
| `tr_term_attribution` | None. | All site and band \(tr\) work, constraint tests, left/right shifts and polished poles. |
| `metric_fluid_pairing` | M2 `B_frozen_work_e9`, mixed trial Frobenius, mixed work and response, Green work and change. | M2 `C_frozen_work_e9` and `closure_e9` (Rayleigh minus direct and pure return), grouped \(tr\) and M5 work, complex left/right shifts and polished poles, including the gradient interventions. |

No new Fortran procedures. Reused `evaluated_enthalpy` and `green_surface_model` from P2b/L8, and `metric_work_dual` and `pair_displacement_source` from `pairing.f90.inc:3,34`. The inline probe follows that archive's `measure_displacement_work` at line 93. Peak RSS 2.04 GiB versus 2.8 estimated, zero swapouts. [TSV](neon_checks.tsv) · [Evidence and replay](neon_checks_evidence.tar.zst) · [MD5](neon_checks_evidence.md5)
