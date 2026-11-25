# Background consistency of the MPA1_SR sphere

2026-11-25 · **One star, real error** by the registered gamma criterion. The density fit leaves a maximum relative gamma residual of $4.18136\times10^{-6}$ at $s/s_*=0.820$.

GRASS donor 1601 × 41, Legendre collocation, `LMAX=10`, `s_pwr=1`, `SMAX=0.999999999`. The archived $10^{-12}$ radius-update run took 9 iterations and ended at `dif=1.1254805562155217e-14`. Receiver 401 nodes, redistributed layout 2, eight fixed rays, 45 trials. Source `42a6f2a`, previous records at `488a402`. [Donor log](../../build-test/fluid_inputs/logs/gamma/tol12/donor.log) · [Baseline checksums](../../build-test/fluid_inputs/logs/consistency/baseline.sha256)

## C1 · EOS, units, centre, surface

- GRASS reads `MPA1_SR.dat`, constructs log-space PCHIP tables, and uses a matched analytic low-density tail. $p(e)$ inverts the $e(p)$ spline, $H(p)$ inverts $p(H)$, and `pe_at_h` evaluates the paired $p(H),e(H)$ splines. The pressure derivative sets the EOS response. [eos_mod.f90:58–77](../../src/core/eos_mod.f90#L58-L77) · [124–170](../../src/core/eos_mod.f90#L124-L170) · [550–583](../../src/core/eos_mod.f90#L550-L583) · [635–664](../../src/core/eos_mod.f90#L635-L664)
- TOV tabulates the same GRASS $p(e)$ and $\Gamma_1=(e+p)c_s^2/p$ in km units at 48,000 log-spaced densities from $10^4$ to $3.63\times10^{15}$ g cm⁻³, including the analytic tail. It uses log-linear $p(e),e(p),\Gamma_1(p)$ and integrates $H$ differences through the lapse. [Converter:21–27](fullgr_qnm_mpa1_evidence/disposable_mpa1_sr_table.f90#L21-L27) · [prepare-tov.sh:11–20,39](../../build-test/fluid_inputs/audit/locator/matched/controls/prepare-tov.sh#L11-L20) · [mod_tov_tab.f90:122–138](../../build-test/fluid_inputs/logs/consistency/build/mod_tov_tab.f90#L122-L138) · [271–308](../../build-test/fluid_inputs/logs/consistency/build/mod_tov_tab.f90#L271-L308)
- $G=6.67408\times10^{-8}$ and $c=2.99792458\times10^{10}$ in cgs match the converted TOV constants. The TOV energy conversion agrees with `RHO_UNI=7.4259154861063358e-19` to $2.22\times10^{-16}$ relative. `KSCALE` gives $e_\mathrm{code}=10^{-15}e_\mathrm{cgs}$ for density in g cm⁻³ and $\sqrt{\mathrm{KAPPA}}=36.6965299400$ km sets the mapping length. [para_panel.f90:183–198](../../tests/CI/para_panel.f90#L183-L198) · [mod_const.f90:38–42](../../build-test/fluid_inputs/logs/consistency/build/mod_const.f90#L38-L42) · [tov_map.f90:29–54](../../build-test/fluid_inputs/archive/qnm_m0_im_residual_evidence/replay/tov_map.f90#L29-L54)
- GRASS `MSUN=1.98847e33` gives $GM_\odot/c^2=1.4766210167$ km. `L_UNI` and TOV `Msun` both store $1.4769994423$ km, a $+2.56278\times10^{-4}$ offset. The TOV constant divides printed mass, `L_UNI` is used by the exporter and scalar path, and the active GR mass/length mapping uses $G,c,\mathrm{KAPPA}$. The fit has zero scale parameters. [mod_tov_tab.f90:106–116](../../build-test/fluid_inputs/logs/consistency/build/mod_tov_tab.f90#L106-L116) · [exporter_mod.f90:12–29](../../src/tool/exporter_mod.f90#L12-L29) · [spin_integration_mod.f90:20–29](../../src/theory/spin_integration_mod.f90#L20-L29) · [analysis_mod.f90:130–138](../../src/core/analysis_mod.f90#L130-L138)
- GRASS fixes the archived $H_c=0.28463780163929542$, verifies $H[p(e_c)]$ and the converged central density, and sets $r_e$ from the pole-to-centre potential drop. TOV starts at $10^{-5}$ km using the requested cgs $e_c$, the interpolated pressure, and leading-order central mass. The mapped first integral is $H_c+\nu(0)-\nu(s)$ with the GRASS $H[p(e_c)]$ anchor at varied density. [donor_driver.f90:56–72](../../build-test/fluid_inputs/logs/gamma/build/donor_driver.f90#L56-L72) · [spin_updates_mod.f90:44–62](../../src/theory/spin_updates_mod.f90#L44-L62) · [mod_tov_tab.f90:75–86](../../build-test/fluid_inputs/logs/consistency/build/mod_tov_tab.f90#L75-L86) · [perturbation_grid_mod.f90:243–253](../../src/perturbation/perturbation_grid_mod.f90#L243-L253)
- GRASS uses $H_{\rm surf}=0.014019870997745841$ at $s_e=0.5$ and vacuum outside. TOV integrates to its finite pressure cutoff $10p_{\rm table,min}$ and the mapper matches Schwarzschild there, integrates the areal-to-isotropic radius map, and interpolates lapse and conformal potential onto the donor. The last TOV pressure is $3.08569\times10^{-21}$ in GRASS units with $H[p_{\rm last}]-H_{\rm surf}=1.94680\times10^{-10}$. The receiver fits $H=H_{\rm surf}$ on each ray. [para_panel.f90:107](../../tests/CI/para_panel.f90#L107) · [spin_updates_mod.f90:307–349](../../src/theory/spin_updates_mod.f90#L307-L349) · [mod_tov_tab.f90:88–103](../../build-test/fluid_inputs/logs/consistency/build/mod_tov_tab.f90#L88-L103) · [tov_map.f90:30–75](../../build-test/fluid_inputs/archive/qnm_m0_im_residual_evidence/replay/tov_map.f90#L30-L75) · [perturbation_grid_mod.f90:83–133](../../src/perturbation/perturbation_grid_mod.f90#L83-L133)
- At 20 archived TOV densities from $8.66228\times10^{14}$ to $3.56809\times10^4$ g cm⁻³, the maximum relative differences in $p(e),H(e),c_s^2(e)$ are $4.63189\times10^{-8}$, $2.82221\times10^{-8}$ and $6.07479\times10^{-8}$. For this check $H_{\rm TOV}$ uses the archived lapse difference and the common $H[p_{\rm last}]$ zero point. [EOS samples and units](../../build-test/fluid_inputs/logs/consistency/c1/eos.log)

## C2 · Nearest mapped TOV star

The archived reference has $e_c=8.6622797046284\times10^{14}$ g cm⁻³. The two TOV trials use $e_c(1\pm10^{-5})$ and the archived RK4 steps and cutoff. The central-difference tangent fits the three metric values over all 3,208 receiver points at fixed compact $s$, with each field divided by its reference wet maximum. Each state uses its own isotropic $r_e$ in the mapping.

The fitted fractional central-density shift is $+2.35578981\times10^{-7}$ ($e_{c,\rm fit}=8.662281745279426\times10^{14}$ g cm⁻³). The linear fit and its independently integrated star agree in gamma max relative residual to $5.8\times10^{-14}$ absolute. The baseline gamma max is $4.82126\times10^{-6}$. The fitted result exceeds the registered $2.4\times10^{-6}$ threshold. A fit below $5\times10^{-7}$ would have supported two stars. [Fit](../../build-test/fluid_inputs/logs/consistency/fit.tsv) · [Model parameters](../../build-test/fluid_inputs/logs/consistency/fit-models.tsv)

| Fitted quantity | Max relative | RMS relative | Max absolute | $s/s_*$ at rel. max | Node, ray |
|---|---:|---:|---:|---:|---|
| $\gamma$ | 4.18136e−6 | 2.90604e−6 | 2.12582e−7 | 0.820000 | 165, 7 |
| $\rho$ | 2.64588e−6 | 1.49258e−6 | 1.68308e−6 | 1.000000 | 211, 7 |
| $\alpha$ | 2.85397e−6 | 1.79229e−6 | 8.89600e−7 | 1.000000 | 211, 1 |
| $H-H_{\rm surf}$ | 0.932536 | 0.0641984 | 3.19623e−7 | 1.000000 | 211, 1 |

Relative errors use $|G-T|/\max(|G|,|T|)$ across 1,688 common wet samples including the centre. At the enthalpy relative maximum the two depths are $5.51\times10^{-10}$ and $8.17\times10^{-9}$. Fitted $M=1.7630560974\,M_\odot$ and $r_e=9.2307593829$ km. GRASS differences relative to the fit are $+1.35073\times10^{-6}$ in $M$ and $-4.10490\times10^{-8}$ in $r_e$.

## C3 · Fitted pole and projected class split

Polished $\omega_G=2.4385955805758255-6.7456853445735254\times10^{-7}i$ (archived) and $\omega_{T,\rm fit}=2.4385837435829347-3.7917955200328941\times10^{-8}i$ (exact Im zero). Fitted branch isolation $1.08083\times10^{12}$, reduced residual $8.95\times10^{-16}$, kinetic overlap $0.99999999999824$, zero radial/ray nodes. The projection used the GRASS pole and its left/right vectors with the existing centred pencil derivative. [Pole](../../build-test/fluid_inputs/logs/consistency/pole/receiver.log) · [Split](../../build-test/fluid_inputs/logs/consistency/split/receiver.log)

| GRASS → fitted TOV | Im $F$ | Im $C$ | Im metric load | Im sum |
|---|---:|---:|---:|---:|
| Thermodynamics | +0.489215 | +2.963630 | +0.189522 | +3.642367 |
| EOS response | −0.796091 | −8.674626 | −4.187776 | −13.658493 |
| Surface | −0.012303 | −0.052633 | −1.766046 | −1.830983 |
| Metric in $F,B,C$ | +2.643807 | +4.716884 | +3.444463 | +10.805154 |
| Radius | −0.023531 | +0.044879 | −0.023937 | −0.002589 |
| Mass | 0 | −0.215774 | +0.215774 | −0.00000005 |
| Full projection | +2.301126 | −1.217538 | −0.446933 | +0.636656 |

Entries in $10^{-6}$ code units. Class metric loads project $\Delta B$ through the GRASS metric inverse. The full metric rows contain $\Delta A$ and $\Delta B$. Predicted Im shift $+6.36655950\times10^{-7}$, direct $+6.36650579\times10^{-7}$, difference $5.37025\times10^{-12}$. All-input reconstruction and self-swap are zero at recorded precision. Forward Im remainders $2.94\times10^{-11}$ ($F$) and $1.03\times10^{-10}$ ($C$). The EOS response and metric reverse pieces and all Re parts are in the [TSV](m0_background_consistency.tsv).

## C4 · Receiver equation residuals

Compared the archived GRASS and original equal-density TOV on their receiver jets. `displacement_grid_point` supplies geometry and matter. The radial hydrostatic check uses receiver $D_r p-(e+p)\partial_r\log u^t$ divided by the shared peak of $|D_r p|+|(e+p)\partial_r\log u^t|$, 2.0812407353. Metric residuals use $E_{ab}=R_{ab}-8\pi(T_{ab}-g_{ab}T/2)$ in the static orthonormal frame. The Hamiltonian is $2E_{\hat t\hat t}+g^{ab}E_{ab}$, in inverse code length squared as for the metric components. [Displacement point:330–342](../../src/qnm/quasiradial/displacement_qnm_mod.f90#L330-L342) · [Pressure force:65–75](../../src/qnm/potential/potential_closure_mod.f90#L65-L75) · [Stress/Ricci:461–547](../../src/perturbation/stationary_metric_mod.f90#L461-L547) · [Hamiltonian:61–67](../../src/core/constraint_mod.f90#L61-L67)

Rows 2–400 cover the differential-equation rows. The centre chart is singular and row 401 is a boundary-condition row. Wet nodes 1,680, product support 128, exterior 1,512 per state. Support overlaps the wet and exterior regions. Values are max / RMS @ $s/s_*$ of the maximum. [Receiver equation setup](../../src/qnm/quasiradial/dirac_qnm_mod.f90#L283-L302) · [Exact locations and component rows](m0_background_consistency.tsv)

| Equation | Region | GRASS | TOV |
|---|---|---:|---:|
| hydrostatic | wet | 7.840e-04 / 5.744e-05 @ 1.00000 | 7.840e-04 / 5.744e-05 @ 1.00000 |
| Hamiltonian | wet | 6.265e-02 / 4.633e-03 @ 0.00500 | 4.428e-02 / 3.114e-03 @ 1.00000 |
| tt | wet | 3.374e-02 / 2.380e-03 @ 0.00500 | 1.107e-02 / 7.782e-04 @ 1.00000 |
| rr | wet | 1.870e-02 / 1.352e-03 @ 0.00500 | 1.107e-02 / 7.781e-04 @ 1.00000 |
| rtheta | wet | 8.548e-10 / 3.201e-11 @ 0.01000 | 1.143e-09 / 4.871e-11 @ 0.00500 |
| thetatheta | wet | 2.380e-02 / 1.697e-03 @ 0.00500 | 1.107e-02 / 7.786e-04 @ 1.00000 |
| phiphi | wet | 2.380e-02 / 1.697e-03 @ 0.00500 | 1.107e-02 / 7.786e-04 @ 1.00000 |
| hydrostatic | support | 7.840e-04 / 2.168e-04 @ 1.00000 | 7.840e-04 / 2.168e-04 @ 1.00000 |
| Hamiltonian | support | 1.798e-02 / 5.610e-03 @ 1.00000 | 4.428e-02 / 1.133e-02 @ 1.00000 |
| tt | support | 4.485e-03 / 1.401e-03 @ 1.00000 | 1.107e-02 / 2.832e-03 @ 1.00000 |
| rr | support | 4.497e-03 / 1.402e-03 @ 1.00000 | 1.107e-02 / 2.832e-03 @ 1.00000 |
| rtheta | support | 8.011e-13 / 1.657e-13 @ 0.97750 | 7.666e-13 / 1.713e-13 @ 1.00000 |
| thetatheta | support | 4.498e-03 / 1.403e-03 @ 1.00000 | 1.107e-02 / 2.834e-03 @ 1.00000 |
| phiphi | support | 4.498e-03 / 1.403e-03 @ 1.00000 | 1.107e-02 / 2.834e-03 @ 1.00000 |
| hydrostatic | exterior | 2.363e-04 / 1.766e-05 @ 1.00250 | 2.363e-04 / 1.766e-05 @ 1.00250 |
| Hamiltonian | exterior | 1.446e-03 / 1.203e-04 @ 1.00250 | 4.163e-03 / 3.119e-04 @ 1.00250 |
| tt | exterior | 3.629e-04 / 3.004e-05 @ 1.00250 | 1.039e-03 / 7.787e-05 @ 1.00250 |
| rr | exterior | 3.522e-04 / 3.002e-05 @ 1.00250 | 1.042e-03 / 7.809e-05 @ 1.00250 |
| rtheta | exterior | 7.236e-13 / 3.432e-14 @ 1.00750 | 8.804e-13 / 4.841e-14 @ 1.03000 |
| thetatheta | exterior | 3.656e-04 / 3.020e-05 @ 1.00250 | 1.041e-03 / 7.800e-05 @ 1.00250 |
| phiphi | exterior | 3.656e-04 / 3.020e-05 @ 1.00250 | 1.041e-03 / 7.800e-05 @ 1.00250 |
| tr, tθ, tφ, rφ, θφ | All three | 0 / 0 | 0 / 0 |

The largest GRASS wet Hamiltonian and diagonal metric residuals are at the first noncentral node. The largest GRASS hydrostatic residual is at the surface. The TOV surface-band Hamiltonian is larger and its hydrostatic residual agrees with GRASS to five significant figures there. These are receiver-discretized residuals. The native fixed-point map takes native grid fields and regenerates derivatives in its workspace, and the native Hamiltonian differential operator uses uniform `DS`. Those original forms are unchecked on the redistributed receiver. [Fixed-point map:265–296](../../src/theory/rotation_solver_mod.f90#L265-L296) · [Native operator:198–236](../../src/core/ope_eq_mod.f90#L198-L236)

## Evidence

The logs record exact commands for the [EOS check](../../build-test/fluid_inputs/logs/consistency/c1/eos.log), [minus model](../../build-test/fluid_inputs/logs/consistency/tov-minus/model.log), [plus model](../../build-test/fluid_inputs/logs/consistency/tov-plus/model.log), [fit model](../../build-test/fluid_inputs/logs/consistency/tov-fit/model.log), [receiver samples](../../build-test/fluid_inputs/logs/consistency/family/receiver.log), [resumed trial sampling](../../build-test/fluid_inputs/logs/consistency/trials/receiver.log), [pole](../../build-test/fluid_inputs/logs/consistency/pole/receiver.log) and [split](../../build-test/fluid_inputs/logs/consistency/split/receiver.log). The initial sampler had a retained diagnostic capture allocation and resumed at the two unsampled trial states. [Diagnosis](../../build-test/fluid_inputs/logs/consistency/family/diagnosis.txt)

Peak single-job RSS 1.375 GiB. Split wall 31.29 s, fitted polish 14.42 s, total monitored wall 60.43 s including the retries and builds with resource logs. Watchdog swapout growth zero. No Fortran functions or subroutines added. Existing locator driver, root driver, mapper, EOS calls and background Ricci/stress bodies were reused. Archive checksums verified.
