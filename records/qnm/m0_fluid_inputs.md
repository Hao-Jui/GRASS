# MPA1_SR spherical F-pole input split

2026-11-25 · GRASS 42a6f2a · redistributed 401 receiver, eight rays, 45 trials, five-hat moments.

**Cancelling pair at 1601 × 41.** Metric inputs in the closure carry 103.32% of direct-fluid Im. EOS response carries 572.43% of readout Im. These pieces have opposite sign. The exact spherical Im is zero, and the measured equilibrium shift is on the scale of the low-spin physical Im under the brief's criterion. The 3201 × 41 comparison gives no common convergence order and leaves the choice between equilibrium accuracy and perturbation readout open. [Full-precision TSV](m0_fluid_inputs.tsv)

## Inputs and projection

| Class | Inputs used on this sphere | Source |
|---|---|---|
| Thermodynamics | Reconstructed $H$ at nodes, fitted points and product points, hence $h,e,p,n$. Report-only split uses $H_c+(\gamma_c+\rho_c)/2$, then the local potentials. | perturbation_grid_mod.f90:243–253, axisymmetric_fluid_rows_mod.f90:190–224, displacement_qnm_mod.f90:234–277,431–455 |
| EOS response | $c_s^2=dp/de$ sampled at the selected donor state with $H,h,e,p,n$ held. The same EOS table and tail $\Gamma$ are used throughout. | axisymmetric_fluid_rows_mod.f90:175–182,207–218, eos_mod.f90:147–167,565–582, displacement_qnm_mod.f90:1429–1435 |
| Surface | Wet mask, $s_*$, cut cell, tail join, fitted quadrature sites and weights, product support and moments from the surface-anchored enthalpy fit. | perturbation_grid_mod.f90:85–143,312–465,591–632, displacement_qnm_mod.f90:234–263,431–466 |
| Metric in $F,B,C$ | $\gamma,\rho,\alpha,w$ and first radial and angular jets, with $H$ held fixed. They set the local metric, volume factor, circular motion and $\partial_A\ln u^t$. | perturbation_grid_mod.f90:130–141,728–737, stationary_metric_mod.f90:118–206, axisymmetric_fluid_rows_mod.f90:21–92, displacement_qnm_mod.f90:667–697 |
| Radius | $r_e$ in radial coordinates, jets, trial normalisation, volume, source and carrier. | perturbation_grid_mod.f90:742–767, displacement_qnm_mod.f90:248–275,645–656, qnm_tensor_grid_mod.f90:162–173 |
| Mass | $M$ in the outgoing carrier used in the source and readout. | displacement_qnm_mod.f90:226–227,645–656,1230–1235, qnm_tensor_grid_mod.f90:162–173 |

The weak projection reads the local maps and the $nu^t\sqrt{-g}$ weight (displacement_qnm_mod.f90:275–286,681–697,1118–1138). Rotation is zero for both states. EOS constants, conversion factors and trial orders are common. At points wet for one donor only, that surface donor supplies the state. Product weights and their fit stay with the surface class. The product-point local maps sample $H$ from the selected thermodynamic state.

The locator uses $S=F+CA^{-1}B$ and $\delta\omega=-y^H\Delta Sx/(y^HS'x)$, with $\Delta=T-G$. All $C$ contrasts use $u_T=A_T^{-1}B_Tx$. Each class metric-load column is the projection of $C_GA_G^{-1}\Delta B_kx$. The full locator metric rows also include $-C_GA_G^{-1}\Delta A u_T$. Reverse means $T$ minus $T$ with one $G$ class.

## 1601 × 41

| Class | $F$ Re / Im | $C$ Re / Im | Metric load Re / Im | Signed Im share |
|---|---:|---:|---:|---:|
| Thermodynamics | −2.769528 / +0.432896 | −0.865335 / +2.090438 | +1.324409 / −0.032946 | +379.8557% |
| EOS response | +3.681912 / −0.445809 | +11.399348 / −8.445893 | +7.516793 / −4.516244 | −2045.0973% |
| Surface | +0.167432 / −0.020588 | +0.079859 / −0.088073 | +1.773214 / −1.894948 | −305.6080% |
| Metric | −18.508982 / +2.559440 | −6.843661 / +5.140593 | −1.917955 / +4.330610 | +1835.0189% |
| Radius | +0.289577 / −0.048769 | −0.528642 / +0.093015 | +0.087337 / −0.049610 | −0.8184% |
| Mass | 0 / 0 | +0.049850 / −0.265696 | −0.049851 / +0.265696 | −0.000013% |

Pieces in $10^{-6}$ code units. Signed share divides the sum of each class's three Im columns by the full locator Im. Component shares are in the TSV. Report-only thermodynamics constant/local split in those units is $F_{\mathrm{Im}}=+20.516263/-20.083368$, $C_{\mathrm{Im}}=+91.316161/-89.225723$, and load Im $=+0.575465/-0.608412$. The constant swap holds local potentials fixed and the local contribution is the difference to the full thermodynamics swap.

- **K0 passed.** Full $F,C,\mathrm{total}$ Im $=+2.477213701,-1.475454929,+0.655614119$ in $10^{-6}$. Absolute deviations from the brief were $2.986,0.711,1.185$ in $10^{-13}$ code units. Full metric-row Im is $-0.346144654\times10^{-6}$. Split-action relative gap $2.69\times10^{-10}$.
- **K1 passed.** The independently assembled all-TOV hybrid reproduced the native $Fx,Cu_T,Bx,Sx$ actions with zero measured relative difference.
- **K2 passed.** Full minus sum of forwards for $F$ was $(-3.50078\times10^{-10},+4.43671\times10^{-11})$ in (Re, Im) and for $C$ was $(-1.54345\times10^{-10},+1.62289\times10^{-10})$. Im fractions 0.001791% and 0.010999% leave the 20% trigger inactive. Forward minus reverse Im for EOS $F,C,$ load was $(-8.043,-28.317,-2.343)\times10^{-11}$, for metric $(-1.061,-0.843,-2.086)\times10^{-11}$.
- **K3 passed.** Self replacement gave $\lvert\delta\omega\rvert=0$.
- **K4 measured.** The TSV gives each field's max and RMS of $\lvert G-T\rvert/\max(\lvert G\rvert,\lvert T\rvert)$, the max location $s/s_{*,T}$, and max absolute difference. Joint zeros count as zero. Common wet samples number 6,400 on the donor and 1,680 on the receiver, including the centre. Product-moment stats use wet nodes with incident nonzero hat contributions. Radial-jet relative maxima occur at the centre. Angular-jet max absolute errors are below $3.3\times10^{-15}$ at 1601. Surface cut and support indices are recorded per ray. $T-G$ shifts $s_*$ by $+1.10817\times10^{-8}$ and the join by $-4.38222\times10^{-8}$ on the receiver. The relative errors of $r_e,M$ are $8.508\times10^{-8},1.663\times10^{-6}$.

## 3201 × 41 control

Fixed central energy density matched to $1.31\times10^{-13}$ relative. The 401 receiver, $\omega_G=2.4385955600132427-6.9349975165033904\times10^{-7}i$, $x,y$ and the centred denominator were held at the 1601 reference. The archived isolation guard at this $\omega_G$ measured $1.74\times10^4$ with the 3201 donor, below $10^6$. The control used the original projection, whose isolation was $8.55\times10^{11}$.

| Class | $F$ Im | $C$ Im | Metric load Im | $p_{\mathrm{eff}}$ for magnitudes $F,C,\mathrm{load}$ |
|---|---:|---:|---:|---:|
| Metric | +0.166358 | +5.058055 | +9.232351 | +3.94, +0.023, −1.09 |
| EOS response | +31.221236 | +138.108787 | +11.504016 | −6.13, −4.03, −1.35 |

Im in $10^{-6}$ code units. $p_{\mathrm{eff}}=\log_2(\lvert a_{1601}\rvert/\lvert a_{3201}\rvert)$ is a two-point estimate. All three EOS pieces reverse sign.

| K4 quantity and grid | Max relative 1601 → 3201 | RMS relative 1601 → 3201 | Max location 1601 → 3201 | $p_{\mathrm{eff}}$ max / RMS |
|---|---:|---:|---:|---:|
| $c_s^2$, donor | $1.600\times10^{-5}$ → $2.475\times10^{-3}$ | $3.640\times10^{-6}$ → $8.023\times10^{-5}$ | 0.98375 → 0.99937 | −7.27 / −4.46 |
| $c_s^2$, receiver | $1.597\times10^{-5}$ → $6.131\times10^{-4}$ | $4.389\times10^{-6}$ → $5.649\times10^{-5}$ | 0.98500 → 0.99750 | −5.26 / −3.69 |
| $\gamma$, donor | $4.834\times10^{-6}$ → $4.874\times10^{-6}$ | $3.552\times10^{-6}$ → $4.527\times10^{-6}$ | 0.82125 → 0.82062 | −0.012 / −0.350 |
| $\gamma$, receiver | $4.834\times10^{-6}$ → $4.874\times10^{-6}$ | $3.555\times10^{-6}$ → $4.528\times10^{-6}$ | 0.82000 → 0.82000 | −0.012 / −0.349 |

For $\rho,\alpha$, donor RMS relative orders are −1.43 and −1.00, receiver orders −1.38 and −0.97. The three nonzero radial-jet overall max absolute errors give donor orders $1.00$ and receiver orders $1.93$–$2.65$. Drag and its jets agree exactly. The $c_s^2$ max absolute error grew from $8.54\times10^{-7}$ to $1.89\times10^{-6}$ on both grids. Row-scaled metric rcond was $1.6783\times10^{-7}$ for all native solves.

## Replay

From `build-test/fluid_inputs/` after extracting the two evidence archives and applying the retained scratch ports:

```sh
bash with-lock.sh ./watch_rss 2.0 600 bash build-library.sh
bash with-lock.sh ./watch_rss 2.0 600 bash build-scratch.sh
bash prepare-inputs.sh
bash run-inputs.sh > logs/split.log 2>&1
bash run-inputs.sh reference > logs/control/reference-1601.log 2>&1
bash run-control.sh 4 2
ruby record-inputs.rb logs/split.log logs/control/split.log > m0_fluid_inputs.tsv
```

Baseline split 30.318 s / 1.778 GiB peak RSS. 3201 export 0.385 s / 0.101 GiB, fixed projection capture 6.147 s / 1.002 GiB, control split 18.804 s / 2.284 GiB. The library build ran 32.893 s with two compiler jobs and 0.822 GiB aggregate peak footprint. All measurements were single-threaded with zero swapout growth. [Baseline log](../../build-test/fluid_inputs/logs/split.log) · [Control log](../../build-test/fluid_inputs/logs/control/split.log) · [Harness repairs](../../build-test/fluid_inputs/logs/harness-diagnosis.txt)

Functions added — none. Reused archived `locator_probe.f90:78–105,107–277` and `replay/residual_probe.f90:201–222,346–375`. Searched `prepare_local_maps|surface_(fitted|product)_quadrature|uniform_background_enthalpy|surface_product_points|displacement_projection_column|solve_block_system|subtract_block_product` with `rg`. Production tree unchanged. Outside the measurement are the 3201 pole location, asymptotic order, spinning stars, other EOSs and any remedy.

## MDIV control

**Not angular.** At SDIV 1601, the receiver $\gamma$ max error fell by 0.186% from MDIV 41 to 81 and the donor max fell by 0.186%. The metric-class total Im fell by 0.342%, from $+12.030643$ to $+11.989515$ in $10^{-6}$ code units. The <20% gamma criterion applies. A4's >2× gamma trigger was inactive.

Both models used spherical GR, MPA1_SR, uniform rotation with $\Omega=0$, Gauss–Lobatto equilibrium angles, LMAX 10, $s_{\rm pwr}=1$, $s_{\max}=0.999999999$, radius-update tolerance $10^{-7}$ and the CI panel's shooting tolerance $10^{-5}$. At MDIV 81 the archived 41 restart supplied the regridded seed and its $H_c=0.28463780163929542$ was held fixed. The original 41 model reached that $H_c$ via the baryonic-mass shoot. Final central energy densities were $8.6622797046284025\times10^{14}$ and $8.6622797046284038\times10^{14}$ g cm⁻³. Final radius-update residuals were $1.86114\times10^{-8}$ and $4.85466\times10^{-9}$. The 81 solve used two iterations.

The redistributed 401 receiver kept its eight positive 16-point Gauss–Legendre rays, layout 2 and 45 trials. The standard quadratic tensor-product regrid samples the native 81 Gauss–Lobatto columns at those receiver angles. TOV retained its archived profile, central $H$ and 41-angle sampling. Its recorded scalar and surface values agree exactly. [Receiver sampling](../../src/perturbation/perturbation_grid_mod.f90#L705-L737) · [Regrid](../../src/core/regrid_mod.f90#L168-L202)

| MDIV | Polished Re $\omega$ | Polished Im $\omega$ | Reduced residual | Isolation |
|---:|---:|---:|---:|---:|
| 41 | 2.4385955600132427 | $-6.9349975165033904\times10^{-7}$ | $1.12\times10^{-15}$ | $8.55\times10^{11}$ |
| 81 | 2.4385955755313415 | $-6.7933411968239430\times10^{-7}$ | $2.43\times10^{-16}$ | $5.73\times10^{12}$ |

The 81 polish passed the branch and isolation checks, with kinetic overlap 1.000000 and zero radial and ray nodes. The split used the new pole, vectors and centred slope. The all-TOV hybrid matched native $Fx,Cu_T,Bx,Sx$ to measured zero. Im moved toward zero by $1.41656\times10^{-8}$ code units. The mapped TOV pole was reused.

| K4 input | 401 receiver (max / RMS / location), 41 → 81 | 1601 donor (max / RMS / location), 41 → 81 |
|---|---|---|
| $H-H_{\rm surf}$ | 9.717e−6 / 3.305e−6 / .98250 → 1.008e−5 / 3.396e−6 / .98250 | 1.047e−5 / 2.878e−6 / .99875 → 1.010e−5 / 2.924e−6 / .98375 |
| $c_s^2$ | 1.597e−5 / 4.389e−6 / .98500 → 1.667e−5 / 4.513e−6 / .98500 | 1.600e−5 / 3.640e−6 / .98375 → 1.667e−5 / 3.715e−6 / .98500 |
| Response moment | 7.625e−6 / 6.023e−6 / .97750 → 7.850e−6 / 6.204e−6 / .97750 | 7.636e−6 / 5.236e−6 / .97625 → 7.859e−6 / 5.397e−6 / .97750 |
| $\gamma$ | 4.834e−6 / 3.555e−6 / .82000 → 4.825e−6 / 3.545e−6 / .82000 | 4.834e−6 / 3.552e−6 / .82125 → 4.825e−6 / 3.542e−6 / .82125 |
| $r_e$, both grids | 8.508e−8 → 9.948e−8 | Scalar relative error |
| $M$, both grids | 1.663e−6 → 1.616e−6 | Scalar relative error |

[All paired K4 rows](../../build-test/fluid_inputs/logs/mdiv/k4-compare.tsv) give exact max, RMS and location for every measured input, plus surface coordinates and scalar errors. The main TSV appends the MDIV 81 results with prefix `mdiv81_`.

| Class | MDIV 41 Im ($F,C,$ metric load) | MDIV 81 Im ($F,C,$ metric load) |
|---|---:|---:|
| Thermodynamics | +0.432896, +2.090438, −0.032946 | +0.562697, +2.687126, −0.022573 |
| EOS response | −0.445809, −8.445893, −4.516244 | −0.581060, −9.057359, −4.573243 |
| Surface | −0.020588, −0.088073, −1.894948 | −0.014388, −0.061549, −1.836616 |
| Metric | +2.559440, +5.140593, +4.330610 | +2.561521, +5.126772, +4.301221 |
| Radius | −0.048769, +0.093015, −0.049610 | −0.057026, +0.108761, −0.058009 |
| Mass | 0, −0.265696, +0.265696 | 0, −0.258076, +0.258076 |

Pieces use $10^{-6}$ code units. The inexact-weight result predates the landed Gauss–Lobatto product weights (`230ce69`). This test varies MDIV on the landed code. [Earlier sweep](../neutral/equilibrium_mdiv_sweep.md) · [Landed weights](../../src/theory/spin_workspace_mod.f90#L98-L118)

Single-thread wall / peak RSS for the 81 donor, polish and combined K4/split were 0.457 s / 0.091 GiB, 13.027 s / 1.234 GiB, and 25.628 s / 1.805 GiB. Zero swapout growth. The archived MDIV 41 and radial-control inputs and logs retained their checksums. No new Fortran procedures. [Donor](../../build-test/fluid_inputs/logs/mdiv/81/donor.log) · [Polish](../../build-test/fluid_inputs/logs/mdiv/81/pole.log) · [Split](../../build-test/fluid_inputs/logs/mdiv/81/split.log) · [Harness repairs](../../build-test/fluid_inputs/logs/mdiv/harness-diagnosis.txt)

Outside the test are MDIV 61, a weight ablation, the origin of the remaining metric error and the effect on spinning models.

## Resolution-independent gamma difference

**Formulation or other.** Reference step error, the radius stopping rule and the tested outer cutoffs leave the wet relative `gamma` gap near 4.8e−6. Tightening the radius stop changed the gap by 0.254%. The two outer cutoffs changed it by +2.13% and −0.186%. No >2× criterion fired.

**B1.** All new GRASS donors continue the archived 1601×41 MPA1_SR sphere at fixed $H_c=0.28463780163929542$, $e_c=8.6622797046284025\times10^{14}$ g cm⁻³, LMAX 10, $s_{\rm pwr}=1$ and Gauss–Lobatto angles. The scratch rotation object exposes the radius tolerance, whose production default is 1e−7. The spherical stop tests `dif=abs(r_e_old-r_e_new)/r_e_new`, requires ≥2 iterations and has a >2000 guard. The neutral-only override and field-update test were inactive. [Stop](../../src/theory/rotation_solver_mod.f90#L46-L78) · [Cap](../../src/theory/rotation_solver_mod.f90#L164-L174) · [Radius update](../../src/theory/spin_updates_mod.f90#L60-L62)

| Donor | Radius tolerance | Iterations | Final `dif` | Polished Im |
|---|---:|---:|---:|---:|
| Archived | 1e−7 | — | 1.86114e−8 | −6.934998e−7 |
| B1 | 1e−10 | 8 | 7.36837e−11 | −6.745927e−7 |
| B1 | 1e−12 | 9 | 1.12548e−14 | −6.745685e−7 |
| B3, $s_{\max}=0.9999$ | 1e−7 | 2 | 1.34261e−8 | −7.894854e−7 |
| B3, $s_{\max}=0.9999999999$ | 1e−7 | 2 | 4.85490e−9 | −6.793410e−7 |

B1 max absolute `gamma` change from the archived restart over all native nodes was 1.503e−9 at 1e−10 and **1.494e−9** at 1e−12. All four new poles passed the same 401-receiver fundamental-branch and isolation checks. The archive gives shooting-step aggregate counts, so the archived donor row omits a final-solve count.

| 401 K4 input | Archive | B1 1e−10 | B1 1e−12 | B2 half step |
|---|---:|---:|---:|---:|
| `gamma` | 4.83354e−6 | 4.82116e−6 | 4.82126e−6 | 4.83345e−6 |
| `rho` | 2.27490e−6 | 2.34132e−6 | 2.34123e−6 | 2.27496e−6 |
| `alpha` | 2.49458e−6 | 2.56180e−6 | 2.56172e−6 | 2.49464e−6 |
| $H-H_{\rm surf}$ | 9.71701e−6 | .929499 | .932450 | 9.71561e−6 |
| $c_s^2$ | 1.59660e−5 | .929499 | .932450 | 1.59633e−5 |
| $M$ | 1.66324e−6 | 1.59937e−6 | 1.59944e−6 | 1.66323e−6 |
| $r_e$ | 8.50767e−8 | 1.04297e−7 | 1.04297e−7 | 8.50266e−8 |

Max relative differences use the existing K4 common-wet mask and denominator. The tight B1 donors admit one more radial wet node per ray at $s/s_*\simeq1$, where small denominators give the large $H-H_{\rm surf}$ and $c_s^2$ ratios. For 1e−12 the full 401 max absolute differences are 3.625e−7 and 8.627e−7, respectively. Both grids' max, RMS, location and absolute values are in [paired K4](../../build-test/fluid_inputs/logs/gamma/k4.tsv).

**B2.** Fixed RK4 with nominal $h=10^{-3}$ km (or $10^{-4}$ km at low pressure), capped at $0.25r$ and $0.04p/|p'|$. Halved $h$ after the caps, from 12,948 to 25,901 exported rows. There is no integration tolerance knob. The $p>10p_{\rm table,min}$ cutoff, EOS table and isotropic mapper were fixed. The archived GRASS donor and pole serve both comparisons. [Integrator](../../build-test/fluid_inputs/logs/gamma/half-step/model/mod_tov_tab.f90#L90-L101) · [Mapper](../../build-test/fluid_inputs/archive/qnm_m0_im_residual_evidence/replay/tov_map.f90#L29-L74)

| Baseline → half-step TOV | Relative change |
|---|---:|
| `gamma`, wet max / analytic exterior max | 1.213e−10 / 1.213e−10 |
| $M$ | 9.895e−12 |
| $r_e$ | 5.013e−11 |

**B3.** `SMAX` sets $DS={\rm SMAX}/(\mathrm{SDIV}-1)$, so the cutoff also shifts the interior nodes. For `gamma` the decaying Green kernel imposes asymptotic flatness and the exterior integral is truncated at the last node. With the same archived TOV profile the 401 max/RMS/$s/s_*$ were 4.93664e−6/3.65480e−6/.819918 at 0.9999 and 4.82457e−6/3.54515e−6/.820000 at 0.9999999999. [Grid spacing](../../tests/CI/para_panel.f90#L229) · [Grid nodes](../../src/core/grid_mod.f90#L15) · [Green kernel](../../src/theory/spin_integration_mod.f90#L359-L396)

The [20-sample radial profile](../../build-test/fluid_inputs/logs/gamma/profile.tsv) uses the archived pair materialized by B1/B2, with ten samples on each side of the surface. At the sampled scale all three profiles vary smoothly and keep one sign, `gamma` negative, `rho` positive and `alpha` negative. The absolute `gamma` difference has a broad interior maximum (2.575e−7 at sampled $s=0.275$). `rho` and `alpha` have broad interior offsets and a shoulder near the surface. All three decrease in magnitude through the sampled exterior.

Single-thread measured wall sum 68.545 s, peak RSS 1.258 GiB, zero swapout. Historical equilibrium and split runs were reused. No production changes or new Fortran procedures. Common-mode EOS or TOV mapping errors and the cause within the GRASS formulation remain unchecked. [Commands and logs](../../build-test/fluid_inputs/logs/gamma/)

**CORRECTION 2026-11-25 (dispatcher).** The sections "3201 x 41 control", "MDIV control" and the s_max rows of "Resolution-independent gamma difference" compared donors that had NOT relaxed: each was a regridded restart that met the radius-only stop (`dif = |d r_e|/r_e`, `rotation_solver_mod.f90:78`) after two iterations with the fields still those of the 1601 x 41 solution. A 3201 x 41 donor iterated to `dif` 8e-15 (18 iterations) has a gamma gap to TOV of 1.248e-6, 3.87x below 1601 (`m0_fixed_point.md`, "Full iteration from TOV"). The statements "independent of radial resolution", "not angular" and the boundary rows are withdrawn; the tolerance row at 1601 (cold-converged) stands.
