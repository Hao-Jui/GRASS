# QNM trial order and Gram conditioning

_2026-11-27 · Detached source `16162dd68790e4961f5d56bc2cadfe410ba6d2b0`_

---

## 🧮 Gram measures

[D] Write $r=\bar r$, $x=r^2$, $z=2x-1$, $t=1-x$. Let $d$ be inward distance to a regular surface with nonzero first-integral enthalpy slope. The cold tail has $q=(\Gamma_{\rm tail}-1)^{-1}$, $n,e+p\asymp d^q$, $h\to h_s>0$, and $c_s^2\asymp d$. The table uses its interpolation above the join. It affects the bounded factor multiplying the endpoint weight and can strongly affect finite-order conditioning. The geometric quadrature $dV$ includes the Jacobian, $r^2$, a finite positive metric factor, and the angular and radial quadrature weights, including compensation for the density-adapted panel rule. [EOS](../../src/core/eos_mod.f90#L510) · [Panel rule](../../src/perturbation/perturbation_grid_mod.f90#L85) · [Volume](../../src/perturbation/perturbation_grid_mod.f90#L155)

| Solver | Gram in the code | Surface multiplier and spherical centre |
|---|---|---|
| Displacement | $\int n h (u^t)^2(g_{rr}\xi_a^r\xi_b^r+g_{\theta\theta}\xi_a^\theta\xi_b^\theta)\,dV$ | $d^q$ for regular components. $g_{rr}$ is finite positive and $g_{\theta\theta}=r_{\rm physical}^2g_{rr}$. At $\ell=2k$, the higher radial and polar families have physical power $r^{\ell+1}$ and the gradient lead has power $r^{\ell-1}$. [Assembly](../../src/qnm/quasiradial/displacement_qnm_mod.f90#L279) · [Metric](../../src/perturbation/stationary_metric_mod.f90#L175) · [Trial powers](../../src/perturbation/trial_functions_mod.f90#L149) |
| Dirac | Reuses the displacement Gram for admission. The projected Dirac inertia adds a metric response. | Same centre and surface powers for the admission Gram. [Admission](../../src/qnm/quasiradial/dirac_qnm_mod.f90#L117) · [Inertia](../../src/qnm/quasiradial/dirac_qnm_mod.f90#L639) |
| IL | $\int V_a V_b\,dV$ | Geometric weight is finite positive up to the wet surface. $V\sim r^\ell$, $\ell=\lvert m\rvert+2k$. The EOS responses in the pencil are separate from this Gram. [Assembly](../../src/qnm/potential/potential_qnm_mod.f90#L719) · [Density response](../../src/qnm/potential/potential_qnm_mod.f90#L665) |
| Neutral $m\ge2$ | $\int (e+p)U_a U_b\,dV$ | $d^q$ and $U\sim r^\ell$. The code interpolates the trial jets to the projection nodes. The rotating solver supplies the discrete Gram. [Assembly](../../src/neutral/nonaxisymmetric/energy_projection_mod.f90#L67) · [Projection](../../src/neutral/nonaxisymmetric/stationary_f_mode_mod.f90#L413) |
| Rotating neutral $m=0$ | $\int n u^t [E c_s^2 b_a b_b+\widetilde\kappa\,\widehat{\delta\Omega}_a\widehat{\delta\Omega}_b],dV$, $E=h/u^t$ | Generic compression $b=O(d^{-1})$ gives $d^{q-1}$ and the angular response term gives $d^q$ off axis. At the centre, regular displacement has bounded compression, and $\widetilde\kappa\propto r^2\sin^2\theta$. The rotational response can reduce the centre power of a gradient lead. The response and derivative weights require different powers, so a single Jacobi pair does not orthogonalise this Gram. Production already whitens the weighted samples and removes directions with $\sigma\le10^{-6}\sigma_{\max}$. Track raw and retained condition and rank separately. [Weights](../../src/neutral/axisymmetric/axisymmetric_neutral_mod.f90#L213) · [Gram](../../src/neutral/axisymmetric/axisymmetric_neutral_mod.f90#L286) · [Responses](../../src/neutral/axisymmetric/axisymmetric_neutral_mod.f90#L453) · [Local coefficients](../../src/neutral/axisymmetric/axisymmetric_fluid_rows_mod.f90#L206) · [Whitening](../../src/neutral/axisymmetric/axisymmetric_neutral_mod.f90#L518) |
| Static tide and radial neutral | Nodal linear problems | No trial Gram. Tide uses an exterior match for $k_2$. [Tide](../../src/neutral/nonaxisymmetric/stationary_f_mode_mod.f90#L524) · [Radial neutral](../../src/neutral/axisymmetric/radial_neutral_mod.f90#L28) |

## 📐 Spherical conditioning

[D] For a family $r^pP_j^{(a,b)}(z)$ with physical multiplier $r^{2s}(1-r^2)^a$, the radial inner product becomes $\tfrac12 x^b(1-x)^a\,dx$ with $b=p+s+1/2$. Its squared norm is

$$h_j=\frac{\Gamma(j+a+1)\Gamma(j+b+1)}{2(2j+a+b+1)\Gamma(j+1)\Gamma(j+a+b+1)}.$$

Use $a=q$ for displacement, Dirac and nonaxisymmetric neutral, $a=0$ for IL. For physical displacement higher families the matched $b=2k+3/2$ in both components, with $s=1$ for the coordinate-polar component. The current polar $b=2k+1/2$ is one power short. The scalar families use $b=\ell+1/2$. For matched $a,b$ in an isolated family, a positive bounded residual weight $A(x)$ gives $\inf A\le\lambda(G)\le\sup A$ in the normalised basis. Angular normalisation and the tail-to-interior ratio can make the constant large. [Code recurrence](../../src/perturbation/trial_functions_mod.f90#L189) · [Jacobi norm](https://dlmf.nist.gov/18.3#T1)

[D] Let $N=j_{\max}+1$. With physical-to-basis weight ratio $\asymp t^{\delta_s}x^{\delta_c}$, $\delta_s,\delta_c\ge0$, the isolated-family condition is $\Theta(N^{2\max(\delta_s,\delta_c)})$ at fixed parameters. For the lower bound on the smallest Rayleigh quotient, strip endpoint layers of width $c/N^2$. The Jacobi evaluation kernel is $O(N^{2a+2})$ in the surface layer: use the endpoint values and $h_j\asymp 1/j$, then the finite Jacobi series bounds the off-endpoint values by a constant times the endpoint values for $j^2t=O(1)$. Thus the stripped layers carry at most a fixed fraction of any unit polynomial norm for sufficiently small $c$. The remaining weight ratio is bounded below by $c' N^{-2\max(\delta_s,\delta_c)}$, using separate centre and surface halves. For the opposite bound, set $t=\sin^2(\theta/2)$ and localise with $[\sin(M\theta/2)/(M\sin(\theta/2))]^{2h}$, a polynomial of degree $h(M-1)$ in $t$. It is bounded below for $t\lesssim M^{-2}$ and bounded above by $\min[1,(M^2t)^{-h}]$. Taking fixed $2h>a+\delta_s+1$ and $M\asymp N$ gives the surface quotient $O(N^{-2\delta_s})$. Reflection gives the centre result. The constant polynomial bounds the largest eigenvalue below, and the bounded multiplier bounds it above. For IL with $\alpha=q$, reverse the norm ratio, giving growth in the largest eigenvalue. [Jacobi finite series](https://dlmf.nist.gov/18.5.E7)

[D] The coupled gradient leads in displacement make a separate near-dependence. For $\ell=2k>0$ factor $r^{\ell-1}$ out of each physical component. Each residual is a polynomial of degree at most $j_{\max}+1$ with a prescribed constant proportional to the shared lead coefficient and the two higher families span $x\mathcal P_{j_{\max}}$. In weight $x^{\ell-1/2}(1-x)^q$, the least squared norm with value 1 at $x=0$ is $1/K_{j_{\max}+1}(0,0)$ by Cauchy–Schwarz and the reproducing polynomial. For the Jacobi weight $x^b(1-x)^a$ without the factor $1/2$,

$$K_d(0,0)=\frac{\Gamma(d+b+2)\Gamma(d+a+b+2)}{\Gamma(d+1)\Gamma(d+a+1)(b+1)\Gamma(b+1)^2}\asymp (d+1)^{2b+2}.$$

The exact expression follows by telescoping the squared endpoint values divided by their norms. This gives the $N^{4k+1}$ centre contribution to $\kappa$. For the reverse bound, control the lead coefficient by $K_{j_{\max}+1}(0,0)$ times the physical residual norm. Subtract this constant from each residual and bound the two higher-family coefficient norms by the endpoint comparison above with centre mismatch at most one. The resulting full-block condition exponent is the maximum of the lead exponent and the surface exponent. Spherical metric factors and fixed angular normalisations preserve this power. [Gradient trial](../../src/perturbation/trial_functions_mod.f90#L169) · [Reproducing kernel](https://dlmf.nist.gov/18.2.E24)

| Continuum prediction at fixed angular order | Current $\alpha=0$ | $\alpha=q$ with current $\beta$ |
|---|---:|---:|
| Spherical displacement/Dirac $k=0$ | $\Theta(N^{2q})$ | $\Theta(1)$ |
| Displacement/Dirac isolated higher polar family | $\Theta(N^{2\max(q,1)})$ | $\Theta(N^2)$ |
| Spherical displacement/Dirac full $k>0$ | $\Theta(N^{\max(2q,4k+1)})$ | $\Theta(N^{4k+1})$ |
| IL | $\Theta(1)$ | $\Theta(N^{2q})$ |
| Nonaxisymmetric neutral scalar family, hypothetical sphere | $\Theta(N^{2q})$ | $\Theta(1)$ |

[C] These are continuum scalings at fixed angular order. The finite grid, angular coupling, metric factors and EOS join can change which effect dominates at the requested $j$. With large displacement $k$, use the gradient-lead Schur complement of the measured Gram to distinguish centre near-dependence from surface conditioning. This uses the same Gram rows. A separate polar $\beta$ experiment would change the choice only if the higher polar family remains the limiting block after treating the leads.

## 🌀 Oblate support and orthonormalisation

[D] Near the equator of a regular oblate star $r_s(\mu)=1-c\mu^2+O(\mu^4)$, $c>0$. With $\delta=1-r$ and a squared angular profile leading as $\mu^{2s}$, the wet-angle integral of $(r_s-r)_+^a$ is asymptotic to $\delta^{a+s+1/2}B(s+1/2,a+1)/(2c^{s+1/2})$ on the northern half. Thus the marginal exponent is $a+1/2$ for nonzero equatorial profiles and $a+3/2$ for those vanishing linearly. Coupled angular terms, angular combinations with higher-order zeros, and off-equator support preclude one matched radial weight. The Gauss rays omit the equator. At fixed rays their maximum wet radius can be below one, so degree growth can concentrate a unit polynomial beyond the wet support and create an exponential loss. These continuum and fixed-rule limits do not predict the same asymptotic. [Ray-fitted quadrature](../../src/perturbation/perturbation_grid_mod.f90#L85)

| Option | Mathematical effect |
|---|---|
| (i) $\alpha=q$ in the existing $r$ | Same span, including gradient leads. Corrects the physical exponent on the equatorial ray for the matter-weighted Grams. A finite-order improvement on the oblate models is a measurement question. IL stays matched to $\alpha=0$ on a sphere. |
| (ii) Discrete orthonormalisation | For positive-definite $G=R^\mathsf{T}R$, set $C=R^{-1}$. Apply $C^\mathsf{T}(S,G)C$ and recover original coefficients $c=C\widetilde c$. Full rank preserves the span and generalized spectrum, as both determinants gain $\det(C)^2$. Re-form the Gram from transformed samples so the recorded defect measures the realised orthonormality. Carry constraints as $BC$ and transform the old IL nested selector $E$ as $C^{-1}E$. Return original coefficients for family weights, overlaps, node counts and neutral continuation. |
| (iii) Ray-scaled coordinate $r/r_s(\mu)$ | Changes the span, introduces $-\rho\,\partial_\theta\ln r_s$ in the angular derivative, and can break regularity at the origin even if the original $r^p$ factor is kept. A map equal to the identity near the centre can preserve that regularity. This is a trial coordinate and requires an owner ruling. |
| (iv) Weighted sample QR or SVD | Preserves the span at full rank and separates numerical loss of rank from an ill-conditioned normal matrix. If $X$ holds weighted trial samples, $G=X^\mathsf{T}X$ squares their condition. Use the existing sample SVD when the assembled Gram is too close to singular for reliable Cholesky. Report any discarded directions as a numerical span change. |

[C] A Gram congruence can improve the reduced pencil's numerical scaling. A condition near one in the transformed Gram does not recover digits already lost in assembly, so compare a physical pole on the same background and in the same span against the local sampled frequency noise. A disagreement or a change of physical identity falsifies the known-answer check. For rotating neutral $m=0$, compare only equivalent retained ranges and record the rank. The diagnosed CELL refusal precedes that solve on the existing test chain. Take one direct reproduction at the requested grid when the harness is ready, then record the refusal if it persists. Changing the frozen-H residual or the Green rule requires a separate ruling. [CELL diagnosis](../core/cell_rule_turning_point.md) · [IL family norm](../../src/qnm/potential/potential_qnm_mod.f90#L286) · [Existing SVD](../../src/neutral/axisymmetric/axisymmetric_neutral_mod.f90#L518)

## 🧪 Study sequence and checks

```mermaid
flowchart LR
    accTitle: Trial order study sequence
    accDescr: A frozen stellar background establishes basis parity before the trial-order ladder and candidate surveys.
    fixture[Frozen equilibrium and references] --> basis[Gram and common-span pole]
    basis --> ladder[Trial-order convergence]
    ladder --> survey[Candidate band surveys]
    survey --> report[Ordering and basis recommendation]
```

[M] The dispatcher ran `jacobi_radial_norm`, `jacobi_recurrence`, `radial_trial_derivative`, `endpoint_christoffel` and `oblate_marginal` serially with `wolfram_run.sh -m 6`. All five printed `PASS` and returned 0. The highest sampled tree RSS was 279 MiB. Three runs finished before the watchdog sampled RSS. The staged runner budgets 50 s per script. The dispatcher logs give exit status and RSS. The independent source and derivation audit checked the polar metric power, full displacement lead scaling, neutral response Gram and oblate limitations. [Dispatcher logs](trial_order_study_evidence.tar.zst)

[C] Next use the archive's stellar shoots, seeded searches, surveys and overlap classifiers on scratch source from the detached base. Freeze GREEN_CELL, equilibrium 801 × 41 and stop `1e-12`, QNM 801 × 8. Neutral and tide use their stationary discretisations on the same background. Use the archive's OscillationTub certificate only at matching central density or regenerate it in scratch with the matched EOS. Tide has one $k_2$ per EOS and a separate analytic N1 Newtonian limit. IL's production truncation estimate compares $(8,1)$ and $(6,1)$. Identify IL $f,p_1$ and displacement F,H1–H3 separately with their same-branch overlaps and node patterns. Preserve unmatched roots. [Equilibrium stop](../core/equilibrium_stop_cell.md) · [IL estimator](../../src/qnm/potential/potential_qnm_mod.f90#L149)

[C] Reuse search `rg -n 'radial_family|shifted_jacobi_sequence|make_trial_functions|whiten|dposv|dpotrf|dtrsm' src tests wolfram`. No Fortran or Wolfram functions added in Part A. The script identities extend the existing radial-jet check to arbitrary $\alpha$. The runner follows `wolfram/surface_basis/run_all.sh` and calls the same Formosa watchdog. The nearest numerical procedures for the next parts are the shared Jacobi recurrence, the existing `qnm_gram_condition`, and rotating neutral's weighted-sample `whiten` body. [Existing jet check](../../wolfram/verify_il_trial_jets.wls) · [Existing runner](../../wolfram/surface_basis/run_all.sh) · [Gram condition](../../src/qnm/qnm_mode_mod.f90#L223)

## Basis measurements

[M] The archived strict-stop displacement control S12 reproduced $\omega=2.438511771937747-1.940243780804\times10^{-9}i$, nodes 0/0, reduced residual $9.88\times10^{-16}$ and final equilibrium update $5.22\times10^{-13}$. It took 27.565 s for the pole and peaked at 1,379,088 KiB sampled RSS. The study ran on the shared machine with up to two MPA1 sequence jobs. All reported walls include that load. Measured jobs used one thread and a 10 GiB RSS watchdog with zero host swapouts. [Control record](../core/equilibrium_stop_cell.md)

[M] The QNM Gram ladder has 282 unwhitened rows and 282 corresponding transformed Gram measurements. Every sampled span retained full rank. The largest discrepancy between the production Gram and $X^\mathsf{T}X$ was $1.16\times10^{-14}$ relative to the largest Gram entry. The largest whitened condition was 1.0000000063, on N1 displacement $(12,4)$ with 121 columns. Its largest absolute identity defect was $1.63\times10^{-9}$. The unwhitened worst condition, $9.47\times10^{14}$, is a marginal pass against production's $10^{15}$ admission threshold. [Gram measurements](trial_order_study_gram.tsv)

| Same-span case | $\kappa_2(G)$ at $\alpha=0$ | $\kappa_2(G)$ at $\alpha=q$ |
|---|---:|---:|
| MPA1 sphere displacement or Dirac $(12,0)$ | 323.8 | 2.056 |
| SLy sphere displacement or Dirac $(12,0)$ | 1344 | 6.148 |
| MPA1 sphere displacement $(12,3)$ | $3.16\times10^{10}$ | $4.30\times10^{10}$ |
| SLy sphere displacement $(12,3)$ | $4.77\times10^{10}$ | $1.61\times10^{10}$ |
| MPA1 $\chi=0.10$ displacement $(12,4)$ | $2.27\times10^{12}$ | $2.61\times10^{12}$ |
| MPA1 $\chi=0.50$ displacement $(12,4)$ | $4.61\times10^{13}$ | $1.36\times10^{12}$ |
| N1 axis 0.80 displacement $(12,4)$ | $9.47\times10^{14}$ | $1.85\times10^{13}$ |
| MPA1 sphere IL $(12,3)$ | 81.75 | 27,925 |
| MPA1 $\chi=0.10$ IL $(12,3)$ | 218.5 | 11,514 |
| MPA1 $\chi=0.50$ IL $(12,3)$ | $7.05\times10^{10}$ | $1.65\times10^{10}$ |

[M] The MPA1 $\chi=0.50$ and N1 displacement $(12,4)$ profiles agree to overlaps above 0.999999995 across the same-space controls. Nevertheless, the native and postassembly-transformed poles differ by up to $1.06\times10^{-7}$ and $8.54\times10^{-7}$ relative, respectively. The largest five-point spectral floor was $3.97\times10^{-9}$ on MPA1 and $2.19\times10^{-8}$ on N1. The postassembly congruence also moved the stock pole on unchanged trial samples. This discriminates pencil roundoff from a change of span or profile. A reduced residual near machine precision certified each computed pencil and missed the discrepancy across bases. [QZ](../../src/qnm/qnm_mode_mod.f90#L298) · [Floor stencil](../../src/qnm/qnm_mode_mod.f90#L2155)

[M] The diagnosed retry reused the full-rank weighted sample SVD before assembling the displacement stress and projection. Both bases used the same local seed on each star. The archived gate is $d=|\omega_q-\omega_0|/|\omega_0|\le4\max(f_0,f_q)$ on the newly sampled spectral floors. The retry reduced both the gap and the floors. [Archived gate](m0_jacobi_alpha.md#L59) · [Parity TSV](trial_order_study_parity.tsv)

| Rotating displacement $(12,4)$ | Relative pole gap | Retry floors at $\alpha=0,q$ | Ratio to prior gate | Disposition |
|---|---:|---:|---:|---|
| MPA1 $\chi=0.50$ | $1.2300\times10^{-13}$ | $9.4190\times10^{-14}$, $1.0553\times10^{-13}$ | 0.2914 | Pass |
| N1 axis 0.80 | $4.5664\times10^{-13}$ | $1.6076\times10^{-14}$, $1.4622\times10^{-14}$ | 7.1013 | Recorded |

[M] The MPA1 retry pole is near $2.3114873944+0.0040595528i$. Its counts changed from 1/4 to 0/2 relative to the stock pencil, with interior overlap above 0.999999999996. The code counts signs of the real profile after coefficient-based QZ normalisation, which can change the phase convention. The retry F identification remains unresolved. The N1 pole is near $0.6053976094+0.0000035181i$, with overlap 0.9999999999999998 and counts 2/7 in both bases. The four retry jobs took 35.06–42.61 s, with a maximum sampled RSS of 1,923,184 KiB and zero host swapouts. Both stars' retry Gram conditions were within $6.3\times10^{-9}$ of one. [Node counter](../../src/qnm/quasiradial/displacement_qnm_mod.f90#L1274)

[M] The other displacement and both Dirac sets agreed to at most $2.26\times10^{-13}$ relative. IL agreed across the two raw bases and postassembly whitening to $5.38\times10^{-13}$ or better on MPA1 and SLy, and $8.07\times10^{-11}$ on rotating N1. The counterrotating real seed was refused in the inertial hull. One common complex seed across bases gave $2.012663699607+0.007533906690i$ to $1.08\times10^{-13}$ relative. These are relative gaps where a local floor is absent from the TSV. The N1 IL floor job was interrupted at the stop. [Inertial admission](../../src/qnm/potential/potential_closure_mod.f90#L218)

[M] The fixed-axis nonaxisymmetric neutral checks cover 16 spans with 32 native rows and four preassembly $(7,5)$ replays. All retained full rank. $\alpha=q$ reduced the native Gram condition by factors of 11.1–67.3. For N1 $m=2$ at $(7,5)$ it moved from $3.02\times10^{11}$ to $1.48\times10^{10}$. The largest realised whitened condition was 1.000000000229. Across the four $(7,5)$ common-span triplets, the largest absolute projected eigenvalue difference was $8.94\times10^{-11}$. The smallest seed overlap was 0.9808. Walls were 13.57–56.66 s, peak sampled RSS 1,683,184 KiB, and new swapouts zero. [Neutral Gram TSV](trial_order_study_neutral_gram.tsv)

[M] At N1 axis 0.80 and $(12,4)$, the native Gram conditions were $9.4698259\times10^{14}$ for $\alpha=0$ and $1.8463507\times10^{13}$ for $\alpha=q$. The preassembly SVD gave 1.0000000062966 and 1.0000000013171. The relative pole gap $4.5664\times10^{-13}$ corresponds to an absolute Im gap of $1.55\times10^{-15}$. The native condition near the admission cutoff explains the sensitivity of basis formation. The owner recorded the gap and withdrew the four-floor classification for this row.

## Scratch procedure reuse

Search src, tests and the extracted archives with rg -n -i and the expressions lgamma, log_gamma, loggamma, qnm_gram_condition, whiten, evaluate_survey_trial, count_radial_nodes, candidate_snapshot, mode_overlap and displacement_columns. The procedures below are in the archived scratch recipes. Production and test source remained at the detached base.

| Scratch procedure | Nearest existing body and reuse |
|---|---|
| study_lgamma | The shared norm in shifted_jacobi_sequence at trial_functions_mod.f90:189 only needed elementary arithmetic at $\alpha=0$. The general norm calls C lgamma through a Fortran 2003 interface. |
| gram_diagnostics, whiten | qnm_gram_condition at qnm_mode_mod.f90:223 gives the raw condition. The driver reuses it and reports sample rank and the transformed defect. It lifts the existing whiten from axisymmetric_neutral_mod.f90:518 with a caller-specified rank tolerance. |
| write_profile, write_overlap_samples, displacement_columns, displacement_identity | Reuse the profile reconstruction and family ordering in archived mpa1/overtone_roots.f90:76 and its vector records, with the stock displacement node counter at displacement_qnm_mod.f90:1274. The file adapters retain inputs for cross-run comparisons. |
| displacement_overlap_samples, complex_overlap | Split the weighted physical profile evaluation and overlap from archive mpa1/displacement_replay.f90:240 to compare separate trial orders on common samples. The Ruby profiles and overlap read and compare the serialised files. |
| floor_evaluate, nested_qnm_estimate | The probe adapts evaluate_survey_trial at displacement_qnm_mod.f90:1633 to the displacement, Dirac and IL driver routes. The nested IL estimator moves the existing body from potential_qnm_mod.f90:149 so the reduced subspace can be supplied explicitly. |
| neutral_at_axis | Uses the stationary solver and suite fixture candidate_snapshot at tests/neutral/physical_f_mode_driver.f90:117 to sample one frozen axis. The neutral root search is in neutral_constraint_mod.f90:69. |
| orthonormalize_potential_trials, orthonormalize_stationary_trials | Reuse weighted-sample `whiten` from axisymmetric_neutral_mod.f90:518. The new adapters apply the transform to their respective trial jets before assembly. IL preserves the nested selector from potential_qnm_mod.f90:131. Neutral uses the interpolated samples from stationary_f_mode_mod.f90:413. |
| potential_overlap_samples | Factors the existing weighted IL overlap diagnostic through the same sample format used by displacement, with scalar values from potential_qnm_mod.f90:719. |
| measurement, make_case, replace, substitute, edit | Case generation and scratch source rewrite adapters follow the census archive's dispatch.rb and instrument.rb. They emit namelists or apply checked text replacements. |
| cleanup, swapouts | The process watcher extends the archived `locked-run.sh` cleanup and host swap counter to the monitored solver PID tree. |

## Trial-order controls at the stop

[M] Seven stock-order pole cases finished before the stop. The counterrotating MPA1 $\chi=0.50$ IL control was interrupted during setup. The TSVs include each returned pole, reduced residual, node diagnostics, process wall and peak RSS. Stock-order baselines alone cannot show trial-order convergence. [Pole measurements](trial_order_study_poles.tsv) · [Identity checks](trial_order_study_identities.tsv)

| Sphere and solver, $(8,0)$ | F relative Re error | F Im | H1 relative Re error | H2 relative Re error | H3 relative Re error | Wall (s) | Peak (KiB) |
|---|---:|---:|---:|---:|---:|---:|---:|
| MPA1 displacement | $2.3183\times10^{-6}$ | $-1.9405\times10^{-9}$ | $4.2345\times10^{-5}$ | $3.5994\times10^{-4}$ | $1.8667\times10^{-3}$ | 108.62 | 816,928 |
| MPA1 Dirac | $2.3651\times10^{-6}$ | 0 | $4.2364\times10^{-5}$ | $3.5989\times10^{-4}$ | $1.8654\times10^{-3}$ | 1.94 | 72,960 |
| SLy displacement | $1.5772\times10^{-6}$ | $+1.8743\times10^{-9}$ | $1.3511\times10^{-5}$ | $6.9191\times10^{-5}$ | $3.6642\times10^{-4}$ | 101.06 | 817,920 |
| SLy Dirac | $1.7440\times10^{-6}$ | 0 | $1.2986\times10^{-5}$ | $7.1762\times10^{-5}$ | $3.4981\times10^{-4}$ | 2.00 | 72,224 |

[M] The fixed-density MPA1 replay reproduced the archived OscillationTub F frequency within $1.2\times10^{-8}$ relative. The error table uses the archived half-step reference. The SLy replay produced a nonfinite terminal TOV row with the extended tail. The scratch table cut at the archived MPA1 pressure threshold yielded a finite $1.988181\,M_\odot$ sphere and F at 1827.032104 Hz. The SLy errors use that finite-cutoff reference. The replay recipes, logs and pulse tables are in the evidence archive. [Evidence](trial_order_study_evidence.tar.zst)

[M] The stock MPA1 spherical F Re gap divides into a measured order shift and the remaining offset to the certificate. For displacement, $(8,0)$ exceeds the largest matched trial result by $1.717\times10^{-6}$ and the latter exceeds OscillationTub by $6.02\times10^{-7}$. For Dirac the two terms are $1.715\times10^{-6}$ and $6.50\times10^{-7}$. All terms here use the OscillationTub denominator. The stock trial shift alone exceeds the $10^{-7}$ self-convergence bar by about 17 times. The remaining terms are below the certificate's estimated $10^{-6}$ accuracy and also include any GRASS finite-grid offset. [Order and certificate differences](trial_order_study_stock_re.tsv)

[M] On the matched MPA1 sphere, displacement $(12,0)$ and $(12,3)$ agree within $2.63\times10^{-13}$ relative in Re and $2.63\times10^{-13}$ absolute in Im over F and H1–H3. Their spherical F Im remains about $-1.81\times10^{-9}$ against zero. Raising Dirac $(10,0)$ to $(12,0)$ moves F Re by $7.59\times10^{-8}$ and H3 Re by $1.75\times10^{-4}$ relative. The H3 difference exceeds the order bar. The largest Dirac order remains the reference for the measured ladder.

[M] At $(5,2)$ on MPA1 $\chi=0.50$, the F seed returned a nodeless, degree-zero pole at $2.3179687069+1.1135975\times10^{-4}i$. All three H seeds failed the identity check at this order. On N1 axis 0.80 the F and H1 seeds met the node and degree checks, while H2 and H3 had degree two. There was no second rotating trial order to corroborate the provisional identities. The process walls were 124.98 s (MPA1) and 107.83 s (N1), with sampled peaks of 1,044,128 and 1,044,928 KiB.

[M] MPA1 $\chi=0.50$, $m=+2$ IL at $(8,1)$ returned node-consistent $f$ and $p_1$ candidates at $0.2346756628+8.2664\times10^{-8}i$ and $3.1258798774+3.9183\times10^{-6}i$. Its printed $(8,1)\rightarrow(6,1)$ corrections were $3.3688\times10^{-9}-4.6603\times10^{-15}i$ and $1.1694\times10^{-5}+2.3932\times10^{-9}i$. Process wall was 40.49 s, peak sampled RSS 1,430,608 KiB. The case labels distinguish node-consistent poles from verified continuation. [Identity checks](trial_order_study_identities.tsv)

[M] The preassembly $(8,1)$ IL Gram at $\chi=0.50$ gave 1.0000000000000049 and reproduced the stock $f,p_1$ poles with the original node counts and degree. The matched $(6,1)-(8,1)$ Re shifts were $3.3688063\times10^{-9}$ and $1.1694225\times10^{-5}$. The estimates differed by $3.93\times10^{-14}$ and $1.68\times10^{-11}$ in Re and by $9.61\times10^{-17}$ and $1.00\times10^{-12}$ in Im. Both overlaps exceeded 0.9999998. [IL truncation comparisons](trial_order_study_truncation.tsv)

## Tide and neutral points

[M] The static exterior match gives $k_2$ of 0.07389074126 (N1), 0.08303998814 (MPA1) and 0.03031425866 (SLy). Relative offsets against the corresponding TOV integrations are $1.19\times10^{-4}$, $5.74\times10^{-5}$ and $6.31\times10^{-6}$. Two extraction radii agree within $3.57\times10^{-11}$ absolute in all three cases. The separate near-Newtonian N1 TOV check at $\bar\epsilon=10^{-6}$ gives $k_2(y)=0.2598513842$ versus $(15/\pi^2-1)/2=0.2599088773$. [Static tide](../../src/neutral/nonaxisymmetric/stationary_f_mode_mod.f90#L477) · [Tide TSV](trial_order_study_tide.tsv)

[M] The rotating neutral $m=0$ fixture first refused the scratch panel's background refinement of three. Refinement one put the background and differentiated fields on the same 801 × 41 grid. The first off-equilibrium residual then produced the archived refusal, “cell Green rule: first integral disagrees with the enthalpy,” before the trial Gram or neutral point. [Grid guard](../../src/neutral/axisymmetric/axisymmetric_neutral_mod.f90#L125) · [CELL diagnosis](../core/cell_rule_turning_point.md)

[C] The nonaxisymmetric ladder measures the projected crossing at each order. Grade the absolute axis-ratio offset to the largest successful order at the same Green rule. Retain $T/W$ and the production continuity comparison. The production point-enrichment check is a separate acceptance step. [Acceptance](../../src/neutral/neutral_constraint_mod.f90#L239)

[M] All 16 nonaxisymmetric crossings completed under GREEN_CELL. N1 used the suite's fixed central density and MPA1 used fixed $M_b=2\,M_\odot$. The MPA1 $m=2$ start used the archived seed and the $m=3$ start used axis 0.81 for the same mass target. No matching archived MPA1 $m=3$ point was found. The minimum overlap with the seed profile was 0.9933. All 250 bracket evaluations had equilibrium updates below $10^{-12}$.

| Benchmark | $(3,1)$ axis | $(5,2)$ axis | $(7,3)$ axis | $(7,5)$ axis | $(5,2)$ offset | $(5,2)$ continuity |
|---|---:|---:|---:|---:|---:|---:|
| N1 $m=2$ | 0.7080611657 | 0.7082202671 | 0.7082313186 | 0.7082314476 | $1.12\times10^{-5}$ | 0.01937 |
| N1 $m=3$ | 0.8114122672 | 0.8114194442 | 0.8114196292 | 0.8114196297 | $1.86\times10^{-7}$ | 0.00499 |
| MPA1 $m=2$ | 0.7427082162 | 0.7427192749 | 0.7427208739 | 0.7427209173 | $1.64\times10^{-6}$ | 0.00180 |
| MPA1 $m=3$ | 0.8147845495 | 0.8147854056 | 0.8147858980 | 0.8147859065 | $5.01\times10^{-7}$ | 0.00171 |

[M] At $(3,1)$ the largest axis offset was $1.70\times10^{-4}$ on N1 $m=2$. Its continuity defect of 0.06303 exceeds the 0.05 guard. The other three $(3,1)$ points pass both comparisons. At $(5,2)$ the largest $T/W$ offset is $2.23\times10^{-6}$. Across all orders the maximum whitened Gram condition was 1.000000000126 and the greatest sampled peak was 1,715,216 KiB. All runs had zero new swapouts. [Neutral points, residuals and costs](trial_order_study_neutral_points.tsv)

## Trial-order ladder

[M] All displacement orders at MPA1 $\chi=0.10$ recover F and H1–H3 with the node, native-degree and overlap checks. At $(10,2)$ the F Re and Im gaps are $8.42\times10^{-8}$ and $9.19\times10^{-11}$ against $(12,4)$, but the H3 Re gap is $1.72\times10^{-4}$. The H3 gap changes by at most $8.01\times10^{-8}$ when raising $k$ to 3 or 4 at $j=10$. At $(12,2)$ the H3 Re gap is $8.41\times10^{-8}$.

[M] At MPA1 $\chi=0.50$, degree zero and 0/0 nodes identify F at $(5,2)$ and $(12,2)$ with mutual overlap 0.99994. Their Im gap is $1.75\times10^{-4}$. The $(12,4)$ F-seeded pole at $2.3114873944+0.0040595528i$ has degree two and 0/2 nodes. The reduced residual of that pole is $1.21\times10^{-16}$. A small reduced residual alone leaves the identity unresolved.

[M] For spherical IL, $(10,1)$ is the lowest-dimensional trial set meeting the report bars. Its relative Re gaps are $8.84\times10^{-10}$ for $f$ and $2.84\times10^{-8}$ for $p_1$, with $|\Delta\operatorname{Im}\omega_f|=1.51\times10^{-12}$. The stock order $(8,1)$ gives a $p_1$ Re gap of $5.60\times10^{-7}$. At $j=12$ the Re gaps across $k=1,2,3$ are below $6.2\times10^{-14}$ for both modes, consistent with the spherical angular decoupling.

[M] The $\chi=0.10$ IL ladder also first meets the Re and $f$ Im bars at $(10,1)$. The $p_1$ Re gap falls from $6.18\times10^{-7}$ at $(8,1)$ to $3.72\times10^{-8}$. The $f$ Im gap at $(10,1)$ is $1.11\times10^{-12}$.

[M] All 117 preassembly QNM cases completed: 61 displacement, 8 Dirac and 48 IL. There was one distinct printed equilibrium state per star across the order ladders. Maximum process walls were 204.60, 2.55 and 63.41 s, and maximum sampled RSS was 1,931,520, 172,960 and 2,102,448 KiB, respectively. Host swapout deltas were zero. [Poles, residuals and costs](trial_order_study_poles.tsv) · [Identities and order gaps](trial_order_study_identities.tsv)

[M] On SLy, displacement $(12,0)$ gives F Im $+5.25\times10^{-10}$ and F Re within $1.19\times10^{-13}$ relative of $(12,3)$. The $(10,0)$ F Re gaps are $4.37\times10^{-7}$ for displacement and $4.41\times10^{-7}$ for Dirac against their largest orders. The latter moves H3 by $6.67\times10^{-5}$. Both spheres resolve all four Dirac nodes at $j=12$.

[M] No seeded H pole at MPA1 $\chi=0.50$ passed the displacement node and degree checks in the 15 tested orders. The largest identified F space by dimension is $(10,3)$. Relative to it, $(12,2)$ moves F Re by $1.55\times10^{-5}$ and Im by $1.39\times10^{-5}$. On N1 axis 0.80, 3 of 15 orders identify F and 9 identify H1. All seeded H2 and H3 identities remain unresolved.

[M] All positive- and negative-$m$ IL ladder poles passed the node, degree and overlap checks. At $\chi=0.50$ the $(10,3)$ gaps against $(12,3)$ for $m=+2$ are $5.20\times10^{-5}$ in $f$ Re, $2.05\times10^{-10}$ in $f$ Im, $1.08\times10^{-5}$ in $p_1$ Re and $2.65\times10^{-7}$ in $p_1$ Im. For $m=-2$, $(12,2)$ differs from $(12,3)$ by $4.45\times10^{-6}$ in relative Re and $6.54\times10^{-7}$ in absolute Im. No lower order met both $m=-2$ bars. Across seven matched $(8,1)\to(6,1)$ shifts, the largest estimate defects are $3.62\times10^{-11}$ in Re and $4.98\times10^{-11}$ in Im. [Truncation estimates](trial_order_study_truncation.tsv)

## Candidate surveys

[C] The owner resumed Parts C–E with full-rank preassembly SVD. Spherical monopoles use $\alpha=q$ and the spherical IL Gram uses $\alpha=0$. The oblate cases keep the original radial coordinate. Judge Re by the signed difference to the largest admissible branch-matched trial set. Report the OscillationTub gap alongside it because the 1D reference converges to about $10^{-6}$ relative. Keep rotating neutral $m=0$ unresolved under GREEN_CELL. The $m=2,3$ stationary ladders may use labelled GREEN_NODAL rows when CELL refuses. The measured candidate surveys determine the production ordering and cost.

[C] Rank complete ladders by smallest dimension among orders meeting every applicable report bar. When no order meets them, compare the numbers of unresolved identities, exceeded bars and ungraded bars, then the worst error relative to its bar. The reference order is ungraded in its own channels. Fallbacks use the worst measured whitened Gram condition across the corresponding backgrounds, with the native condition as the next key. Two spherical and two rotating primary candidates per solver give 12 runs over the three MPA1 stars. IL surveys use $m=+2$. The seeded counterrotating ladder supplies the $m=-2$ check.

[C] Each candidate runs the direct survey adapter over $[300,15000]$ Hz. Assign identities by node count, frequency proximity and normalised complex overlap against an identified seeded mode on the same frozen star. IL also checks the survey root's dominant degree. A fallback set can match a reference of another order on the same samples. The root list retains unassigned roots.

| Solver | MPA1 spin | Candidate | Selected | Certified | Identified | Survey wall (s) | Sampled peak (GiB) |
|---|---|---|---|---:|---|---:|---:|
| Displacement | Sphere | 1 | $(12,0)$ | 4 | F, H1–H3 | 37.30 | 1.215 |
| Displacement | Sphere | 2 | $(12,3)$ | 14 | F, H1–H3 | 253.84 | 2.767 |
| Displacement | 0.10 | 1 | $(10,3)$ | 16 | F, H1–H3 | 153.20 | 2.671 |
| Displacement | 0.10 | 2 | $(12,2)$ | 12 | F, H1–H3 | 112.64 | 2.390 |
| Displacement | 0.50 | 1 | $(10,3)$ | 50 | F | 225.31 | 2.671 |
| Displacement | 0.50 | 2 | $(12,2)$ | 41 | F | 180.00 | 2.384 |
| IL | Sphere | 1 | $(10,1)$ | 7 | $f,p_1$ | 59.39 | 1.576 |
| IL | Sphere | 2 | $(12,1)$ | 7 | $f,p_1$ | 66.27 | 1.683 |
| IL | 0.10 | 1 | $(12,3)$ | 13 | $f,p_1$ | 127.92 | 2.349 |
| IL | 0.10 | 2 | $(10,3)$ | 13 | $f,p_1$ | 127.39 | 2.153 |
| IL | 0.50 | 1 | $(12,3)$ | 20 | $f,p_1$ | 215.27 | 2.366 |
| IL | 0.50 | 2 | $(10,3)$ | 20 | $f,p_1$ | 236.14 | 2.161 |

[M] All 12 serial surveys returned status 0, selected their first trial set, and certified 217 roots in band. There were zero incomplete windows and no new swapouts. Selected whitened Gram conditions were at most 1.000000000151. At $\chi=0.50$ the two IL $f$ roots were at 305.107 and 305.123 Hz. The displacement H identities remain unresolved there. Walls include the co-running calculations. [Candidate orderings](trial_order_study_candidates.tsv) · [Ladder ranking](trial_order_study_candidate_rank.tsv) · [Survey costs and selected Gram](trial_order_study_survey_summary.tsv) · [Every certified root](trial_order_study_survey_roots.tsv) · [Incomplete windows](trial_order_study_survey_windows.tsv)

## Recommended trial tables

| Path | Preferred then fallbacks | Decision |
|---|---|---|
| Spherical $m=0$ displacement | $(12,0),(8,0)$ | Provisional for F Im on MPA1. $(12,0)$ and $(12,3)$ agree for the four radial modes. The survey costs 37.30 versus 253.84 s. |
| Rotating $m=0$ displacement | $(12,2),(5,2),(6,2)$ | At $\chi=0.10$, H3 passes at $8.41\times10^{-8}$ and the survey is 26.5% faster than $(10,3)$. At $\chi=0.50$ the measured F Im order gap is $1.39\times10^{-5}$ and H1–H3 remain unresolved. Provisional at high spin. |
| Spherical Dirac | $(12,0),(8,0)$ | Both spheres identify four radial modes. On MPA1 $(10,0)$ misses H3 Re at $1.75\times10^{-4}$. On SLy its F Re gap is $4.41\times10^{-7}$. The largest order is provisional; $(8,0)$ has the lowest measured worst whitened Gram among the fallbacks across the two spheres at $\alpha=q$. |
| Spherical IL | $(10,1),(6,2)$ | Lowest DOF meeting the bars. Seven roots and both targets in 59.39 s versus 66.27 s at $(12,1)$. |
| Rotating IL | $(12,3),(6,1),(8,1)$ | Provisional. $(10,1)$ meets the bars at $\chi=0.10$ but $(10,3)$ still misses high-spin $f,p_1$ Re by $5.20\times10^{-5}$ and $1.08\times10^{-5}$. $(12,3)$ identifies both targets at both spins; its high-spin survey is 8.8% faster than $(10,3)$. |
| Nonaxisymmetric neutral | $(5,2)$ | Smallest common setting below both bars. Its worst axis offset is $1.12\times10^{-5}$ and continuity defect is 0.01937. The $m=3$ points and MPA1 $m=2$ also pass at $(3,1)$. |
| Static tide | Nodal | The single $k_2$ per model is compared with its TOV value. |

[M] Archived displacement surveys with the stock first orders took 34.48, 68.44 and 171.07 s on the MPA1 sphere, 0.10 and 0.50, respectively. The candidate walls are 1.08, 1.65 and 1.05 times those, with a different lower band edge and equilibrium donor. In the same-grid seeded runs, spherical Dirac $(8,0)\to(12,0)$ costs 1.94→2.08 s on MPA1 and 2.00→2.55 s on SLy. IL $(8,1)\to(10,1)$ on the sphere costs 36.33→40.76 s. At $\chi=0.50$ $(8,1)\to(12,3)$ costs 40.49→60.37 s and 1.36→1.82 GiB sampled RSS. These are single paired measurements under shared load. [Stock displacement evidence](qnm_roots_spin_mpa1_evidence.tar.zst) · [Seeded costs](trial_order_study_poles.tsv)

[M] The neutral $(3,1)\to(5,2)$ bracket costs 296.20→492.27 s on N1 $m=2$ and 451.60→676.18 s on MPA1 $m=2$. Sampled peaks increase by at most 26,832 KiB across the four paired orders. [Neutral costs](trial_order_study_neutral_points.tsv)

[C] Use full-rank preassembly weighted SVD. For the matter-weighted monopole and neutral trials use $\alpha=q$ in the existing coordinate. At the rotating displacement primary $(12,2)$ the maximum raw Gram over three measured stars drops from $2.15\times10^{11}$ to $3.51\times10^9$. IL spherical uses $\alpha=0$. At the rotating IL primary $(12,3)$ the largest raw Gram drops from $2.12\times10^{11}$ to $3.08\times10^{10}$ with $\alpha=q$, so choose it as a finite-order preconditioner there. The low-spin surveys used $\alpha=0$. The Gram TSV gives both conditions. The oblate radial exponent is angular-profile dependent. SVD orthonormalises the combined discrete Gram with its actual weights on all sampled rays and preserves the trial span.

[M] The two IL surveys at $\chi=0.50$ each found 20 roots. Nearest complex-frequency matching uses 18 distinct counterparts, with a maximum relative gap of $2.93\times10^{-2}$. The only physical identities claimed are the verified $f,p_1$ pair. The printed equilibrium state is identical across all four surveys at each spin.

[C] The scratch implementation is `replay/resumed_scratch.patch` in the evidence, with run recipes and procedure origins above. A trial-coordinate deformation changes the span and awaits a separate ruling. [Scratch diff and replay](trial_order_study_evidence.tar.zst)

[C] On landing, move spherical displacement selector assertions from $(8,0)$ to $(12,0)$ and the equality-cutoff fallback from $(5,0)$ to $(8,0)$. The refusal mock must target the actual first order. The spherical Dirac direct/dispatch equality test must use $(12,0)$ on both paths. Retain the dedicated IL $(8,1)\to(6,1)$ estimator fixture because the estimator selects this nested pair; a new primary does not print that estimate. Production-selected IL metadata would report the new primary. Update neutral point metadata and its continuation seed with any order change. [Displacement pins](../../tests/qnm/test_qnm_band_survey.f90#L95) · [Dirac pin](../../tests/qnm/test_dirac_qnm.f90#L133) · [IL estimator pin](../../tests/qnm/test_potential_qnm.f90#L515) · [Neutral metadata](../../src/neutral/neutral_constraint_mod.f90#L157)

[C] The production acceptance suite with the proposed tables, neutral's separate point enrichment, rotating Dirac convergence, and the local N1 IL noise floor remain unchecked. Rotating $m=0$ neutral remains unresolved under GREEN_CELL. No extension of the high-spin QNM order or grid was used to turn the reference orders into an external convergence certificate.
