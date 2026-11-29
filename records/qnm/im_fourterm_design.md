# Low-spin damping of the m = 0 quasi-radial F mode

[C] Resolve gravitational-wave damping from the **complex pole** of one full-metric rotating solver for MPA1_SR. The physical quadrupole starts at $O(\Omega^2)$ in amplitude and $O(\Omega^4)$ in width. The published native widths at $\chi=0,.025,.05,.10$ are −0.0025/−0.0104/−0.0009/+0.2226 mHz. A real spherical pole is a consistency check that Dirac already passes. [Spin sequence](qnm_f_spin_mpa1_v2.md)
_2026-11-28 · GRASS cb4f055 · below, signed Im and Im work are in $10^{-9}$ code units unless indicated._

## Step 0. What the grid exchanges measure

[M] One archived F1 harness on 639defd, with the same exact-Green MPA1_SR equilibrium policy per spin. Freeze the 401 × 41 GREEN_CELL donor with final radius update below $10^{-12}$, use eight rays and all (8,3) trials, and refine the receiver and its weak quadrature. Sphere central energy density $8.6622797046284025\times10^{14}$ g/cm³. The spherical 401 → 801 replay reproduces fine Im −0.649952570 and normalisation +96.914100. The 201 receiver gives a nodeless F pole with reduced residual $1.41\times10^{-16}$.

| [M] Sphere work | 201 → 401 | 401 → 801 | 801 → 1601 | Successive signed ratios | Orders in $h$ |
| --- | ---: | ---: | ---: | ---: | ---: |
| Normalisation | +567.068469 | +96.914100 | +12.331149 | 5.851 / 7.859 | 2.549 / 2.974 |
| Deposition | −21.753844 | −24.312931 | −6.156990 | 0.895 / 3.949 | −0.160 / 1.981 |
| Other metric terms | −80.105636 | −22.797418 | −3.320561 | 3.514 / 6.866 | 1.813 / 2.779 |
| Weak return | −1103.398500 | −43.500420 | −1.324885 | 25.365 / 32.833 | 4.665 / 5.037 |
| Adjoint total | −638.189511 | +6.303330 | +1.528713 | −101.246 / 4.123 | 6.662 / 2.044 |
| Polished shift | −638.358066 | +6.303442 | +1.530090 | | |
| Adjoint minus polish | +0.168555 | −0.000111 | −0.001377 | | |
| Polished fine Im | −6.953328 | −0.649953 | +0.880124 | | |

[M] Fixed quadrature lapse-slope work is −1095.099/−41.228/−1.185. Changed lapse quadrature adds +3.466/−1.023/−0.121, and direct fluid/Gram work is +3.682/+0.877/−0.200. The join depth grows from 1.025 to 2.051 to 4.101 coarse cells. Across three neighbouring join cells in the last exchange the lapse work is +4.344/−17.067/+14.365. The high ratio is for a signed residual of slopes, with different cut phases.
[M] The donor, rays, trial span and exterior rule are fixed. Join and surface move by at most $2.3\times10^{-16}$ in $s$ per exchange. Repeating 801 → 1601 with the 801 × 41 donor gives −2.175246 → −0.650127, polished shift +1.525119 and closure −0.000764. The donor swap moves Im by −1.525280 at receiver 801 and −1.530250 at 1601. At 1601 it moves the remainder through zero.
[D] Coarse Im = fine Im − adjoint total + closure. This accounts for native −6.953394 and −2.175246 with their measured fine remainders. The two −0.65 values coincide because the +1.530090 receiver step and −1.530250 donor step nearly cancel. The exchanges give an accounting conditional on the fine pole, with its angular, trial, donor and exterior errors still present.
[D] Complete centred hats give $D_2u=\Pi[u'']$ and $[D_2,s]=2D_1$. Carrier derivatives cancel in the shared **linear Taylor term** only. Their higher derivatives, truncated support and the complex adjoint remain. The $-h^2B_2$ moment gives conditional $h^{q+2}$ at an isolated tail and $h^4B_4/12$ times a slope jump at a knot with smooth dual and complete support. Deposition has a conditional $-h^2 B_2/2$ kink coefficient. Here $q=1.25$.
[C] The four-way cancellation survives. The earlier normalisation-only ranking covers an individual increment. The aggregate data establish neither of Neon's normalisation powers. The last deposition ratio agrees with order two, the first does not. The weak term also contains direct fluid work. The full native-to-zero corrections would include +0.649953 and +0.650127 from the fine remainders. The four increments leave the remaining defects in round 3 unresolved. [Neon derivation](neon_im_source_verification.md) · [Earlier attempts](im_deciding_runs.md)

| [M] 401 → 801 rotating work | $\chi=.025$ | $\chi=.05$ | $\chi=.10$ | Signed ratio and order in $\Omega$, .025 → .10 |
| --- | ---: | ---: | ---: | ---: |
| Normalisation | +135.51597 | +213.01243 | +85.05510 | +0.628, −0.337 |
| Deposition | −27.86271 | −27.49957 | −31.88655 | +1.144, +0.098 |
| Other metric terms | −30.33828 | −51.86291 | −19.45048 | +0.641, −0.322 |
| Weak return | −69.81805 | −59.45905 | −36.03791 | +0.516, −0.479 |
| Adjoint total | +7.496919 | +74.190897 | −2.319825 | −0.309, −0.849 |
| Higher or cross trial work (inside total) | +0.041892 | +0.195213 | −6.261767 | −149.47, +3.625 |
| Polished shift | +7.496374 | +74.190357 | −2.319842 | |
| Adjoint minus polish | +0.000545 | +0.000539 | +0.000016 | |
| Coarse → fine Im | −13.83520 → −6.33882 | −73.31725 → +0.87311 | +174.96672 → +172.64687 | |

[M] $\Omega=.03843202/.07678803/.15296967$. Each ratio spans two points, and the TSV gives both adjacent ratios. The other/cross trial split uses the first nine raw $\ell=0$ columns and the full pulled-back trial action. The radial trial response still includes all metric multipoles. At fixed donor the shift is a change in discretisation, including any error in radiative coupling. The four-term instrument separates radial-exchange work, with no identification of its radiative fraction.
[M] The native TT peak ratio grows with adjacent orders 2.005/2.020 at 801 and changes by at most 0.012% upon receiver refinement at these spins. At .05 the radial block gives +73.996 of the +74.191 width shift. Against an $\Omega^4$ calibration and the measured spherical offset, the unexplained spin increments are −7.564/−77.235 at 401 and −6.371/−9.348 at 801 for .025/.05. The spin-dependent change exceeds both the spherical offset and the .025 signal. These differences diagnose the error in existing poles.

## Rotating formulation and the carrier of physical damping

[D] Form the interior Hessian of one discretised Einstein–fluid work in physical fields on the existing grid. Pair material $\delta(\sqrt{-g}T^{ab})$ with its reciprocal force and vary moving-surface traction. Restrict the **total** variation to independent Einstein and subsidiary constraints and remove regular gauge and stationary charges with their material compensation. Exact restriction needs each material column to have a compatible metric lift and the recovered full Einstein and Euler rows to hold. An unconstrained projection of a source can change genuine quadrupole radiation.
[D] On this quotient let $H=H_c+E^\sharp Z_{\rm out}E$. Here $F^\sharp(\omega)=F(\bar\omega)^\dagger$, $H_c^\sharp=H_c$ includes $i\omega$ times any real skew gyroscopic term, $E$ traces the whole constrained field and $Z_{\rm out}$ is the retarded **value-to-traction** map. Independently require its real-frequency Green identity $\operatorname{Im}_H Z_{\rm out}=T_\infty^\dagger W_\infty T_\infty$, where $\operatorname{Im}_H A=(A-A^\dagger)/(2i)$, $T_\infty$ extracts both outgoing physical polarisations, and $W_\infty>0$ with the damping sign.
[D] Write the rows as $Au-Bx$ and $Cu+Dx$. For $V=(I,A^{-1}B)^T$ one has $HV=(S,0)^T$, so subtracting the adjoint of $V^\dagger HV=S$ gives
$\operatorname{Im}_H S=(T_\infty EV)^\dagger W_\infty(T_\infty EV)$ on the real axis. An interior defect or a boundary defect instead contributes $V^\dagger[\operatorname{Im}_H\delta H_c+E^\dagger\delta J E]V$ on its associated graph. The identity uses both polarisations, their phases and the traction. Solve the analytic outgoing pencil for the pole, including the reactive part of its load.
[D] On the sphere the radial sector separates and its physical trace vanishes. Its constrained action is self-adjoint for real frequency. The isolated stable F root then stays real under sufficiently small conservative discretisation changes. The full pencil retains the radiating nonradial sectors.
[D] At first order in a change of conservative assembly, $\delta S=V^\dagger\delta H_c V$ on the *closed* real-axis graph. A carrier change $(A,B,C)\mapsto(LAF,LB,CF)$ leaves $CA^{-1}B$ invariant. Deposition and weak metric return are the two legs of one mixed variation ($C=-B^\dagger$ in the closed graph convention). Lower-order metric terms vary with the principal metric action. The direct fluid/Gram term uses the same measure. These give real closed work together. On the outgoing graph the corresponding changes in the radiating response and its reactive load need not vanish. With exact constraint and traction pairing, the rotating width comes entirely from the outgoing work through the coupled response.
[D] Common moments alone leave the native outgoing Lorenz component space unrestricted. With null legs $k,l$ and screen $A$, write $a=H_{kk},b=H_{kl},c=H_{ll},f_A=H_{kA},g_A=H_{lA},s=H_{AA}$. The trace-reversed constraint is $(a,f,s/2)$ and the leading DeWitt current is $\|H_{TT}\|^2+2\Re(a^*c-2f^\dagger g+s^*b)$. Thus even a small subsidiary amplitude can do work linearly against a finite gauge wave. The unrestricted form has inertia $(6+,4-)$ per ray. Invertible row/trial coordinates or positive common weights cannot turn it into the physical rank-two form. On the constraint kernel the four gauge directions are null, leaving two polarisations.
[D] On the frozen donor the off-shell Ward identity is $I''[v,\mathcal L_zU]=-I'[\mathcal L_zv]$. Even on the sphere the true fixed-radius gauge compensation uses $m_R$, while the on-shell replacement uses $4\pi R^2 e$. Their difference survives the common quadrature against a supported gauge displacement. A receiver order in $h$ or $q$ does not bound that term at fixed donor. A compatible action must retain the off-shell first-variation terms in its lift or demonstrate control of their restricted effect.

## Predicted error against physical Im

[D] Near a uniformly simple F pole, further Schur reduction onto its single amplitude preserves the real-axis work identity. If the angular representation annihilates both the radial zeroth-order and the axial dipole first-order physical traces, then the outgoing amplitude is $\Omega^2 a_h$. If $a_h$, the reactive pencil and the retarded load converge analytically with uniform error $e_h$, the pole-width error is $O(\Omega^4 e_h)+O(\varepsilon_h/\sigma)$. Here $\sigma$ bounds the normalised scalar pole slope below and $\varepsilon_h$ bounds the scalar pencil defect on a common complex neighbourhood. Strain leakage $\eta_h$ outside the $\Omega^2$ factor adds $O(\Omega^2\eta_h+\eta_h^2)$ in work units. Proof and assumptions are in the evidence.
[C] No $e_h$ order or numerical bound is established for a constrained rotating pencil on this grid. Even $e_h=O(h^p)$ needs separate control of fixed donor and angular errors. The formal identity gives exactly zero additive work if realised, while the sign of the remaining damping error is undetermined.
[P] Register 10% of the physical Im at both 401 and 801 as the accuracy target. This is a required error budget, with no forecast that the retained scheme meets it. The positive central widths are calibrated at .025/.05 and resolved native references at .10/.15.

| $\chi$ | Im reference | Max absolute error at either receiver |
| --- | ---: | ---: |
| .025 | +0.682145 | 0.068215 |
| .05 | +10.871219 | 1.087122 |
| .10 | +171.208541 | 17.120854, also require the tighter convergence comparison |
| .15 | +875.008113 | 87.500811, also require the tighter convergence comparison |

## Validation a–d

[M] **a. Low-spin width.** Native 401 and 801 miss the .025 and .05 targets. No combined scheme was validated. The native four-term accounting closes against pole shifts. The physical outgoing error is unbounded by that instrument.
[M] **b. Radiation.** The readout reproduces .025 at 401 before applying the trace test. At .025 the signed gauge–constraint part of the leading outgoing work is −253.66 and −31.96 times TT at 401 and 801. At .10 it is −0.415 and −0.020. All exceed the registered trace tolerance $10^{-6}$. TT work divided by the squared full-envelope norm changes by 0.0224% and 0.0072%, respectively. The exact gauge, bare $tt$ and TT-plus-gauge controls pass. The diagnostic evaluates the near-mode at real Re of the polished pole. The amplitude calculation leaves normal traction and the outgoing continuation unchecked. It yields no pole shift. No redesigned pole was measured at .10 or .15.
[M] **c. Re.** Native 401 → 801 changes are $9.839/8.023/6.753\times10^{-8}$ at .025/.05/.10. Sphere changes are $2.065\times10^{-7}$ (401 → 801) and $1.248\times10^{-8}$ (801 → 1601). These are receiver displacements. No redesigned Re comparison was made.
[M] **d. Sphere.** Retain $|\Im\omega|\le10^{-10}$. A manufactured flat, outgoing time-gauge wave has envelope $2i\omega/(r_es)$, so the native sixth-difference row leaves Im $+3.593\times10^{-12}$ / $+5.467\times10^{-14}$ at 401/801, as predicted within 1%. The constant gives zero. This is an exact gauge-lift counterexample in the raw row, with no MPA1 pole estimate.
[M] For a supported shift on the 401 donor, the common mass/lapse moments are $+4.45\times10^{-11}/-6.07\times10^{-11}$ (pure gauge algebra closes at $4.02\times10^{-17}$). The standalone repeat with donor 801 lost an EOS-knot bracket; the separately polished donor comparison above completed. The spherical bar was not tested on a proposed solver.

[M] The dispatcher ran the Wolfram batch with exit 0. All 30 symbolic checks passed, including total-trace Schur work, the unrestricted outgoing form’s inertia, and the scalar pole derivative. These checks establish the algebra used above. The constrained rotating operator and its damping error remain unverified. [Dispatcher log](../../wolfram/im_fourterm/run_all.log)

## Production design

[C] A compatible implementation would replace the displacement-only nodal and independent surface deposition/phase paths (`displacement_qnm_mod.f90:525,578,628,797`) and independent weak lapse return (:721,834) with common variational work, retaining all trials. Pair fluid constraints (:1427) before condensation (:953). This round adds no production body.
[C] The nearest exterior bodies are `qnm_tensor_grid_mod.f90`:332 and :522 (component band and end row) and :958 (TT screen). They supply neither a rotating constrained chart nor the paired normal traction. Reuse the jet, cut quadrature and block LU. Shared perturbation-grid caller map in evidence covers neutral, tide, IL, Dirac, displacement and tests. No shared interface changes were made. No production procedure names are proposed before the chart and traction are specified.
[C] For $n_s$ blocks of width $m$ and reach $b$, local assembly retaining the present bandwidth would cost $O(n_s b m^2)$ storage and $O(n_s b^2m^3)$ factorisation per frequency ($m=80$ today). Constraint rank, fill and exterior derivatives are uncosted. Native exchange and trace times and RSS are in the archive.

## Alternatives excluded

[M] Rounds 1–2 paired some moments yet left unpaired constraints and the weak lift. At 401 the two-lift determinant was 0.0743 and weak slope work −291.8 gave Im −269.8. Bounded variants gave +14.54 and −77.31 on the 401 sphere. An earlier bounded 801 rotating repair gave +1.347580 at .025, about 98% above the calibrated signal. Round 3 shared stress normalisation, principal/lower coefficient moments and the reconstructed weak slope, leaving pointwise fluid constraints, reciprocal stress work and outer gauge work open. At 401 the metric work +57.028 and weak work −42.644 gave Im +7.430. At 801 the works +14.012/−6.604/−2.925/−1.331 gave Im +0.977. Replacing only density stress by differentiated baryon flux raised the 401 pole to +29.26. The single-source correction does not restore reciprocal work. [Repairs](im_remedy_design.md) · [Deciding runs](im_deciding_runs.md)
[M] Radial reciprocity alone left Im −17.15 with the open metric blocks. Freezing the rotating amplitude gave the wrong sign to the .025 improvement. A scalar low-harmonic filter removes part of a real quadrupole, including the $zz$ mean $4/15$. The real Dirac pencil has zero GW width. The earlier Schwarzschild exterior checks tested admissible columns, with harmonic mixing at rotation still open. [Radial bulk](bilinear_l0_falsifier.md) · [Amplitude test](im_dominant_source.md) · [Exterior controls](qnm_lorenz_exterior_step1.md)

## Not checked

[C] Negative result for common moments with the native constraint and outer rows retained. A constructive alternative on the same grid remains open. Its missing pieces are a compatible constraint/gauge lift for every trial on the frozen rotating donor, a work-consistent physical outgoing map including reactive traction, and an error estimate for $a_h$ against the .025 budget. The constraint reactions and the .15 convergence error remain unmeasured. At .10 the fixed-donor width difference is 2.320, an empirical receiver scale. No spin scan, continuum-width certificate, or candidate free-pole result is claimed.
[TSV](im_fourterm_design.tsv) · [Scratch evidence and replay](im_fourterm_design_evidence.tar.zst) · [MD5](im_fourterm_design_evidence.md5) · [Symbolic batch](../../wolfram/im_fourterm/run_all.sh)
