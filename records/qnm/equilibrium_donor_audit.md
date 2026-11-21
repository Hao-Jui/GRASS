# Rotating equilibrium donor audit

N1_K100, uniform GR rotation, fixed central energy density 2×10¹⁵ g/cm³. Measurements use the existing scratch NEW archive `214a538` and its CI library. Main `dev` started at `5071b2397795b90c67e0be25f13871308a93ed51`.

`for n in 201 401 801; do bash equildonor/run-eq.sh "r$n" "$n" 21 .99 1e-12 "../equildonor/r$n.bin"; done` reproduced all three printed controls in (M/M☉, areal Rₑ in km, Ω/2π in Hz): 201 (1.63047454, 12.01590960, 222.387039), 401 (1.63053977, 12.01663339, 221.805742), 801 (1.63056274, 12.01685666, 221.772087).

## Q1. Radial and angular equilibrium ladders

`bash equildonor/run-q1.sh` completed Q1. LMAX stayed at 10 while MDIV varied. Each rotating target was started from its native spherical equilibrium. The iteration count is for the target. `dif` is the solver's final max of relative radius and RMS field updates. Ham L2 is the production volume-integrated squared residual (`src/main.f90:70–71`, `src/core/constraint_mod.f90:79–81`). This route prints no GRV2/3 virial output.

| Axis | SDIV×MDIV | M (M☉) | M_b (M☉) | R_e areal (km) | Ω/2π (Hz) | Jc/(GM☉²) | T/abs(W) | Ham L2 | Iterations | Final dif | r_e code |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0.99 | 201×21 | 1.630474541138 | 1.788513668057 | 12.0159096040 | 222.387039024 | 2.4521500189e-1 | 2.3217599841e-3 | 1.29142223e-3 | 49 | 7.7560e-13 | 0.257593012790 |
| 0.99 | 401×21 | 1.630539768175 | 1.788610775730 | 12.0166333926 | 221.805742332 | 2.4461326307e-1 | 2.3098541927e-3 | 4.19836361e-4 | 48 | 9.4128e-13 | 0.257606901305 |
| 0.99 | 801×21 | 1.630562742702 | 1.788641110400 | 12.0168566586 | 221.772086942 | 2.4458822574e-1 | 2.3092245183e-3 | 2.81176685e-4 | 49 | 6.6808e-13 | 0.257611458994 |
| 0.99 | 1601×21 | 1.630568714897 | 1.788648740746 | 12.0169115385 | 221.765278674 | 2.4458376885e-1 | 2.3091020218e-3 | 2.51354281e-4 | 49 | 6.5627e-13 | 0.257612610588 |
| 0.99 | 401×41 | 1.630120281200 | 1.788116056397 | 12.0162769125 | 223.380687034 | 2.4625091369e-1 | 2.3427026688e-3 | 1.69610494e-4 | 47 | 7.8987e-13 | 0.257604523560 |
| 0.99 | 401×81 | 1.630068407326 | 1.788054890307 | 12.0162375070 | 223.576675583 | 2.4645489221e-1 | 2.3468088387e-3 | 1.64822393e-4 | 47 | 7.0874e-13 | 0.257604337541 |
| 1.00 | 201×21 | 1.624251736641 | 1.781574948540 | 11.9633765728 | 0.000000000 | 0.0000000000e0 | 0.0000000000e0 | 3.81221271e-4 | 41 | 2.1555e-13 | 0.256498529749 |
| 1.00 | 401×21 | 1.624324830692 | 1.781714428040 | 11.9641264586 | 0.000000000 | 0.0000000000e0 | 0.0000000000e0 | 4.69117729e-5 | 35 | 8.7384e-13 | 0.256508056822 |
| 1.00 | 801×21 | 1.624342950478 | 1.781749101417 | 11.9643141865 | 0.000000000 | 0.0000000000e0 | 0.0000000000e0 | 5.81879165e-6 | 40 | 8.1325e-13 | 0.256510450991 |
| 1.00 | 1601×21 | 1.624347461491 | 1.781757745430 | 11.9643611476 | 0.000000000 | 0.0000000000e0 | 0.0000000000e0 | 7.26144894e-7 | 37 | 9.0808e-13 | 0.256511051017 |

Orders use log₂ of the successive signed step ratio for halved spacing. `rev` marks opposite signs and gives the magnitude-only exponent in parentheses. A dash means a zero difference.

| Triplet | M | M_b | R_e | Ω/2π | J | T/abs(W) | Ham L2 | r_e |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Rotating 201/401/801 | 1.51 | 1.68 | 1.70 | 4.11 | 4.59 | 4.24 | 2.65 | 1.61 |
| Rotating 401/801/1601 | 1.94 | 1.99 | 2.02 | 2.31 | 2.49 | 2.36 | 2.22 | 1.98 |
| Angular 21/41/81 | 3.02 | 3.02 | 3.18 | 3.01 | 3.01 | 3.00 | 5.71 | 3.68 |
| Spherical 201/401/801 | 2.01 | 2.01 | 2.00 | — | — | — | 3.02 | 1.99 |
| Spherical 401/801/1601 | 2.01 | 2.00 | 2.00 | — | — | — | 3.01 | 2.00 |

The rotating radial spin steps are −0.581297, −0.033655 and −0.006808 Hz. All nonzero steps in Q1 retain their sign. At 401, MDIV 21→41→81 moves spin by +1.574945 and +0.195989 Hz. Increasing 401 to 1601 at MDIV 21 moves it only −0.040464 Hz. Spherical mass and radius have order two. The rotating Hamiltonian diagnostic decreases with each radial step, with orders 2.65 and 2.22.

## Q2. Axis scan at 401×21

`bash equildonor/run-q2.sh` reused the axis 0.99000 control. Each row started from the same spherical state. The second difference is next minus twice current plus previous, in the same units as its quantity.

| Axis | M | Ω/2π | J | T/abs(W) | Δ² M | Δ² Ω/2π | Δ² J | Δ² T/abs(W) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0.98992 | 1.630586393192 | 222.700362930 | 2.4562065900e-1 | 2.3286198401e-3 | — | — | — | — |
| 0.98994 | 1.630574736460 | 222.477054713 | 2.4536917674e-1 | 2.3239284847e-3 | 3.1935e-10 | −2.3082e-4 | −2.4398e-7 | −3.7664e-11 |
| 0.98996 | 1.630563080046 | 222.253515673 | 2.4511745050e-1 | 2.3192370917e-3 | 3.1820e-10 | −2.3152e-4 | −2.4473e-7 | −3.7646e-11 |
| 0.98998 | 1.630551423951 | 222.029745112 | 2.4486547953e-1 | 2.3145456610e-3 | 3.1895e-10 | −2.3222e-4 | −2.4549e-7 | −3.7632e-11 |
| 0.99000 | 1.630539768175 | 221.805742332 | 2.4461326307e-1 | 2.3098541927e-3 | 3.1829e-10 | −2.3293e-4 | −2.4625e-7 | −3.7662e-11 |
| 0.99002 | 1.630528112717 | 221.581506627 | 2.4436080037e-1 | 2.3051626868e-3 | 3.1814e-10 | −2.3363e-4 | −2.4701e-7 | −3.7630e-11 |
| 0.99004 | 1.630516457577 | 221.357037290 | 2.4410809065e-1 | 2.3004711432e-3 | 6.1036e-9 | −1.1371e-4 | −1.1215e-7 | 2.4755e-9 |
| 0.99006 | 1.630504808541 | 221.132454244 | 2.4385526879e-1 | 2.2957820751e-3 | 5.8195e-9 | −1.1993e-4 | −1.1914e-7 | 2.3531e-9 |
| 0.99008 | 1.630493165325 | 220.907751264 | 2.4360232779e-1 | 2.2910953601e-3 | — | — | — | — |

Each ray entry is native wet-node count : unmasked first-integral cell / cut fraction. Near an exact grid node the fraction may wrap between zero and one. Raw first-integral cells and unrounded values are in `DONOR_RAY` log lines.

| Ray | μ | 0.98992 | 0.98994 | 0.98996 | 0.98998 | 0.99000 | 0.99002 | 0.99004 | 0.99006 | 0.99008 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | 0.00000 | 201:201/0.000 | 201:201/0.000 | 201:201/0.000 | 201:201/0.000 | 201:201/0.000 | 201:201/0.000 | 201:201/0.000 | 201:201/0.000 | 201:201/0.000 |
| 2 | 0.00871 | 200:200/1.000 | 200:200/1.000 | 200:200/1.000 | 200:200/1.000 | 200:200/1.000 | 200:200/1.000 | 200:200/1.000 | 200:200/1.000 | 200:200/1.000 |
| 3 | 0.02901 | 200:200/0.999 | 200:200/0.999 | 200:200/0.999 | 200:200/0.999 | 200:200/0.999 | 200:200/0.999 | 200:200/0.999 | 200:200/0.999 | 200:200/0.999 |
| 4 | 0.06035 | 200:200/0.996 | 200:200/0.996 | 200:200/0.996 | 200:200/0.996 | 200:200/0.996 | 200:200/0.996 | 200:200/0.996 | 200:200/0.996 | 200:200/0.996 |
| 5 | 0.10200 | 200:200/0.989 | 200:200/0.989 | 200:200/0.989 | 200:200/0.989 | 200:200/0.989 | 200:200/0.989 | 200:200/0.990 | 200:200/0.990 | 200:200/0.990 |
| 6 | 0.15297 | 200:200/0.976 | 200:200/0.976 | 200:200/0.976 | 200:200/0.976 | 200:200/0.976 | 200:200/0.976 | 200:200/0.976 | 200:200/0.976 | 200:200/0.976 |
| 7 | 0.21208 | 200:200/0.954 | 200:200/0.954 | 200:200/0.954 | 200:200/0.954 | 200:200/0.954 | 200:200/0.955 | 200:200/0.955 | 200:200/0.955 | 200:200/0.955 |
| 8 | 0.27794 | 200:200/0.921 | 200:200/0.921 | 200:200/0.921 | 200:200/0.922 | 200:200/0.922 | 200:200/0.922 | 200:200/0.922 | 200:200/0.922 | 200:200/0.922 |
| 9 | 0.34901 | 200:200/0.876 | 200:200/0.876 | 200:200/0.876 | 200:200/0.877 | 200:200/0.877 | 200:200/0.877 | 200:200/0.877 | 200:200/0.878 | 200:200/0.878 |
| 10 | 0.42361 | 200:200/0.817 | 200:200/0.817 | 200:200/0.818 | 200:200/0.818 | 200:200/0.819 | 200:200/0.819 | 200:200/0.819 | 200:200/0.820 | 200:200/0.820 |
| 11 | 0.50000 | 200:200/0.745 | 200:200/0.746 | 200:200/0.746 | 200:200/0.747 | 200:200/0.747 | 200:200/0.748 | 200:200/0.749 | 200:200/0.749 | 200:200/0.750 |
| 12 | 0.57639 | 200:200/0.662 | 200:200/0.663 | 200:200/0.663 | 200:200/0.664 | 200:200/0.665 | 200:200/0.665 | 200:200/0.666 | 200:200/0.667 | 200:200/0.667 |
| 13 | 0.65099 | 200:200/0.569 | 200:200/0.570 | 200:200/0.571 | 200:200/0.572 | 200:200/0.573 | 200:200/0.574 | 200:200/0.574 | 200:200/0.575 | 200:200/0.576 |
| 14 | 0.72206 | 200:200/0.471 | 200:200/0.472 | 200:200/0.473 | 200:200/0.474 | 200:200/0.475 | 200:200/0.476 | 200:200/0.477 | 200:200/0.478 | 200:200/0.479 |
| 15 | 0.78792 | 200:200/0.370 | 200:200/0.372 | 200:200/0.373 | 200:200/0.374 | 200:200/0.375 | 200:200/0.377 | 200:200/0.378 | 200:200/0.379 | 200:200/0.380 |
| 16 | 0.84703 | 200:200/0.273 | 200:200/0.274 | 200:200/0.276 | 200:200/0.277 | 200:200/0.279 | 200:200/0.280 | 200:200/0.282 | 200:200/0.283 | 200:200/0.284 |
| 17 | 0.89800 | 200:200/0.183 | 200:200/0.185 | 200:200/0.186 | 200:200/0.188 | 200:200/0.190 | 200:200/0.191 | 200:200/0.193 | 200:200/0.195 | 200:200/0.196 |
| 18 | 0.93965 | 200:200/0.106 | 200:200/0.108 | 200:200/0.109 | 200:200/0.111 | 200:200/0.113 | 200:200/0.115 | 200:200/0.117 | 200:200/0.118 | 200:200/0.120 |
| 19 | 0.97099 | 200:200/0.045 | 200:200/0.047 | 200:200/0.049 | 200:200/0.051 | 200:200/0.053 | 200:200/0.055 | 200:200/0.057 | 200:200/0.059 | 200:200/0.061 |
| 20 | 0.99129 | 200:200/0.005 | 200:200/0.007 | 200:200/0.009 | 200:200/0.011 | 200:200/0.013 | 200:200/0.015 | 200:200/0.017 | 200:200/0.019 | 200:200/0.021 |
| 21 | 1.00000 | 199:199/0.987 | 199:199/0.989 | 199:199/0.991 | 199:199/0.993 | 199:199/0.995 | 199:199/0.997 | 199:199/0.999 | 200:200/0.001 | 200:200/0.003 |

Only ray 21 (the pole) changes its native mask, between 0.99004 and 0.99006. Wet count and first-integral cell go 199→200 at μ=1, with cut fractions 0.999015→0.001035. The polar node predicts the crossing at axis 0.99004975.

The ordinary spin change across that interval is −0.224583 Hz. Extrapolating the pre-crossing trend in the second differences gives an excess across the two affected centres of (+1.129e-8 M☉, +2.357e-4 Hz, +2.650e-7 in J, +4.904e-9 in T/abs(W)). The departure coincides with the mask change. An intercept jump remains unresolved.

## Q3. Independent IL donor swaps at 201×8

`bash equildonor/run-q3.sh` loads the Q1 snapshots and uses the production pointwise IL root at `1e-12` (max last step 1.17e-13, max reduced residual 2.33e-16). A disposable override separates the central metric sum used by the enthalpy from the metric arrays. The receiver coordinate radius stays fixed in all four swaps. The reference all-donor motion includes its change.

| Ingredient | ω (Re, Im) | Shift from own | Shift from all-frozen | Surface s min / max |
| --- | --- | --- | --- | --- |
| metric fields | 1.4167325357209, 3.462229764799e-4 | −1.03709584e-4, 2.26115256e-7 | −5.15817966e-4, −9.17798478e-7 | 0.497536573 / 0.499984218 |
| Ω only | 1.4175434567873, 3.465605515541e-4 | 7.07211483e-4, 5.63690330e-7 | 2.95103101e-4, −5.80223404e-7 | 0.497540837 / 0.499964957 |
| first-integral constants | 1.4168077365139, 3.460908952346e-4 | −2.85087908e-5, 9.40340106e-8 | −4.40617173e-4, −1.04987972e-6 | 0.497545812 / 0.499981937 |
| mass only | 1.4168362453935, 3.459968995963e-4 | 8.87765417e-11, 3.83723119e-11 | −4.12108293e-4, −1.14387536e-6 | 0.497541088 / 0.499977137 |

Own 201 is 1.4168362453048 + 3.459968612240e-4 i. All-frozen 201 is 1.4172483536868 + 3.471407749577e-4 i. The four separate shifts sum to (5.74993197e-4, 8.83877969e-7), leaving (−1.62884815e-4, 2.60035765e-7) versus the all-donor motion.
Spin-only secant slope per Hz is (−1.15002697e-3, −9.16641063e-7). Applying that single slope to the 201/401/801 own roots at the 801 spin gives estimated orders 2.10 / 1.92 (Re / Im). This is a local linear estimate with the other donor inputs held fixed.

Ω supplies 172% of the full Re motion and 49% of the Im motion. The metric and first-integral swaps oppose its Re motion. In Im, the three shifts have the same sign. The mass scalar is negligible on this ladder. Holding the radius fixed leaves its independent shift unmeasured, and the residual of the sum also includes interactions.

The cheapest production comparison is a one-dimensional shoot on axis ratio for common Ω at fixed central energy density. The Q2 local slope is about −1.12×10⁴ Hz per unit axis ratio near 0.99. The fitted orders above use the measured 201 spin secant and the archived own ladder. Full re-equilibration at fixed spin remains untested.

## Q4. Radial profiles and the spin balance

`bash equildonor/run-q4.sh`. Each field error is the coarse value minus the 1601×21 value restricted to the same compact coordinate s and μ by production `regrid_fields`. Paired values give 201 / 401. Maxima cover the centre (innermost three nodes), interior, surface (within two coarse spacings), and exterior. Signed profiles are in `equildonor/profile-{201,401}.tsv`.

| μ | Field | Centre max | Interior max | Surface max | Exterior max | Signed peak @ s |
| --- | --- | --- | --- | --- | --- | --- |
| 0.0000 | γ | 1.8410e-5 / 4.2930e-6 | 1.8802e-5 / 4.5083e-6 | 1.5966e-6 / 4.6438e-7 | 1.3517e-6 / 4.2830e-7 | −1.8802e-5 @ 0.17000 / −4.5083e-6 @ 0.18000 |
| 0.0000 | ρ | 5.9746e-5 / 1.2673e-5 | 4.5082e-5 / 1.0624e-5 | 1.3080e-5 / 1.5131e-6 | 1.1288e-5 / 1.3016e-6 | −5.9746e-5 @ 0.00500 / −1.2673e-5 @ 0.00250 |
| 0.0000 | α | 2.2827e-5 / 4.8933e-6 | 1.4944e-5 / 4.0564e-6 | 3.9474e-6 / 4.6701e-7 | 2.0192e-6 / 2.7181e-7 | 2.2827e-5 @ 0.00500 / 4.8933e-6 @ 0.00250 |
| 0.0000 | ω_drag | 2.8752e-4 / 2.0368e-5 | 2.8558e-4 / 1.9869e-5 | 6.3359e-5 / 3.7771e-6 | 5.2015e-5 / 3.3879e-6 | 2.8752e-4 @ 0.00500 / 2.0368e-5 @ 0.00250 |
| 0.5000 | γ | 1.8404e-5 / 4.2919e-6 | 1.8745e-5 / 4.5028e-6 | 1.6852e-6 / 4.8302e-7 | 1.4119e-6 / 4.4393e-7 | −1.8745e-5 @ 0.17000 / −4.5028e-6 @ 0.18000 |
| 0.5000 | ρ | 5.9598e-5 / 1.2639e-5 | 4.5190e-5 / 1.0735e-5 | 5.4868e-6 / 1.4498e-6 | 5.2536e-6 / 1.0127e-6 | −5.9598e-5 @ 0.00500 / −1.2639e-5 @ 0.00250 |
| 0.5000 | α | 2.2322e-5 / 4.7261e-6 | 1.5194e-5 / 3.8684e-6 | 1.8836e-6 / 1.1213e-6 | 1.4844e-6 / 6.4601e-7 | 2.2322e-5 @ 0.00500 / 4.7261e-6 @ 0.00250 |
| 0.5000 | ω_drag | 2.8750e-4 / 2.0364e-5 | 2.8558e-4 / 1.9868e-5 | 6.8551e-5 / 4.5953e-6 | 5.5897e-5 / 4.0787e-6 | 2.8750e-4 @ 0.00500 / 2.0364e-5 @ 0.00250 |

`D=(γ+ρ)_pole−(γ+ρ)_equator`. Restricted samples the 1601 fields on receiver nodes with the 1601 radius. D-only feeds the own D into the 1601 balance with the other quantities fixed. The evaluation calls production `update_angular_velocity`.

| SDIV | D own | D restricted | f own (Hz) | f restricted (Hz) | f D-only (Hz) | f 1601 (Hz) |
| --- | --- | --- | --- | --- | --- | --- |
| 201 | −3.948251518e-3 | −3.926777988e-3 | 222.387039024 | 221.767892946 | 222.292161998 | 221.765278674 |
| 401 | −3.927948214e-3 | −3.926671217e-3 | 221.805742332 | 221.765282572 | 221.796500727 | 221.765278674 |
| 801 | −3.926880100e-3 | −3.926671092e-3 | 221.772086942 | 221.765279525 | 221.770389382 | 221.765278674 |

Production `regrid_fields` differs from direct nested samples by at most 201: 0.000e0, 401: 0.000e0, 801: 0.000e0 for the 801 donor.

Both rays put the largest ρ, α and frame-dragging errors at the first off-centre node and the largest γ error in the interior. The errors extend across the interior. At 201 the peak drag error is 2.875×10⁻⁴ and the peak ρ error is 5.975×10⁻⁵. These profiles give the spatial response of the solved fields.

D-only gives +0.526883 Hz of the +0.621760 Hz coarse excess (84.7%). Of the 201 D error −2.158046×10⁻⁵, ρ contributes −2.157441×10⁻⁵ and γ contributes −6.047×10⁻⁹. Equatorial frame dragging adds +0.077677 Hz. The fixed-1601-field sampling shift is +0.002614 Hz (0.42%).

## Q5. Tolerance cross-check at 201×21

`bash equildonor/run-eq.sh tight201 201 21 .99 1e-14 -` reuses the 1e-12 spherical startup, then tightens the rotating solve. Differences are tight minus strict.

| Target | Iterations | Final dif | ΔM/M☉ | ΔM_b/M☉ | ΔRₑ (km) | Δf (Hz) | ΔJ | ΔT/abs(W) | ΔHam L2 | Δr_e |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 1e-14 | 61 | 4.5760e-15 | −2.56239e-13 | −3.11084e-13 | −8.11795e-13 | −1.69848e-10 | −1.02363e-13 | −2.21177e-15 | 4.46319e-11 | −1.70419e-14 |

## Candidate readings

- E1 supported at the crossing. The +2.357×10⁻⁴ Hz local anomaly coincides with the hard EOS mask (`src/theory/spin_updates_mod.f90:318–329`). Its dominance over the coarse radial gap is untested. The masked matter sources are ρ's `matter_sum` and pressure bracket, γ's pressure `src_common`, and ω's `matter_sum` and `omega_matter` (`src/theory/spin_integration_mod.f90:141–184`). Surface moments could integrate e and p per cut ray before angular projection, retaining the appropriate Green-kernel factors and the full vacuum terms. The global-integral cut already operates separately (`src/core/analysis_mod.f90:128–138`).
- E2 supported. The Ω-only replay accounts for +7.0721×10⁻⁴ Re and +5.6369×10⁻⁷ Im at 201. A common spin gives estimated orders 2.10 and 1.92, compared with the original Re reversal and Im 0.623. An axis shoot at fixed central density is the cheapest production change supported by these measurements.
- E3 supported as a bias. At 401 the two MDIV steps change spin by +1.574945 and +0.195989 Hz, effective order 3.01. MDIV 41 removes 89% of the measured 21→81 change. The angular extrapolation leaves about 0.028 Hz at MDIV 81. A radial ladder at the higher MDIV remains untested.
- E4 excluded at the measured scale. Every strict target reaches 1e-12 in its update norm. The 201 rerun reaches 4.576×10⁻¹⁵ and changes spin by −1.698×10⁻¹⁰ Hz.
- E5 excluded for the A3 transfer. Nested samples and production regridding agree exactly for all four metric fields at 201 and 401.
- E6 excluded as the dominant term. Off-node polar interpolation on the same fields explains 0.42% of the coarse spin offset. The largest measured location is the ρ contribution to the pole-minus-equator metric difference entering the spin balance (`src/theory/spin_updates_mod.f90:112–117`). Its upstream field discretisation is unresolved.

Unmeasured runs are the re-equilibrated common-spin ladder, the higher-MDIV radial ladder, a radius-only root, and a cut-cell variant of the equilibrium source.

The shared-lock run measured 19 equilibrium targets, four pointwise roots, and one profile evaluation. Estimated 1601 RSS <0.25 GiB. Measured 1601 RSS 31.0 MiB, maximum 349.0 MiB. Timed jobs total 49.78 s wall and 48.67 s CPU. Swapouts stayed at 164360. Main `dev` ended at `39482b843e9ab2133bbd7d61a9680d5f927ebeac`.

Disposable code is under `equildonor/`. `rg -n 'brent_core|barotropic_enthalpy|surface_truncated_integrals|regrid_fields|update_angular_velocity|root_at' NEW/src NEW/tests/qnm` identified reuse. `record_donor` and `surface_offset` measure the unmasked pole-anchored zero on native rays, while the production diagnostic fits the last wet nodes (`analysis_mod.f90:250–258`). `read_donor` reads the reduced fixture layout. `balance`, `balance_delta` and `balance_spin` call production interpolation and spin recovery. `run_donor_swap` reuses the IL setup and root harness.
