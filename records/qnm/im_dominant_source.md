# The remaining imaginary part of the axisymmetric F-mode

2026-11-28 · GRASS 639defd · MPA1_SR · GREEN_CELL · 801 × 8 · (8,3) trials · equilibrium stop \(10^{-12}\).
Im and its shifts are in \(10^{-9}\) code units. Positive Im means damping.

[C] The dominant signed error at 801 × 8 is the failure of pointwise metric stress normalisation to commute with the
radial row test near the EOS tail join and surface. Stress deposition and lower metric terms partly cancel this work.
At \(\chi=0.025\) the extra spin-dependent error exceeds the spherical floor.

## Reality and the discrete work identity

[D] The radial constraint gives \(\Delta m=-4\pi R^2p\,\Delta R\) and \(\delta m=-4\pi R^2(e+p)\xi^R\).
Thus \(\delta e=-R^{-2}[R^2(e+p)\xi^R]'\) and the exterior has no oscillatory mass. Eliminating the constraints gives
\((PZ')'+(Q+\omega^2W)Z=0\), \(Z=R^2e^{-\nu}\Delta R\), with positive \(P,W\) inside the star.
Regularity and zero traction annul the endpoint Wronskian. The stable F pole is real.
The outgoing Lorenz inverse is complex even in the radial sector. Its subsidiary and gauge work cancels in the continuum constraint reduction.

[D] In the discrete Schur pencil \(S=D+CA^{-1}B\), let \(A\) advance the metric, \(B\) deposit the stress, and \(C\) return metric work.
For native right and left null vectors \(x,y\), with \(N=y^\dagger S_\omega x\) and \(\lambda=i\omega\), a metric RHS correction \(r\) on \(x\) gives
\[
\delta\omega=-z^\dagger r/N,\qquad A^\dagger z=C^\dagger y.
\]
Failure of the shared constraint work identity can leave anti-Hermitian work after physical reduction and hence an imaginary pole.
The formula fixes the sign using the executed complex inverse and both mode vectors. [Metric assembly](../../src/qnm/qnm_tensor_grid_mod.f90#L520)

[D] For the centred seven-node principal difference, \(D_h^2u=\Pi_i[u_{ss}]\) exactly by integration by parts.
Here \(\Pi_i\) is the five translated normalised hats with coefficients \((1/90,-23/180,37/30,-23/180,1/90)\).
Write the physical metric as \(\eta u\), \(a=-g^{ss}/2\), radial drift \(b\), remaining operator \(Q\), and unphased stress \(F\).
A common row test of the normalised equation gives
\[
D_h^2u+\Pi_i[(b/a+2\eta_s/\eta)u_s+Qu]=\Pi_i[F/(a\eta)].
\]
The native source uses \(\Pi_i[F]/(a_i\eta_i)\) on the product support and point values in deeper wet cells.
The principal and geometric lower coefficients are nodal, and matter has separate moments. The tested spherical mass identity
\(\Pi_i[R^2R_s\delta e]=\int K_i'R^2(e+p)\xi^R\,ds\) uses one hat \(K_i\) on both sides.
The native source and lower operations do not share that product test. [Source](../../src/qnm/quasiradial/displacement_qnm_mod.f90#L530) · [Hat product](../../src/perturbation/perturbation_grid_mod.f90#L450)

## Signed tests at the native pole

[M] Native Im is \(-2.175246/-7.849999\) for sphere/\(\chi=0.025\). Calibrating \(\Omega^4\) at \(\chi=0.10\) gives
\(+0.682144\) at actual \(\Omega=0.0384320\), so the signed gaps are \(+2.175246/+8.532143\).
The rotating calibration inherits errors at 0.10. [Spin sequence](qnm_f_spin_mpa1_v2.md)

[D] The initial candidate gave an exact interface load \(W_i[X]_i\), with the right-minus-left metric trace.
Its uniform-stencil coefficient is \(-45\Delta^9u/32768\) with the same lift and carrier on each trace.
It annihilates degree \(\le 8\) and the first five translated sum moments of an isolated cubic branch away from boundaries.
[M] The registered forecast \(+0.241658/-0.152132\) gave pole shifts \(+0.241921/-0.152334\).
This is 11.1% of the sphere gap and the wrong sign in rotation, failing the prespecified half-gap/sign test.
Adding the volume derivative mismatch forecasts \(+0.984123/-0.131310\). The exact EOS chain derivative in the weak return gives
\(-0.538625/-0.334582\), and freezing the rotating amplitude branch gives a \(-1.321320\) increment instead of the needed \(+6.356898\).
[Weak return](../../src/qnm/quasiradial/displacement_qnm_mod.f90#L787)

[M] One nested 1601 receiver was used at each native state with the 801 background, cuts and physical trial functions held fixed.
The common-node pullback of the two trial SVD coordinates agrees within \(10^{-12}\).
The resolved metric replacement uses the old return on the old nodes. Readout terms then change with the metric fixed.

| [M] Signed forecast before pole restoration | Sphere | \(\chi=0.025\) |
|---|---:|---:|
| Metric solution at common nodes | +2.849240 | +7.947815 |
| Slope exchange at fixed quadrature | −1.185222 | −2.292510 |
| Lapse quadrature and other return terms | −0.139662 | −0.068996 |
| Metric work near cuts, from \(r=A(Ru_f-u_h)\) | +9.545263 | +14.957781 |
| Wet interior beyond cut neighbourhood | −6.697263 | −7.011901 |
| Centre, far exterior and outer row | +0.001240 | +0.001935 |

[M] Near rows cover the support and stencils reaching either cut. Their isolated pole shifts \(+9.545977/+14.957732\)
overshoot the target because deeper wet rows offset them. Restoring all predicted metric work gives shifts \(+2.850379/+7.947134\),
leaving Im \(+0.675134/+0.097134\). The forecast agrees with both shifts within \(1.2\times10^{-12}\) in code units.
The full metric increment accounts for 80% of the extra spin error. The differentiated return shifts have the opposite sign.
The sum from offsets −2 through +5 barely changes with spin. Most of the extra positive work comes from farther inward,
beside the join at \(4.10h\) depth. The shared background also controls the equilibrium-stop and lapse-jet hypotheses in this exchange.

[D] The centred transfer is \(D^2_{2h}R=RTD^2_h\) for restriction \(R\) and \(T=(E+2+E^{-1})P(E^2)/(4P(E))\),
where \(P(E)=1-\Delta_2/12+\Delta_2^2/90\), \(\Delta_2=E+E^{-1}-2\), and \(E\) shifts one fine node.
By taking a second primitive of the same physical \(F\), this gives \(RT\Pi_f=\Pi_c\). Put \(H=a\eta\) and \(A/a=D^2+L\).
Then \(r/a_c=RT(F_f/H_f)-F_c/H_c+L_cRu_f-RTL_fu_f\) on the centred rows, with \(F_j\) the sampled unphased stress.
The two source terms are exactly
\[
r_{\rm dep}=(RTF_f-F_c)/\eta_c,\qquad r_{\rm norm}=a_c[RT(F_f/H_f)-(RTF_f)/H_c].
\]
Consistent stress deposition alone makes \(r_{\rm dep}=0\) for a common \(F\). The second term measures the normalisation commutator.
[M] Their signed shifts are \(-6.156884/-7.017868\) for deposition and \(+12.331156/+19.880052\) for normalisation.
Other centred metric terms contribute \(-3.322467/-4.911810\). Normalisation near the cuts supplies \(+12.981825/+20.537382\),
an increment of \(+7.555557\) against the additional gap \(+6.356898\), before the other terms offset part of it.
[M] The pre-polish normalisation forecast gives final Im \(+10.155910/+12.030052\) and predicts overshoot at both states.
The frozen load shifts the actual poles by \(+12.331532/+19.879750\), within \(3.8\times10^{-13}\) code units of the forecast.

## Scaling and the identity a remedy must restore

[D] Write \(d=s_*-s\) and \(q=1/(\Gamma_{\rm tail}-1)=1.2500002\). With specific enthalpy \(\mathfrak h\), the response \(\mathfrak h n/c_s^2\sim d^{q-1}\)
gives \(u_{ss}\sim d^{q-1}\) and \(u\sim d^{q+1}\) beyond the smooth branch. The commutator \([D_h^2,s]=2D_h^1\) implies
\(2(D_h^1u-\Pi_i[u_s])=\Pi_i[(s-s_i)u_{ss}]\). The leading carrier term in the lower row cancels that in the source normalization.
The leading combined drift defect is \((b_i/2-a'_i)\Pi_i[(s-s_i)u_{ss}]\), \(O(h^q)\) per cut row.
[M] This single-power model gives \(+21.675/+34.839\), above the measured two-grid normalisation-plus-lower work \(+9.009/+14.968\).
[D] Complete translated hats annihilate the first moment. Against a smooth dual the isolated fractional cut work is then \(O(h^{q+2})\).
At a wet knot with a continuous stress and slope jump \(J\), nodal integration contributes \(-J h^2 B_2(\theta)/2\)
times the smooth test, after the smooth endpoint term. This effect depends on knot phase and has no universal tail exponent.
Finite supports, neighbouring cuts and projection cancellation preclude a single net exponent from the two-grid diagnostic.
[EOS tail](../../src/core/eos_mod.f90#L509) · [EOS moments](../../src/core/eos_product_quadrature_mod.f90#L623)

[D] Even rotation moves a regular enthalpy cut by \(O(\Omega^2)\), so \(\theta=s_{\rm cut}/h\bmod 1\) moves by \(O(\Omega^2/h)\).
A smooth \(h^pF(\theta)\) branch can change by \(O(h^{p-1}\Omega^2)\); at a node or mask transition use the one-sided branch.
Changing coordinates within one trial space preserves the pole shifts. Changing the space changes the leading stress coefficient
\(\propto \xi^R_*(x)\) and its pairing with the dual weight. There is no fixed trial-order power law.
[M] At 0.025 the cut moves by up to \(0.110h\), with the tail join still around \(4.10h\) below it.
[D] The first radiating multipole couples at \(O(\Omega^2)\) and returns at the same order, giving \(O(\Omega^4)\) physical damping.
[M] At 0.025 the extra spin discrepancy is 9.32 times that calibrated signal, versus 3.19 times for the sphere floor.
[D] At fixed \(h\) the sphere ratio is \(O(\Omega^{-4})\) and an analytic quadratic spin error gives \(O(\Omega^{-2})\).
The floor therefore wins sufficiently close to zero.

[C] Test the normalised metric equation and the differentiated radial constraint with the same translated moments through both wet and dry regions.
An EOS-response primitive in the metric basis can reproduce \(d^{q+1}\) and the cubic join branch on this grid.
The target is the shared source, lower terms and weak constraint work. This differs from symmetrising a metric one-form alone,
which left a width of 17.1 on exact TOV. [Earlier falsifier](bilinear_l0_falsifier.md)

[Evidence and replay](im_dominant_source_evidence.tar.zst) · [MD5](im_dominant_source_evidence.md5) ·
[Symbolic dispatcher](../../wolfram/im_source/run_all.sh). Wolfram checks await dispatch. The archive includes the scratch procedure and reuse list.
