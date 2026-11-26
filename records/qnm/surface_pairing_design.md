# Surface stress and metric pairing

2026-11-26 · d9f641fa · [D] derived, [M] measured, [C] conjectured.

## A. First principles and registered tests

[D] Set \(\mathcal E^a{}_b=G^a{}_b-8\pi T^a{}_b\). Vary the mixed-index divergence:
\[
\nabla_a\delta\mathcal E^a{}_b+
\delta\Gamma^a{}_{ac}\mathcal E^c{}_b-\delta\Gamma^c{}_{ab}\mathcal E^a{}_c
=-8\pi\,\delta(\nabla_a T^a{}_b).
\]
Continuity and the barotropic first law give the along-flow equation. The fluid Euler rows
give the orthogonal equation. The homogeneous Lorenz subsidiary equation also needs the
background Einstein equations and homogeneous subsidiary boundary data. Pointwise
accurate coefficients can leave a background residual under the discrete divergence.

[D] On the sphere use \(R=r e^\alpha\), \(X=R_r\xi^r+a\), \(Z=R^2e^{-\nu}X\) and \(w=e+p\).
Here \(a\) is the angular metric variation of the areal radius, and primes denote \(d/dR\).
With \(v^A=\lambda\xi^A\), row 3 gives compression \(e^\nu Z'/R^2+c\), where
\[
c=\delta\Lambda+(\nu'+\Lambda')X,\qquad
b_*=\delta\nu'-(2\nu'+1/R)\delta\Lambda-4\pi R e^{2\Lambda}\delta p .
\]
The \(tr\) equation at nonzero frequency gives \(c=0\).
\(\delta\Lambda=e^{2\Lambda}\delta m/R\), \(m'=4\pi R^2e\) and
\(\nu'+\Lambda'=4\pi R e^{2\Lambda}w\) then give \(\Delta m+4\pi pR^2X=0\).
[D] Equivalently \(\delta m=-4\pi R^2wX\). Differentiate and use \(p'=-w\nu'\):
\(\delta m'=4\pi R^2[-w e^\nu Z'/R^2-e'X]=4\pi R^2\delta e\), the \(tt\) equation.
Thus the same mass degree of freedom must satisfy
\(\int\eta\,4\pi R^2\delta e=[\eta\delta m]-\int\eta'\delta m\) for every test \(\eta\).
The \(rr\) equation gives \(b_*=0\). Work from \(c\) includes induced
\(-wc\) in \(\Delta e\) and \(-wc_s^2c\) in \(\Delta p\). With
\(p'=-w\nu'\) the radial Euler equation becomes \((PZ')'+(Q+\omega^2W)Z=0\), with
\[
A_R=e^{\Lambda+3\nu}/R^2,\quad P=A_R wc_s^2,\quad
Q=A_R[(p')^2/w-4p'/R-8\pi e^{2\Lambda}pw],\quad W=w e^{3\Lambda+\nu}/R^2 .
\]
See the [radial reduction](m0_general_omega_limits.md#L21) and [work derivation](im_mechanism.md#L5).

[D] The regular \(Z=O(R^3)\) trace gives zero Green boundary work at the origin. For a simple
material root and \(d=R_*-R\), \(n,e,w=O(d^q)\), \(p=O(d^{q+1})\), \(c_s^2=O(d)\).
Regular displacement satisfies \(\Delta p=-wc_s^2 e^\nu Z'/R^2=0\) at the surface.
This kills the fluid Wronskian and the transport trace carries \(n\). The harmonic mass
trace vanishes there by the \(tr\) equation. Matching induced geometry and extrinsic
curvature cancels the interior and exterior Green traces and spherical vacuum has no
radiative degree of freedom. The stable F pole is real. For \(0<q<1\) the density response
is unbounded but integrable, and the singular \(Z\sim d^{-q}\) branch has nonzero traction
even though its weighted norm is finite. Production admits \(q\ge1\). A material density
jump requires distributional transport and interface matching.

[D] Per surface row \(i\), let \(K_i=h^{-1}\sum_j k_{j-i}H_j\) be the sum of linear hats
with the five kernel coefficients. The corrected source adds the hat moment and subtracts
the nodal source, leaving the moment as the entire corrected load. Other channels replace
the nodal matter value block with a zeroth moment and add a first moment to the radial jet
block with carrier ratio. Vacuum sees nodal curvature. Weak Euler uses separate fitted
quadrature and independently reconstructs metric values and derivatives.
[Moments](../../src/perturbation/perturbation_grid_mod.f90#L397) ·
[Density stress](../../src/qnm/quasiradial/displacement_qnm_mod.f90#L494) ·
[Band solve](../../src/qnm/quasiradial/displacement_qnm_mod.f90#L1019) ·
[Euler tests](../../src/qnm/quasiradial/displacement_qnm_mod.f90#L681).

[D] The second-difference/five-hat identity covers the constant principal radial stencil.
[M] With exact points the P2 curvature pole differs from the finite-difference curvature pole
by 0.32 in displayed units. P2 over interpolated nodal curvature increases Im by 26.18.
The historical nine-hat control changed the metric principal derivative. Its pole response
cannot predict a change to stress transfer.
[Curvature](surface_metric_rows.md) · [Five-hat audit](five_hat_prediction_audit.md).

[D] For uniform rotation put \(L=\log u^t\) and let \(H\) be the log enthalpy reconstruction
defining the material panels. Equilibrium gives \(dH=dL\). In the analytic tail
\(e_H=w/c_s^2\). The density-advection moment can be computed from either side of
\[
-\int K_i F\,\partial_s e(H)\,ds
=\int e(H)\,\partial_s(K_i F)\,ds-[K_i F e(H)]_{\partial}.
\]
\(F\) contains \(ds/dr\), displacement, tensor projection and trace reversal. For continuity
of baryon number use \(\partial_s n\) and put \(h_{\rm specific}\) in the test. That form
also distinguishes the EOS interpolation of \(n\) from a separate interpolant of \(e\)
above the tail. Internal panel traces telescope where state and test are continuous.
The material trace vanishes with \(n,e\). A moving angular cut has the same zero trace and
the regular axis measure gives its endpoint trace. The native defect includes the term
\((w/c_s^2)\partial_A(L-H)\) and the quadrature and trace error.

[C] D1 tests whether the density stress is already the derivative of the conserved
background appropriate to the receiving metric row. The first candidate is the analytic
slope of the material reconstruction used for the product moments. The second is the
slope that follows from differentiating the background metric row itself. Gauge covariance gives
\(\delta\mathcal E[\mathcal L_\xi g,\mathcal L_\xi T]=\mathcal L_\xi\mathcal E\), including
the background residual. Thus matching the material chain rule does not establish the
gravitational identity. On the static sphere the Hamiltonian test is
\(4\pi e=-e^{-2\alpha}(\alpha_{rr}+2\alpha_r/r+\alpha_r^2/2)\).
The candidate defects are to be contracted using the complex left/right sensitivity.
A corrector target fixed in both endpoints cancels from an endpoint difference. Require
absolute compatibility and a controlled intervention as well as the predicted joint change
within 10%, both site changes within 20%, inward response and cut-phase behaviour.
The full executed pencil difference is a control only. D2 reverses the defect correction
at fixed coefficients and compares independent prediction with a polished pole.

[D] Write \(U=A^{-1}B\), \(S=D+CU\) and let \(L_m\) denote a Hermitian metric work pairing.
Then
\[
\operatorname{Im}_H S=\operatorname{Im}_H D+
U^\dagger\operatorname{Im}_H(L_m A)U+
\operatorname{Im}_H[(C+B^\dagger L_m)U].
\]
A Peano identity for one block does not imply that \(L_m A\) has only physical boundary
work or that \(C=-B^\dagger L_m\). The constraint domain and exterior matter here.
Frozen right-vector work cannot replace the complex left/right prediction. The archived
product and fitted changes in frozen total weak work are −72.10 and +0.06, versus pole
sensitivities −84.32 and −36.41. The fitted comparison is a discriminator.
[Work identity](im_mechanism.md#L16) · [Archived cancellation](im_remainder.md#L30) ·
[Site response](tr_term_attribution.md#L14).

### Candidate treatment and scope

[C] Use one material reconstruction \(H\) and EOS per ray, with the wet interval and
join fixed by that reconstruction. Integrate the second variation of \(-\sqrt{-g}\,e(n)\)
with the conserved material current, pairing the existing displacement trials with
derivatives of a single local metric reconstruction \(h=\sum_j N_j h_j\). Use the
same \(N_j\) in the metric test, including carrier and frame, and the same weighted
panels in both mixed blocks. [D] This enforces mixed reciprocity for arbitrary supplied
coefficients. The metric Green identity and outgoing boundary reaction are separate
requirements. The scratch prototype differentiates the material fit on the native hats.

[D] At a simple root the integral of the most singular response on one cut cell scales
as \(h^q\). Exact weighted moments of a degree \(m\) interpolant of a \(C^{m+1}\) regular
factor give \(O(h^{q+m+1})\) integrated error there, or \(O(h^{q+m})\) per normalised
row. This is conditional on regular-factor regularity and correct cut and EOS segmentation.
It gives no global eigenvalue order for the collocated scheme. Centre and axis use
regular trial powers and natural traces. Each rotating ray uses the same functional with
its own cut. The tail join and continuous EOS breaks partition the integration. A density
jump requires the interface law above.

[C] Nodal points reduce to the native operation only if the nodal stress supplies the
derivative moment including quadrature and carrier. Exact points require \(H\) to follow
the first integral. The interior \(tr\) term cannot be certified by surface transport.
For mapped TOV it is +15.930 total, versus +22.550 total and +25.479 interior for
nodal cell equilibrium. Test nodal, evaluator and mapped TOV at 801 and 802.

[D] Term-wise nodal consistency leaves the other supplies without the shared functional.
A discrete equilibrium on the metric stencil can cancel its background residual if it
shares the divergence and traces. That approach still needs the Euler adjoint and binds
the perturbation method to a specific equilibrium solver. A fitted coordinate map changes
the trial and exterior operators and is ruled out. Earlier centre corrections did not
address this route. A global transpose of the existing collocated metric-fluid coupling
with \(A\) unchanged has already failed the pole check.
[Standing curvature verdict](surface_rows_design.md#L176) ·
[Centre ruling](../core/centre_green.md) · [Global transpose test](im_mechanism.md#L84).

[M] The mapped TOV residual in the Green fixed point decreases from 1601 to 3201.
The spline chain rule does not establish constraint propagation.
[Fixed point](m0_fixed_point.md) · [Surface loads](qnm_m0_im_residual.md) ·
[Value, jet and root split](background_error_split.md).

### Execution order

1. Replay nodal, gb4 and P2 poles to 0.05. Diagnose any mismatch once against the archive.
2. Test the derivative using the archived map, left/right projection and work budget.
3. Run the mirrored variant, six phase/supply pairs and the D4 cases once.
4. Record caller reach, migration and negative results. Package replay, scratch diffs and TSV.

## B. Scratch results

[M] MPA1_SR cell background, MDIV 41, eight perturbation rays and F trials (8,3).
Im, projected shifts and work are in \(10^{-9}\) code units. Im comes from the complex pole.
D0 uses the archived source.

| D0 at 801 | Target | Im | Re | Reduced residual |
|---|---:|---:|---:|---:|
| Nodal | +43.358 | +43.357895 | 2.438511572842 | 1.85e−16 |
| Exact points, nodal metric rows (gb4) | −77.373 | −77.372571 | 2.438511951283 | 8.73e−16 |
| Evaluator everywhere, P2 curvature | −77.05 | −77.054370 | 2.438511951134 | 5.03e−16 |

[M] D0 passes. D1 differentiates the PCHIP enthalpy fit at product sites and the potential
value reconstruction at fitted sites. It replaces the radial advection and fitted material
slopes at fixed weights and retains the geometric lapse term. The exact-input switches
retain native slopes as controls.

| D1 frozen complex left/right response | 801 | 802 |
|---|---:|---:|
| Nodal derivative defect, product | −18.173 | +132.111 |
| Nodal derivative defect, fitted | −28.729 | −32.953 |
| Nodal derivative defect, both | −46.902 | +99.158 |
| Exact-point switch, product | −84.315 | −104.798 |
| Exact-point switch, fitted plus fitted enthalpy | −36.414 | −47.565 |
| Exact-point switch, cut plus join | +0.000 | +47.509 |
| Exact-point switch, all sites | −120.730 | −104.796 |
| Exact points and both slopes, from native nodal | −54.589 | +132.105 |
| Mapped TOV with P2, native slopes | −136.342 | −120.928 |
| Mapped TOV with P2, both slopes | −70.198 | +115.972 |

[M] D1 misses by 61.15% jointly, 78.45% at the product sites and 21.11% at the
fitted sites (marginal miss of the 20% bar). Isolated evaluator product correction and
joint TOV correction increase Im by 66.141 and 66.144 at 801, and by 236.900 and
236.901 at 802. With common slopes the exact-minus-nodal all-site residual is −7.687
at 801 and +32.947 at 802. In the product-only comparison, the same PCHIP slope
gives agreement between the two actions to 0.002 at 801 and 0.009 at 802. That controls
the radial advection coefficient, while the cut and the weak return remain independent.
At 802 the cut and join switch moves \(s_*\) from 0.5000000024291 to 0.4999999999999
with the same 1592 fitted points per ray and 768 total product points. The total density
weight changes from 1355.827753 to 1355.827640 because the cut also fixes the enthalpy
floor. The +47.509 response comes from executing that switch. The slope defect fails
to predict the sign of the product switch at this phase.

| D1 frozen displacement `tr` work | 801 interior | 801 last \(8h\) | 802 interior | 802 last \(8h\) |
|---|---:|---:|---:|---:|
| Native nodal | +25.479 | −2.929 | +12.051 | +8.483 |
| Nodal product derivative | +6.901 | −3.361 | +148.806 | +11.338 |
| Exact product switch | −61.493 | −4.977 | −96.349 | +6.229 |
| Exact product with material slope | +6.910 | −3.361 | +148.797 | +11.338 |
| Cut plus join switch | +25.479 | −2.929 | +53.785 | +9.270 |

[D] At fixed displacement, \(\delta U=A_1^{-1}(\delta B-\delta A\,U_0)\), and the interior
work samples that change through \(q_{rr}\) and \(a_r\).
[M] The independent slope correction changes interior work by −18.579 at 801 and
+136.755 at 802. The exact product switch changes it by −86.972 and −108.400.
The archive's \(R_{rr}\) pairing closes with exact jets while interior `tr` worsens.
The test rules out radial material slope pairing as the explanation of that response.
The metric-side discrete constraint identity remains unmeasured.
[Local `tr` pairing](tr_term_attribution.md#L65).

[M] D2 applies the opposite nodal product correction at 801. At the same abscissae
and weights, predicted \(\delta\mathrm{Im}=+18.172531\), polished \(+18.172004\) (0.0029% error),
and Im reaches +61.529898. Predicted \(\delta\mathrm{Re}=-1.475056{\times}10^{-8}\),
polished \(-1.474977{\times}10^{-8}\). D2 passes its 20% bar.

[M] D3 pairs radial material slopes at both sites. Nodal uses finite-difference curvature.
Evaluator and TOV use P2. The exact TOV supply is the archived tabulation mapped to the
cell donor's compactification radius with its own mass and analytic isotropic jets,
including exterior vacuum. Its material root is \(s_*\simeq0.5000000711\).

| SDIV | Supply | Im | Re | Reduced residual | Pole wall (s) | Process wall (s) | Peak RSS (GiB) |
|---:|---|---:|---:|---:|---:|---:|---:|
| 801 | Nodal | −3.543668 | 2.438511826629 | 2.41e−16 | 24.620 | 25.840 | 1.625 |
| 801 | Evaluator | −10.913255 | 2.438511889143 | 1.35e−16 | 25.969 | 41.339 | 2.037 |
| 801 | Mapped TOV | −26.839603 | 2.438511835670 | 4.31e−16 | 25.844 | 26.950 | 1.908 |
| 802 | Nodal | +151.480405 | 2.438511601948 | 5.82e−16 | 24.506 | 25.737 | 1.839 |
| 802 | Evaluator | +184.222458 | 2.438511639287 | 6.33e−16 | 25.486 | 27.155 | 1.696 |
| 802 | Mapped TOV | +168.295080 | 2.438511585714 | 3.17e−16 | 26.134 | 27.162 | 2.037 |

[M] The evaluator 801 magnitude marginally misses 10. Supply spreads are 23.296 and
32.742, and changing phase moves the three poles by +155.024, +195.136 and +195.135
respectively. Re spread across all six is 1.25e−7 relative. Relative to D0 nodal the
largest Re change is 1.30e−7. The 801 evaluator wall includes the D4 work budget.

[M] **NOT-IDENTIFIED.** D1 fails. D3 improves the evaluator pole's magnitude at 801 and
makes the nodal and evaluator 802 poles larger than the recorded +52.3 nodal baseline.
The paired material derivative leaves a large phase-dependent `tr` contribution.
The algebraic Schwarz symmetry of mixed action blocks is established. Its suitability for
the code's physical constraint subspace and gauge/outgoing rows remains open.

| D4 report only | Supply | Im | Re | Reduced residual | Process wall (s) | RSS (GiB) |
|---|---|---:|---:|---:|---:|---:|
| H1 sphere (10,0) | Evaluator | −16.816154 | 5.630674866796 | 4.52e−16 | 25.337 | 1.339 |
| F \(\chi=0.10\) (8,3) | Nodal | +227.746040 | 2.431328762227 | 1.91e−16 | 31.847 | 1.887 |
| F \(\chi=0.10\) (8,3) | Evaluator | +235.010881 | 2.431328829067 | 1.00e−15 | 33.467 | 2.026 |

[M] Both spin runs reach \(\chi=0.09999995245\), final change \(3.0453{\times}10^{-13}\)
against the \(10^{-12}\) strict stop. D3 801 evaluator work. [Budget](im_remainder.md#L9).

| \(tr\) and induced compression | \(rr\) | EOS \(p\) | EOS \(e\) | Hydrostatic | Gauge | Areal lapse | Lapse identity | Total weak | Background jet | Remainder | Independent gap |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| −6.938211 | −1.978326 | −0.124133 | −0.052122 | −0.00000013 | −1.759214 | −0.263788 | −1.27e−8 | −10.909454 | +0.062526 | +0.143813 | +0.206339 |

[M] Evaluator interior `tr` is +1.494 and the last \(8h\) is −8.432. Peak solve RSS was
2.17 GiB, with zero swapouts. Single-thread jobs ran at most two at once under a 10 GiB guard.
[TSV](surface_pairing_design.tsv) · [Replay archive](surface_pairing_design_evidence.tar.zst) ·
[MD5](surface_pairing_design_evidence.md5).

### Production migration, conditional on identifying the defect

[C] First verify the discrete \(tr/tt\) propagation on the currently assembled \(A^{-1}B\).
An independent weak mass balance at 801 can decide if a metric-side defect warrants the common
action: apply the radial mass test and its differentiated test to the archived frozen mode,
project the residual through the same left dual, and require the registered site split.
If that passes, share one panel and trial-jet operator before changing the coupled rows.
Reuse `surface_product_set`, `surface_moment_rows` and `prepare_local_maps` for panels,
moments and point variation. Delete separate nodal subtraction and the fitted mixed lift
after shared assembly and a homogeneous outgoing constraint are proved. Reuse the band
solve if the new supports fit. Cost scales with panels and local test–trial pairs, and full
cost and bandwidth are unmeasured. The prototype retains 816/768 total product points
and 1588/1592 fitted points per ray at 801/802.

[D] Callers by shared interface (`src/` paths, basenames unambiguous). Fitted quadrature:
`displacement_qnm_mod.f90:254`, `potential_qnm_mod.f90:684`, `axisymmetric_neutral_mod.f90:160`,
`stationary_f_mode_mod.f90:165`. Product quadrature: displacement `:259`, IL `:691`,
stationary f and tide `:167,549`. Point evaluation: displacement `:430`, IL `:750`,
stationary f `:295`. Moment assembly: displacement `:552,601` (both band paths `:1027,1033`),
IL `:1021,1905`, Dirac `:544`, stationary f and tide shared assembly `:913`.
Fluid maps: displacement `:241,276,453`, axisymmetric neutral `:188,206`.
The density trace is common, while scalar/Dirac constraints, neutral or static \(\omega=0\)
and nonradial radiation have their own work forms. These closures, phase boundaries, angular
transport, asymptotic order and a full common action were not tested. The displacement path
refuses a phase transition at `displacement_qnm_mod.f90:125`.

[D] No new Fortran functions or modules. Reuse search and source anchors in the evidence README.
Wolfram scripts under `wolfram/surface_pairing/` are **NOT RUN**. Each has a 30 s wall:
`bianchi_variation.wls`, `radial_mass_work.wls`, `surface_transport.wls`,
`schur_reciprocity.wls`. No production changes or separate prototype patch.
