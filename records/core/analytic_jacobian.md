# Prepared analytic Jacobian of the frozen neutral map

Base `8a6630a10323d9a88724c0da15b4ebd4408db1a3`. Scratch prototype for GR, GREEN_CELL and the existing neutral entry points.
$R=T-x_{\mathrm{metric}}$ takes $(\rho,\gamma,\alpha,\omega,H,\Omega,r_e)$. Prepare once per background, then apply the same linear map to every vector.
The formulas differentiate the discrete map on its selected side, to rounding. Costs below count work in units of the corresponding residual stages.

## Tangent rules

- Units, velocity and law. In iteration units vary $r_e\omega,r_e\Omega,r_e^2$. The input metric scale divides out. For $v=(r_e\Omega-r_e\omega)s\sin\theta\exp(-\rho)/(1-s)$, use $2v\dot v$, or zero on the clamped side. Refuse the $v^2=1$ singularity. Differentiate the log floor, the law at the ray-centre angular velocity and the dry Bernoulli anchor. Use $\dot H$ directly on wet nodes. Cost $O(N)$ per application.
- Sources. Apply the existing radial/angular derivatives to metric tangents. Seed the original Padé, geometric-source and matter-prefactor expressions in dual arithmetic to cache local partials. The warm action uses pointwise multiply-adds. Nodal $\dot p,\dot e$ cancel because this route builds the bounded source without nodal matter. Preparation uses 14 local input seeds.
- Cubic geometry. Apply the original cardinal matrices. Freeze wet runs, reflected pieces and their root associations. At a simple root $\dot s_*=-\dot H/H_s$ and $\dot{|H_s|}=\operatorname{sgn}(H_s)(\dot H_s+H_{ss}\dot s_*)$. Turning points use $\dot s_t=-\dot H_s/H_{ss}$. Differentiate the interval widths, positions, reflection and tail distance with these velocities. Six local inputs per wet piece are prepared. Application contracts their cached partials.
- EOS and native hats. Fixed EOS knots in enthalpy. Cached full-row moments enter with zero intrinsic tangent. Differentiate their coordinate rebasing and each clipped row's Horner polynomial in local affine coordinates. A moving knot clip includes the difference of its two row traces times the cut velocity. A same-row narrow clip cancels its width analytically before normalisation. The tail differentiates the factorised power moments, log-density limit and slope. The stationary fallback differentiates the same knot-split Gauss rule and cut brackets.
- Native-hat lift and condensation use the existing linear matrix products, with the product rule for the moving integration bounds and the $z(H)$ Legendre coordinate. On narrow geometry panels, factor the cubic enthalpy differences before dividing and preserve the primal geometry value. The warm action does no EOS search, root solve or moment-tree query.
- Green transport. GR powers on the fixed compactified grid use the same kernel tables and radial transfer. The shared cell contraction accepts tangent prefactors and weights, with `p dlog(r)` and `-q dlog(r)` for moving quadrature nodes and the differentiated compactified measure. It reads the same angular weights, prefix/suffix recurrence and reconstruction. One linear pass, plus moving-node terms in the matter contraction.
- Outputs. Differentiate the Padé divisors in reconstruction and the final dragging division by $r_e$. Reuse the spherical $(\gamma-\rho)/2$ and rotating axis-flatness maps. Subtract the input metric tangent. One reconstruction and one pack.
- Functionals. Reuse `mass_radius` prefactors, the same rays and angular quadrature for $M,M_b$, including the $r_e^3$ factor. This diagnostic takes explicit tangents for the stored velocity, $H_c$ and the law centre. At zero squared velocity the mass tangent selects the clipped side of the square root. The radial baryon compatibility and rotating conservation rows already have local analytic tangents.

At a floor tie use the dry side of `H > H_min`. At an EOS-row tie choose the row selected by `find_cell`. Cache a side for fallback and wet topology. Refuse a stationary fallback tie without a simple interior turning point.
Across a value jump the derivative is of a smooth extension from its own trace. Across an unresolved root/cut, singular slope or absent wet run return the existing refusal status. Reprepare after a background change.

## J1 · frozen action, 401 × 41

Seven central steps $10^{-5}\ldots10^{-8}$ in the existing FD scaling. Compare in the block infinity norm divided by $\max(\lVert Jv\rVert_\infty,\lVert FD_{10^{-8}}\rVert_\infty,\epsilon)$.
Estimate the FD-only floor as the minimum sampled $Ah^2+B/h$. Bound $A$ from the first two FD pair drifts divided by $\Delta h^2$ and $B$ from the last two divided by $\Delta(1/h)$.
Each table entry is the largest direction-wise minimum gap in that field. Worst ratio uses each direction's own floor. Full direction-wise numbers and curves are in the evidence.

| Background | rho | gama | alpha | ww | Worst gap/floor |
|---|---:|---:|---:|---:|---:|
| N1 K100 sphere | 8.15e-9 | 1.10e-9 | 4.57e-9 | 1.11e-16 | 4.91 |
| N1 K100 axis .9 | 8.97e-8 | 2.89e-8 | 8.85e-8 | 4.32e-8 | 3.06 |
| MPA1 axis .7 | 5.95e-8 | 5.17e-8 | 1.22e-7 | 5.31e-8 | 0.894 |

Compact seeded random, metric/enthalpy columns and radius in all cases. Rotating checks also capture the actual fluid-source and GMRES directions.
All fixed-side comparisons meet the 10× bar. The rotating radius columns show truncation and roundoff regimes. Several other curves have irregular or roundoff-dominated steps.
Unrestricted spherical random changes 4,134/4,101 wet selectors at the two $10^{-8}$ evaluations. Its maximum gap/floor is 41.85 across that switch.

| Warm costs | R ms | Jv ms | Prep ms | Jv/R | Prep/R |
|---|---:|---:|---:|---:|---:|
| N1 K100 sphere | 4.141 | 6.073 | 88.349 | 1.467 | 21.34 |
| N1 K100 axis .9 | 15.889 | 6.793 | 698.955 | 0.428 | 43.99 |
| MPA1 axis .7 | 13.789 | 6.529 | 603.210 | 0.473 | 43.75 |

Warm means over 16 actions/residuals and one preparation. The spherical warm action exceeds the design target. The primal reuses coincident-ray products while the cached tangent still contracts each ray.

## J2 · GREEN_CELL neutral solves

Radial 22/22, rotating 23/23, tangent 19/19 on each route. `test_m0_tangent` uses analytic action for physical directions and retains the FD tiny-step refusal, status 2.
Analytic/FD medians across solve calls over 1 s are radial 8.415/12.967 s, rotating 3.118/6.893 s. First solves 8.267/12.970 and 3.220/7.081 s. All call times are bundled.
Analytic/FD roots in g/cm³ are sphere $2.590745604177/2.590745593995\times10^{15}$, axis .99 $2.584530100965/2.584529953179\times10^{15}$.
Axis .8 production $2.458495009662/2.458494931264\times10^{15}$, uniform-$\delta\Omega$ variant $2.458498025924/2.458497974682\times10^{15}$.

## J3 · selected sides and functionals

MPA1 .7, pressure-product row 5467 at $H=0.2140934193466778$. Traces 0.8531023790134513/0.8531023790134524, jump $1.11\times10^{-15}$.
Moment slopes left/tie/right 0.8531023790134511/0.8531023790134521/0.8531023790134522. The tie uses the right row. Both FD slopes 0.8531023788203035, which cannot resolve the jump.
Floor ray 20 node 190, $H_{\min}=1.8973185\times10^{-12}$. In packed residual channel 65551, dry/tie $Jv=0$, wet $Jv=-7.8183\times10^{-8}$ at $H_{\min}+10^{-7}$.
Dry/wet one-sided secants $0/-7.8410\times10^{-8}$, extrapolated jump $-1.8471\times10^{-10}$. Both preparations accept. Reversing the wet direction gives exact oddness. All-dry preparation/application return 3/3 with NaNs.
At the same background $D(M,M_b)=(1.788345418405,1.879409368221)\,M_\odot$. The minimum scaled FD gaps are $3.96\times10^{-11}$ and $5.25\times10^{-12}$.
IEEE flags are present after ordinary equilibrium and after the combined mass and floor probes. The knot probe raises inexact only.

## Production implications

`body_inventory.tsv` in the evidence lists each new or changed routine, prototype LOC and the nearest base body with line number. 2,210 added and 651 removed physical lines including moved expressions, net +1,559.
57 new explicit definitions include 21 prepared/moving routines, 4 primal extractions, 2 EOS dual bridges and 30 AD primitives. The 13 dual instantiations share source. The original linear algorithms serve both paths.
Base anchors below use R = theory/rotation_solver_mod, S = theory/spin_integration_mod, C = theory/cell_green_mod, E = core/eos_product_quadrature_mod and A = core/analysis_mod, under src/.
`frozen_equilibrium_map`, `prepare_frozen_jacobian` reuse R:254. `apply_frozen_jacobian` replaces the action of theory/relaxation_mod:416. `prepare_cell_linearization`, `apply_cell_linearization` extend S:132/452.
`cell_source_prefactors`, `regularize_cell_sources` extract S:641. `cell_mass_prefactors`, `prepare_mass_radius_action`, `apply_mass_radius_action` use A:4. `prepare_mass_rays` extends C:467.
`prepare_matter_ray`, `apply_matter_ray` reuse C:521. `prepare_piece_partials` extends C:611. `polynomial`, `moving_coordinate`, `moving_piece_model`, `geometry_fraction`, `cubic_divided_difference` use C:753.
`moving_local_model`, `local_slope` extend C:765. `profile_slope` uses C:535. `turning_slope` uses tool/toolkit_mod:983. `law_enthalpy_coefficients` extends theory/rotational_law_mod:98.
`pe_at_h_with_slopes` uses core/eos_mod:664 and its Hermite evaluator. `expm1_safe_dual`, `eos_product_values_dual` extend tool/toolkit_mod:98 and E:383.
New AD primitives in tool/ad_mod overload intrinsic +, −, ×, ÷, power, assignment, matmul, sum, min/max and exp/log/sqrt/atan/atanh. `primal` and `tangent` access the former components. The inventory gives each overload.
Shared real/dual bodies are S:44/132/641, A:4, E:57/70/279/325/360/414 (including its nested routines), and theory/rotational_law_mod:74/91/98.
Existing bodies accepting tangent or status inputs are R:254, S:233/452/641/725/778, A:4 and C:410/467/521/535/611/785. Existing neutral changes are radial:41, axisymmetric:91/372 and constraint:115. Existing constructors are tool/ad_mod:15/22.
A full dual pass still needs the primitives and moving-cut rules. Omitting nine dedicated preparation/application routines gives 48 explicit additions with the rest of this design held fixed. It recomputes local coefficients and branches for every vector.
Switch the radial solve, rotating fluid columns and GMRES together. Shooting and enrichment already call these solvers. The GREEN_CELL diagnostic reports the prepared action; the existing FD argument and functional rows serve their original callers.
NODAL FD and primal output compare equal for MPA1 .7 (1,841,420 bytes, MD5 `1c61e4b7d6715fc711743664d3fcf830`). No new selector.
J1/J2 measured before the mass extension, narrow-clip safeguards and status plumbing. Final patch builds and J3 exercises no-wet-run refusal. Differential rotation, near-coincident multi-row clips and singular fallback transitions lack direct validation.
Peak measured run RSS 400,277,504 bytes. Swapouts unchanged at 484,657. The evidence contains logs, TSVs (including `body_inventory.tsv`) and a reproducer script.
Owner ruling 2026-11-27: not landed (gain 1.5-2.2x neutral solve speed vs +1,559 lines; root change 5.7e-8 below every bar). The implementation (`prototype.patch`, `fd_timing.patch`) was removed from the evidence; it survives only in git history at 82f4c56. Reopen with a Newton-type equilibrium solver needing exact Jacobians, or a neutral-point accuracy goal below 1e-7.
