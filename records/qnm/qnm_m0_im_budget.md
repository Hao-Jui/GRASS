# Spherical quasi-radial F pole on MPA1_SR

[M] At BASE `a7c277a`, the largest identified source of the opposite IL and displacement widths on the 1601→801 sphere is the fitted weak integral of the density response. Integrating the same functions on panels fixed to the EOS and interpolation knots moves the outgoing poles from **+17.729973 to +1.676134** (IL) and **−15.239596 to +1.735169** (displacement). All widths and shifts below are in $10^{-6}$ GRASS frequency units unless stated otherwise. The measurements concern the pole, with time dependence $e^{+i\omega t}$.

[M] The primary GRASS donor has nominal $M_b=2$, 1601×41 nodes, eight rays, IL trials (8,2) and displacement (D) trials (5,3). The first IL measurement gives $\omega=2.438480191921688+0.000017729972707i$. Displacement gives $2.438631497047743-0.000015239595836i$. Both are the fundamental branch. The separate outgoing $m=2$ control gives $1.425122767184947+0.000705245167i$. Scratch paths below are relative to `build-test/im_attribution/`, except for BASE paths starting with `src/`, `records/` or `wolfram/` and explicitly identified sibling worktrees. `logs/baseIL.log:24`, `logs/baseD.log:21`, `logs/m2BASE.log`.

## Signed error budget

[M] marks direct measurements, [P] identities and first-order predictions, and [H] unresolved interpretations. In tables, Δ is the change of the pole under the stated intervention. The signs in the contribution columns refer to the original pole.

[P] For the metric equations $Au=Bx$ and the fluid pencil $S=F+CA^{-1}B$, the signed first-order change is $-y^\dagger\Delta Sx/(y^\dagger S'x)$ at a simple pole. $x$ and $y$ are separate right and left modes. The centred frequency difference includes every block. A nonsymmetric test returns $(-1+2i)/3$. Half- and full-strength imaginary Gram loads reproduce both native roots' signed derivatives to $1.7\times10^{-12}$ in Im. Independent polishing tests each measured attribution. `src/qnm/qnm_mode_mod.f90:264`, `probe2.f90:419`, `logs/refIL.log:16`, `logs/calIL1e-5.log:16`, `logs/calD1e-5.log:16`.

[M] The spherical reference width is zero. Each row compares two named discretisations. The contribution to the *starting* pole is the negative of the measured correction, and its share divides by the signed BASE width in that closure. The endpoint is the signed unassigned gap. The algebraic sum of these edge differences also checks the bookkeeping. The physically meaningful closure test is the size of the independently specified endpoint. The shared radial projection changes the starting widths by <$3\times10^{-13}$ in code units.

| Source and intervention, in path order | IL predicted Δ / measured Δ | IL contribution (share) | D predicted Δ / measured Δ | D contribution (share) | Linearisation error IL / D |
|---|---:|---:|---:|---:|---:|
| Fitted weak integral, native → resolved | −16.05365 / −16.05384 | +16.05384 (+90.55%) | +16.97379 / +16.97476 | −16.97476 (+111.39%) | 0.000185 / 0.000973 |
| Equilibrium, GRASS → independent TOV at 1601 | −0.85547 / −0.85546 | +0.85546 (+4.83%) | −0.96781 / −0.96779 | +0.96779 (−6.35%) | 0.000007 / 0.000021 |
| Same TOV profile, donor representation 1601 → 3201 | +0.70499 / +0.70499 | −0.70499 (−3.98%) | +0.72915 / +0.72915 | −0.72915 (+4.78%) | 0.000001 / 0.000001 |
| Fixed TOV donor, receiver 801 → 1601 | −1.34500 / −1.34500 | +1.34500 (+7.59%) | −1.40467 / −1.40468 | +1.40468 (−9.22%) | 0.000004 / 0.000005 |
| Fixed TOV donor, receiver 1601 → 3201 | −0.185182 / −0.185179 | +0.185179 (+1.04%) | −0.175476 / −0.175474 | +0.175474 (−1.15%) | 0.000003 / 0.000002 |
| **Unassigned signed endpoint** | | **−0.004523 (−0.026%)** | | **−0.083624 (+0.549%)** | Reference tests below |

[M] On the unchanged 1601→801 mesh the first two isolated interventions leave **+0.820672/+0.767379**, gaps of **4.63%/5.04%** of the BASE pole. On this endpoint, doubling the EOS sampling changes the predicted poles by +0.00797/+0.00797 and doubling panel order by −0.04601/+0.03093. Changing the background after resolving the weak rule gives a correction +0.02689/−0.02843 different from changing it first. This interaction sets a path-dependence scale for the two shares. `logs/{p,pathRef}path*.log`, `logs/path{Weak,TovWeak,Don,1601,3201}{IL,D}.log`, `logs/endpoint{EOS,Rule}{IL,D}.log`.

[M] At fixed 3201 TOV donor the three receiver widths are +1.525661, +0.180656, −0.004523 (IL) and +1.496526, +0.091850, −0.083624 (D). Both cross zero. The last table column gives the absolute difference between the signed prediction and the independently polished shift. The reference-input tests below estimate a separate uncertainty in the attribution. `logs/ppath{Weak,TovWeak,Don,1601,3201}{IL,D}.log`, `logs/path3201{IL,D}.log:19`.

[P] At the finest endpoint, doubling the independent equilibrium EOS sampling predicts +0.00800/+0.00799. Doubling the weak panel order predicts −0.00564/+0.00547. The EOS shift alone exceeds the magnitude of the final IL width. Its sign is unresolved. The last receiver changes (−0.18518/−0.17547) give a separate sensitivity to mesh choice. These tests measure changes under specified refinements and supply no bound on all finer poles. `logs/fineEndpoint{EOS,Rule}{IL,D}.log`.

## Where the weak-integration error enters

[M] BASE uses one 801-point Gauss–Legendre rule per ray on the whole interval from the centre to the enthalpy cut $s_*$, with nodes $s_*g_i$ and radial weights $s_*w_i$. The reference divides the same interval at interpolation-stencil midpoints and every sixteenth wet EOS knot, including the tail join. It uses four Gauss–Legendre points per panel. On the last panel $[a,s_*]$ the map is $s=s_*-(s_*-a)(1-u)^4$ with its Jacobian. This gives 2,656 active points per ray. The cut, background interpolation and fluid trials agree in both evaluations. At fixed $x$ and $\omega$, the native source $Bx$ and metric solution $A^{-1}Bx$ agree byte for byte in each closure. BASE `src/perturbation/perturbation_grid_mod.f90:78,90,107–108`, `src/tool/toolkit_mod.f90:225`. Scratch rule `tree/src/perturbation/perturbation_grid_mod.f90:138–176`, `logs/pfit4s16D.log:16`, `logs/unchangedField{IL,D}.log`.

[M] Using all 4,201 wet knots changes the predicted shifts by −0.000285/+0.000089 (IL/D). Raising the panel order from four to eight points changes them by −0.0461/+0.0310. Zeroth and first test moments pass to $4\times10^{-14}$ and the analytic terminal test to $10^{-9}$. The two-point rule misses the transformed first moment by $1.88\times10^{-7}$. A redistribution onto 8 or 24 equal panels at the same total node count yields IL +111.1/−75.5 and D −113.6/+84.6. Opposite signs from node redistribution alone support the need for a resolved reference. `logs/pfit{2s16,4s16,8s16,4s1}{IL,D}.log`, `logs/rfitted{8,24}{IL,D}.log`.

[M] The IL baryon equation forms $s\,\delta e$ from the EOS density response and integrates it against the fitted test. Here $s$ is the closure frequency factor `point%s`. The displacement Euler test contains the density-gradient factor $-(\boldsymbol\ell\cdot\boldsymbol\xi_{\rm test})/c_s^2$ multiplying `energy+maps%j*delta_omega`. Replacing only the corresponding matrix increment and polishing gives −16.05365/+16.97820, versus predictions −16.05393/+16.97737. The complementary predicted shifts are +0.00027/−0.00358. A comparable complementary shift, disagreement in sign, or a change in the native metric load would refute the attribution. All three were checked. IL `src/qnm/potential/potential_closure_mod.f90:190,195`, `src/qnm/potential/potential_qnm_mod.f90:1141–1144`. Displacement `src/neutral/axisymmetric/axisymmetric_fluid_rows_mod.f90:180`, `src/qnm/quasiradial/displacement_qnm_mod.f90:707–708,1114`. `logs/{p,r}densityResponse{IL,D}.log`.

| Alternative split of the same weak-rule change | IL predicted / measured | D predicted / measured |
|---|---:|---:|
| $\Delta F$ on the native trial | −16.05479 / −16.05452 | +3.28533 / +3.28543 |
| $\Delta C\,A^{-1}B$ | +0.00114 [P] | +13.68846 / +13.68847 |
| Both increments, frozen at the native pole | −16.05365 / −16.05338 | +16.97379 / +16.97462 |

[M] D thus returns most of this susceptibility error through the metric-dependent weak projection. IL receives it almost entirely in the direct fluid block. The sign of the error depends on the test and trial fields in the two closures. `logs/{p,r}weak{fluid,metric,sum}{IL,D}.log` (repolished entries shown above).

[M] A smooth partition at the tail join gives tail shifts −8.06567/+8.53206 and complementary bulk predictions −7.98803/+8.44199. Narrowing the transition gives tail predictions −6.89450/+7.38282. A one-cell window on the join alone gives −23.13092/+23.96802, with compensating exterior-of-window contributions and a nonzero constant-weight error. The terminal window gives +0.18443/−0.16829 [P]. The measured integrand attribution is stable under the full unwindowed quadrature checks. A separate signed point contribution at the join is undetermined. `logs/{p,r}WeakTail{IL,D}.log`, `logs/pWeakBulkD.log`, `logs/pWeakTailNarrowIL.log`, `logs/rweakjoin{IL,D}.log`, `logs/pweakend{IL,D}.log`.

## Equilibrium and receiver

[M] The GRASS donor comparison fixes central energy density and the 801 receiver. The new 801 and 2401 donors have baryon masses 2.00003274 and 2.00002582. The table gives their widths alongside the two archived donors. Both sequences change from rising to falling to rising. No donor order is identified. At donor 801 the IL displacement has two fitted crossings and one native crossing within the innermost three cells, but its trial-vector overlap with the 1601-donor F exceeds 0.9999999998. `logs/root{IL,D}{801,3201}.log`, `logs/r2401{IL,D}.log`, `logs/donor{801,2401}.log`, `logs/branchFitProfileIL.log`.

| GRASS donor | 801 | 1601 | 2401 | 3201 |
|---|---:|---:|---:|---:|
| IL | +10.86259 | +17.72997 | +15.57817 | +15.63865 |
| D | −22.17740 | −15.23960 | −17.42696 | −17.37147 |

[M] The independent OscillationTub donor matches central energy density, allowing baryon mass to vary. It takes the primary value ($8.6622797046284\times10^{14}$ g cm$^{-3}$) and reproduces the GRASS EOS and its tail. Its stock-table test reproduces the archived mass/radius. Reducing the TOV step from 0.002 to 0.001 km gives $M=2.603365039470,2.603365039537$ km and $R=12.01768274084,12.01768274026$ km. The cross-code comparison uses geometric kilometres and each code’s length conversion. Matching exterior Schwarzschild gives isotropic $r_e=9.23075997$ km, versus GRASS 9.23075918 km. The GRASS first integral agrees with the independent enthalpy to $7.9\times10^{-9}$. The full profiles determine the pole changes. The finite change at fixed central density includes the resulting changes in stellar scales and derivative samples. Native-rule background corrections are −0.882352/−0.939360, giving interactions with the weak integration of +0.02689/−0.02843. `tov_map.f90:31`, `src/core/sphere_mod.f90:140`, `logs/tov-profiles.log:19,27,35`, `logs/{rTovfinerIL,rTovfinerD,pTovDenserD}.log`.

[M] Combining the two equilibrium rows at fixed receiver gives signed contributions +0.15047/+0.23864, or +0.85%/−1.57% of the native poles. The opposite-signed donor representation corrections limit the interpretation of either equilibrium row alone. Halving the independent TOV integration step changes the predicted native-rule background correction by $+6.55\times10^{-12}/+6.45\times10^{-12}$ in code units. `logs/pTov{fine,finer}{IL,D}.log`, `logs/path{Weak,Don}{IL,D}.log`.

[P] Compare two receiver grids on the same donor. If $P$ selects nested field nodes and $u_f=A_f^{-1}B_fx$, the isolated coarse load $d=A_hPu_f-B_hx$ makes the coarse solution exactly $Pu_f$. Contract each disjoint row group with the same $-y^\dagger C_hA_h^{-1}/(y^\dagger S'x)$. The remaining pencil action is $(F_f-F_h)x+C_fu_f-C_hPu_f$. Contracting it with $-y^\dagger/(y^\dagger S'x)$ supplies the weak contribution to the predicted receiver shift. With identical meshes the signed totals are $+2.36\times10^{-12}/-1.98\times10^{-12}$ in code units. `src/perturbation/perturbation_grid_mod.f90:803`, `mesh_hooks.inc:1`, `logs/mesh1601h801f801{IL,D}.log:27`.

| Native donor / receiver change | IL full / metric / weak return [P] | D full / metric / weak return [P] |
|---|---:|---:|
| 1601, 801→1601 | −19.6972 / −2.3069 / −17.3903 | +15.8830 / −2.4066 / +18.2896 |
| 3201, 801→1601 | −19.2447 / −1.8628 / −17.3819 | +16.3633 / −1.9442 / +18.3074 |
| 3201, 801→3201 | −17.5371 / −2.3711 / −15.1659 | +13.4892 / −2.4609 / +15.9501 |

[M] The first row's wet, straddling and dry surface groups give +23.2584,+15.0640,−40.6626 (IL) and +24.8106,+12.6969,−39.9480 (D). Their **signed** sums are −2.34022/−2.44052. Changing each surface load together and repolishing checks those sums. The coarse-hat integral of the fine phased stress, including metric-dependent matter, gives an independent source difference. Subtracting it leaves the metric-side discrepancy conditional on the fine field and that coarse-hat functional. `src/perturbation/perturbation_grid_mod.f90:508,580`, `independent_hat.inc:1`, `logs/mesh1601h801f1601{IL,D}{,Source,LhsInject}.log`.

| Isolated load on the native receiver, 1601 donor | IL predicted / measured Δ | D predicted / measured Δ |
|---|---:|---:|
| Entire surface region | −2.34022 / −2.34023 | −2.44052 / −2.44053 |
| Fine stress on the coarse functional | +0.078460 / +0.078459 | −0.017330 / −0.017331 |
| Surface discrepancy after subtracting that stress | −2.41868 / −2.41869 | −2.42319 / −2.42320 |

[M] The product-source correction is 0.44%/0.11% of the respective BASE width in magnitude. The residual surface metric discrepancy has the same sign for both closures. These rows split one receiver comparison. Their size and sign cannot be added again to the ordered budget. `logs/mesh1601h801f1601{IL,D}{Surface,Lhs,Source}Inject{,Root}.log`.

[P] Splitting the *ordered budget's* first receiver edge, on the common 3201 TOV donor and resolved weak rule, gives the following shares of the original pole. Reverse the sign of each predicted correction for its signed contribution.

| 801→1601 component | IL correction / share | D correction / share |
|---|---:|---:|
| Fine stress on the same coarse hats | +0.08089 / −0.46% | +0.00829 / +0.05% |
| Surface metric discrepancy for that stress | −1.37839 / +7.77% | −1.37967 / −9.05% |
| Other metric rows | −0.00650 / +0.04% | −0.00596 / −0.04% |
| Change in weak functional at fixed restricted field | −0.04101 / +0.23% | −0.02734 / −0.18% |

[M] On this reference the whole surface intervention gives −1.29750/−1.37138 and the conditional metric intervention gives −1.37839/−1.37967 on repolishing. On the distinct native GRASS 3201 donor, substituting the 3201 field’s stress at receiver 801 predicts +0.08650/+0.00111 [P], against +0.07846/−0.01733 on the original donor and 1601 fine field. The signed source estimates depend on that comparison. `logs/tovMesh1601{IL,D}{Surface,Lhs}InjectRoot.log`, `logs/mesh3201h801f3201{IL,D}SourceInject.log`.

[P] The BASE hat deconvolution reconstructs nodal polynomials through degree nine. On one support cell its transpose reproduces constant and linear test functions, with quadratic defect $t-t^2-1/6$ for unit spacing and $t\in[0,1]$. Thus a nonzero higher-moment error is permissible even with exact zeroth and first moments. Its projected size must be measured. `records/qnm/il_surface_package_design.md:136`, `wolfram/verify_hat_deconvolution.wls`, `wolfram/egal_m0_im_budget.wl:22`, `logs/wolfram/weak_hat.log:6`.

[P] On the primary poles, varying only the wet-panel Gauss rule to eight points gives +0.000317/+0.000016. Including the quadratic nodal metric term gives +0.000001/+0.000003. Extending the support by 8 nodes gives −0.000819/−0.001351 and by 24 nodes −0.001046/−0.001964. The fine-field Taylor remainder gives −0.02145/+0.000016. Replacing the deconvolution kernel by the hat kernel matched to the constant-principal-coefficient second difference gives +0.01672/+0.00141. Its convolution with the three-point second difference reproduces every centred production impulse coefficient exactly. The unmatched three-point stencil misses by 0.7222 (`src/core/ope_eq_mod.f90:275`, `logs/principal-hat-check.log:6`). A large signed source-only pole change, checked separately from the metric row load, would overturn the small product-source verdict. `logs/p{panels8,jet2,support8,support24,peano}{IL,D}.log`, `logs/mesh1601h801f1601{IL,D}Jet1.log`.

[M] With identical radial angular content ($k=0$) and $j=8$ both closures give native widths +17.729972/−15.250980. With the resolved weak rule they give +1.676134/+1.824786. Thus the closure difference changes from 32.9810 to 0.14865 in absolute magnitude. On the independent TOV donor at 801 with $j=12$ the widths are +0.820449/+0.863235. The scalar potential and vector displacement use different physical trial functions even at equal polynomial degree. The residual inter-closure difference measures that comparison. At 1601 on the 3201 TOV donor, $j=12$ gives +0.181547/+0.160978. The two closures can measure their difference. They cannot independently identify a shared absolute closure error. `logs/{rad8IL,rad8D,pathWeakIL,rMatchedWeak8D,renrichpathTovWeakIL,renrichpathTovWeakD}.log`.

[P] [M] Eliminating added radial trials by Schur complement predicts the BASE $j\to12$ shifts −0.000831/−0.01188. Independent roots give −0.000951/−0.01343. The spherical angular Schur coupling predicts $1.71\times10^{-26}/4.94\times10^{-25}$ in code units. Projection to $k=0$ agrees with the full spherical pole within $3\times10^{-13}$. A trial-space or angular contribution of order the BASE widths would have persisted in these tests. `logs/penrichrad{8IL,5D}.log`, `logs/rad12{IL,D}.log`, `logs/branch{IL,D}.log:7`.

## Physical work and constraints

[P] In areal radius the mass/current constraint and radial lapse residual enter the integrated radial Euler equation. The former also changes the material compression. The work diagnostic groups these terms once, then adds the remaining pressure and energy terms, equilibrium residual and two Euler-test terms. It was first replayed on the archived 401-node N1 F/H1 data. The readout below uses the same physical mode while changing only the work integration. `records/qnm/qnm_lorenz_spurious_im.md:19,47`, `logs/work-control.log`, `probe2.f90:419`.

| Pole / observer | Direct pole | Mass/current incl. compression | Radial lapse | Euler displacement / gauge test | All work | Work minus pole |
|---|---:|---:|---:|---:|---:|---:|
| IL BASE / panel rule | +17.72997 | +8.94545 | +7.59798 | −0.25554 / −0.21859 | +17.48372 | −0.24626 |
| IL resolved weak rule / panel rule | +1.67613 | −2.30338 | +4.30764 | −0.25506 / −0.21854 | +1.43069 | −0.24544 |
| D BASE / panel rule | −15.23960 | −0.81336 | −0.28619 | −11.94009 / −2.23710 | −15.27666 | −0.03707 |
| D resolved weak rule / panel rule | +1.73517 | −2.56539 | +4.28894 | 0.00000 / −0.02548 | +1.69809 | −0.03707 |

[M] The single global observer missed the BASE widths by +14.2333/+14.1052. An eight-point panel observer gives work-minus-pole gaps −0.43308/−0.06515 on those same modes. The work localises the response to the imposed weak rule. The independent source intervention determines the causal share. `logs/rad8IL.log`, `logs/rad5D.log`, `logs/resolvedWork{5,6}{IL,D}.log:22`, `logs/resolvedWork8native{IL,D}.log`.

[M] On the BASE modes the exterior fixed-areal-radius mass perturbations are $3.74\times10^{-5}/6.07\times10^{-6}$ of the interior normaliser, falling to $1.93\times10^{-6}/1.45\times10^{-6}$ on the resolved-rule modes. The wrong momentum sign gives a residual near one. The manufactured gauge residual is $2.5\times10^{-11}$ and the unit-mass error $1.2\times10^{-16}$. On the panel observer the relative interior/edge Hamiltonian residuals are $6.08\times10^{-6}/0.0123$ (IL) and $4.74\times10^{-4}/0.0121$ (D). Reversing the matter sign gives near one. The Lorenz ratios remain near $6.81\times10^{-4}/6.72\times10^{-4}$ and TT below $10^{-12}$ across the weak-rule change. These observables do not supply independent additive source terms. `charge.f90:61,132`, `logs/resolvedWork{5,6}{IL,D}.log:21,30–32`.

## Competing mechanisms

[P] The centre, outer, angular and monopole tests were ranked by contracted shift before any repolish. The second estimate within each changed pencil uses its directly computed smallest eigenvalue with the same native frequency slope. For the four small rows below its Im differs from the left/right contraction by less than $1.0\times10^{-7}$ in table units. This is a local linearisation check, with no root-based finite-change uncertainty for those rows. Only the interior carrier exceeded the 5% threshold in either closure. `src/qnm/qnm_tensor_grid_mod.f90:455,469`, `logs/p{outer,centre,rays10,gauge,carrier}{IL,D}.log`.

| Intervention | IL shift | D shift | Falsifier tested |
|---|---:|---:|---|
| Fifth instead of sixth terminal difference [P] | −0.002076 | −0.002072 | A shift above the 5% threshold |
| Independent centre derivative [P] | +0.000114 | +0.000114 | A threshold-sized centre-row response |
| Eight to ten rays [P] | +0.00000174 | −0.00000122 | A threshold-sized shift or appreciable angular Schur return |
| Remove readout of a manufactured pure-gauge monopole [P] | +0.000000113 | +0.000108 | Large shift with correct sign convention. Reversing $h_{tr}$ produces a large readout in both closures. |
| Seven-point barycentric metric-to-fitted interpolation [P] | +0.000040 | −0.005482 | A threshold-sized transfer shift |
| Interchange equivalent EOS response formula in the product rows [P] | $-1.3\times10^{-9}$ | $+3.2\times10^{-9}$ | A threshold-sized density-form change |
| Root refinement [P] | $-7.0\times10^{-8}$ | $-9.5\times10^{-8}$ | Signed Newton residual, compressed-pencil backward estimate and projected metric residual all far below threshold |

[M] The gauge control tests one timelike monopole generator. Flipping $h_{tr}$ gives order-unity weak defects. Root backward estimates are $7.01\times10^{-13}/2.19\times10^{-13}$ in **code** units. The projected equal-mesh residuals independently exercise the physical metric solve. `logs/{p,wrong}gauge{IL,D}.log`, `logs/conditioning{IL,D}.log:6`, `logs/ptransfer{IL,D}.log`, `logs/peosweight{IL,D}.log`.

[M] Flattening the interior phase through $s=0.51$, joining it to the native outgoing carrier by $s=0.8$ with a $C^2$ transition, predicts +24.36883/+24.34089. The measured pole changes are +24.37075/+24.34197. Rephase the alternative solved field into the native representation, then apply the native metric operator. The rephased explicit trial-source contractions are below 0.000001, as required by phase cancellation. This control leaves metric-dependent matter in the metric operator. The metric residual in the vacuum interval through $s=0.9$ alone returns +24.34121/+24.34128. On an ordinary native-carrier receiver refinement the exterior response is far smaller. These are changes between representations with identical asymptotic data. `src/qnm/qnm_tensor_grid_mod.f90:138`, `logs/{p,r}carrier{IL,D}.log`, `logs/carrierSplit{IL,D}{All,Source}.log`.

[M] Injecting the vacuum metric load alone gives +24.34211/+24.34205 by repolishing. With the native carrier, 801→1601 predicts just −0.000626/−0.000615 for this same region, or +0.02181/+0.02185 including the far exterior. Keeping the flat interior, transition interval and outgoing exterior identical while changing the join to $C^4$ predicts +0.02572/−0.00228 [P]. The large response specifically tests the alternative $C^2$ vacuum transition. Treating its +24.34 as the BASE carrier contribution would contradict the smoothness control and the native-region defect. `logs/rcarrierSplit{IL,D}Lhsvacuum.log`, `logs/pCarrierC4{IL,D}.log`, `logs/mesh1601h801f1601{IL,D}.log`.

[M] Resolving only the weak quadrature on the original donor leaves the alternative carrier shift at +24.36924/+24.34352. At fixed 3201 TOV donor and resolved weak rule the measured carrier shifts at receivers 801, 1601 and 3201 are +24.34407, +6.08453, +1.52106 (IL) and +24.34333, +6.08509, +1.52123 (D). The two successive ratios give orders 2.00035, 2.00006 and 2.00018, 2.00004 respectively. This order describes the finite difference between carriers. The native widths cross zero over the same three receivers. `logs/{p,r}ResolvedCrosscarrier{IL,D}.log`, `logs/{p,r}carrierResolved{801,1601,3201}{IL,D}.log`.

## Other EOS and rotation

[M] [P] Each entry uses 1601→801 and eight rays. Local pole columns marked [P] use one Newton step and a second residual check. The other columns give signed predictions for one intervention each, with a polished change after a slash where the predictor exceeds 5% of the primary closure's BASE width. SRq denotes MPA1_SRq here. The SLy_SRq donor has central density $2\times10^{15}$ g cm$^{-3}$ and $M_b=2.37020$. `logs/{ref*,thinLinearSRq*,pN1*,pSLy*,meshLocal*Fine,donorSLy}.log`.

| EOS and closure | BASE width | Weak integral | FD-matched hats | Product panels 4→8 | Receiver 801→1601 |
|---|---:|---:|---:|---:|---:|
| SRq IL | −1.380257 [M] | +0.00094 | −0.04736 | — | — |
| SRq D | −1.453850 [M] | −0.00145 | −0.06454 | — | — |
| N1 IL | +0.001143 [P] | −0.00001 | +0.00001 | −1.40e−07 | −0.00264 |
| N1 D | +0.017498 [P] | +0.00002 | −0.00001 | +4.59e−11 | −0.00386 |
| SLy IL | −0.529642 [P] | −0.00093 | −0.00656 | −5.40e−08 | +0.07939 |
| SLy D | −0.694079 [P] | +0.00085 | −0.01152 | +7.34e−10 | +0.09169 |

[P] The remaining imaginary Newton corrections at the reported N1 and SLy poles are +1.03e−07/−9.36e−09 and +0.000316/−2.29e−07 (IL/D). The threshold for polishing a local intervention is 0.88650/0.76198 in these units. A dash denotes a comparison outside the registered local tests. `logs/ref{N1,SLy}{IL,D}.log`.

[P] The same weak-rule change gives a shift below 0.0015 in magnitude on all six local poles. The largest of the N1 and SLy interventions is the SLy displacement receiver change, +0.09169. All are below the registered polishing threshold. `logs/{thinLinearSRq*,pN1weak*,pSLyweak*,meshLocal*Fine}.log`.

[M] The archived N1 displacement result +0.020973 used (8,0). At its logged frequency the same scratch pencil gives an imaginary Newton correction $-2.2\times10^{-15}$ in code units. Using the primary D trials (5,3) gives +0.017498 [P]. Both read the same restart. On MPA1_SRq, the fourth-power terminal transformation places one fitted D point $2.06\times10^{-14}$ inside the numerical cut with enthalpy at its floor and $n=c_s^2=0$. The local-map refusal was reproduced. An ordinary four-point rule on that regular terminal panel succeeds and gives the same IL shift as the transformed control. N1/SLy use the ordinary terminal coordinate. sibling `GRASS.wt/surface_unify/build-test/surface_unify/phaseB/g2-n1/root.nml`, `logs/{n1ArchivedTrialD,refN1D,diagnoseThinSRqD,thinLinearSRqD,thinLinearSRqIL,pSRqweakIL}.log`.

[M] At $\chi=0.20$, $r_p/r_e=0.964946$, $\Omega=0.301130$ in code units and $T/|W|=0.0109642$. The minimum of $|\Re s|-\kappa$ on native/fitted wet points is +2.56736/+2.56732 at the IL pole. Both F roots have zero equatorial crossings. The higher real D frequency lies outside the same band. On BASE they give $\Re\omega=2.41099228/2.41111199$ and widths +10.66361/−6.85745. The resolved weak rule gives +2.92864/+1.43187, changes −7.73497/+8.28932 against predictions −7.73477/+8.28891. The opposite signed weak-integral responses persist at this spin. A spherical zero-width reference and a TOV substitution do not apply to the rotating widths. `src/qnm/potential/potential_closure_mod.f90:205`, `logs/spinIL.log:15,19–20`, `logs/spinD.log`, `logs/{p,r}spinweak{IL,D}.log`.

[M] The rotating density-only predictor gives −7.73522/+8.28390. Isolating that increment gives −7.73532/+8.28419 in the polished poles. The complementary increments predict +0.00045/+0.00501. At fixed rotating donor, a receiver change to 1601 predicts −9.11689/+9.59760 [P]. The isolated surface metric-plus-source loads give −0.05523/−0.04757 by repolishing, with fine stress +0.03528/+0.04388 and remaining metric discrepancy −0.09050/−0.09145 [P]. Thus the weak density error survives rotation. The magnitude of the excess relative to the true rotating width remains unknown. `logs/{p,r}spinDensityResponse{IL,D}.log`, `logs/pspinDensityRest{IL,D}.log`, `logs/spinMetric{IL,D}{Fine,SurfaceInjectRoot,LhsInject,SourceInject}.log`.

## Verification and scope

[H] The ordered differences assign the measured BASE width relative to the stated finite-mesh reference. Absolute error common to both closures, an exhaustive monopole-gauge bound and the allocation of the last receiver increment among individual rows are unresolved. Changing which independent intervention comes first changes its share by the measured interaction above. Only one rotating member was tested. Its physical damping and behaviour inside the inertial band are undetermined.

[M] The dispatcher ran all nine identities in fresh Wolfram kernels under the RSS watchdog. Each exited 0. The consolidated `wolfram/egal_m0_im_budget.wl` selects one identity by name, with the tested expressions and exit predicates preserved. Line 6 of each cited log contains the result, and line 8 records the process exit.

| Identity | Exact result and control | Evidence |
|---|---|---|
| Simple pole derivative | Residual 0. Reversing the shift sign leaves $-2b/a$. | `logs/wolfram/pole_shift.log:6` |
| Dual hat moments | Constant and linear defects 0. Quadratic defect $t-t^2-1/6$. | `logs/wolfram/weak_hat.log:6` |
| Metric Taylor remainder | Subtracting the quadratic and cubic remainders leaves 0. The quadratic coefficient is $(s-a)^2$. | `logs/wolfram/jet_remainder.log:6` |
| Straddling surface row | Leading coefficient residual 0 and both surface traces 0. Doubling the amplitude gives residual 1. | `logs/wolfram/straddling_row.log:6` |
| Restricted metric equations | The two-component residual vanishes. Keeping the right-hand side alone leaves a nonzero defect. | `logs/wolfram/restricted_metric.log:6` |
| Monopole charge | Both gauge shifts vanish, as does the residual after separating the background mass slope. | `logs/wolfram/monopole_charge.log:6` |
| Material compression | The proper-volume residual and both thermodynamic regrouping residuals vanish. | `logs/wolfram/compression_group.log:6` |
| Radial Euler work | The imaginary work residual vanishes with independent background derivative data. | `logs/wolfram/radial_work.log:6` |
| Carrier phase split | The resolvent residual vanishes. Omitting the metric-operator term loses $(-53-96i)/37$ in the manufactured example. | `logs/wolfram/phase_split.log:6` |

| Attribution that could fail | Discriminating observation | Result |
|---|---|---|
| Density-response integration dominates the BASE widths | Repolish with that increment alone. Check the complementary increment and compare the two unchanged native metric solves byte for byte. | Correct signed shift in both poles. Complement below 0.004. |
| The equilibrium share is smaller than the weak-integral share | Compare independent 1-D equilibrium, its step size, donor sampling and the reverse intervention order at the same receiver. | The independent TOV substitution shifts each pole by less than 1.0. Resampling that TOV shifts each by less than 0.74. The four native donors give no single order. |
| The surface residual is chiefly on the metric side of this comparison | Integrate the fine stress on coarse hats. Apply the source-only load and the remainder separately. | Native measured source-only magnitudes below 0.08, residual magnitudes above 2.4. |
| The signed budget closes for both closures | Compare the independently polished spherical endpoint with zero. Vary the final EOS sampling and panel order. | Both nominal gaps below 0.6% of BASE. Each tested reference change is below 0.06% of BASE. |

[M] Reuse was checked with `rg -n 'surface_moment_rows|surface_fitted_quadrature|smallest_qnm_eigenvalue|solve_block_system|classify_qnm_root' src` and the sibling harness searches. All variants and instruments ran in scratch. The IL monopole admission, trial and displacement reconstruction were ported from sibling `GRASS.wt/il_m0/build-test/il_m0` onto BASE. The primary displacement control uses the existing `surface_unify` replay. Gauge, charge and grouped radial work reuse `archive/{gauge,charge,charge_check,work_grouped}.f90`. `classify_qnm_root` supplies the Lorenz and TT observables.

| Added scratch bodies or extensions | Closest existing calculation and added diagnostic |
|---|---|
| `modal_probe`, `sample_pencil`, `shifted_value`, `displacement_columns`, `read_vector` | `src/qnm/qnm_mode_mod.f90:264,360` and predecessor replay. Keep matched left/right trials, project a specified block, compare the predicted shift to the direct root. |
| `budget_sample`, `collect_hat_load`, `record_matter_remainder`, `prepare_meter`, `save_meter_field`, `prepare_mesh_sample`, `finish_mesh_sample` | `src/perturbation/perturbation_grid_mod.f90:508,803`, `src/qnm/qnm_tensor_grid_mod.f90:694`. Existing product integration, derivatives, block multiplication and solves supply independent fine samples and isolated row loads. |
| `il_work_sample`, `set_gauge_template`, `displacement_projection_column` observer, `smooth_phase` | `archive/work_grouped.f90:2`, `archive/gauge.f90`, `src/qnm/quasiradial/displacement_qnm_mod.f90:693`, `src/qnm/qnm_tensor_grid_mod.f90:138`. Matched fields for weak readout, local gauge tests and a carrier identical in the exterior. |
| `apply_tov_profile`, fitted-rule and moment extensions | `src/core/sphere_mod.f90:140`, `src/perturbation/perturbation_grid_mod.f90:58,508`. Convert the independent TOV output to the existing donor representation and reuse the existing integrands. |

[M] Reproduction inputs are the raw TSV's job, reference and control fields. `ruby run_case.rb` prepares the scratch namelist from those quantities. `bash job.sh` serialises and watches each numerical job. The fixed 1-D controls and scratch build have separate commands in their logs. The TSV reports canonical frequencies in code units. F and H1 in the old and new controls are distinct branches.

[M] The BASE IL command from `jobs/baseIL/` is `../../build/tests/test_potential_qnm root.nml il_rot_f`. The displacement command from `jobs/baseD/` is `../../displacement_replay root.nml`. The isolated D density test runs `../../probe2 job.nml` from `jobs/rdensityResponseD/` with its saved density-only increment. The TSV carries both components of the frequency passed to the probe. `logs/{baseIL,baseD,rdensityResponseD}.log:3`.
