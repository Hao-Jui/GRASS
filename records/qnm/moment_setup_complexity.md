# Whole-fluid product quadrature setup

Base `c825d3c`, 2026-12-01. Share Green radial modes at identical radii first. In the 401×16 survey, repeat misses consumed 21.311 s of 23.706 s. The 16 rotating rays still require their own EOS weights.
The registered counts distinguish requests, evaluations and distinct inputs. Commit `dc26865` preserves the plan.

## Cost of the implemented rule

The three measured quantities below have different scopes. Stage 3 instrumented
`surface_fitted_quadrature`, `surface_product_quadrature` and `prepare_surface_points` separately
(`displacement_qnm_mod.f90:285,290,293`). For the SLy_HP Dirac sphere these took 0.336, **20.189**, 1.245 s.
For the 401×16 rotating survey they took 0.600, **23.346**, 0.840 s. For the 801×16 seeded pole
they took 0.859, **52.580**, 2.270 s. Each constructor ran once. The uninstrumented sphere route
rose from 1.55 to 23.85 s (15.39×), the survey from 80.601 to 108.378 s and the seeded case from
about 27 to 91.20 s. Route totals and component timings are from separate runs. The seeded stack has 6,199/6,201 samples inside
the product constructor. I-cache invalidation and pthread JIT write protection alone account for 1,543/6,201
top frames (24.9%) in `$S/sample-setup.txt`. Trampoline management overlaps the nested Green work.

Let $C_j$ count nonempty wet cells on receiver ray $j$, $C=\sum C_j=O(n_s n_\mu)$,
$M=\mathrm{MDIV}$ count equilibrium source rays, $N=\mathrm{SDIV}$ count equilibrium radial nodes,
$K$ count table intervals and $L$ count retained metric multipoles across routes.
Perturbation sources below refer to `src/perturbation/perturbation_grid_mod.f90` (PG),
EOS to `src/core/eos_product_quadrature_mod.f90` (EQ),
Green to `src/theory/green_evaluation_mod.f90` (GE) and `src/theory/cell_green_mod.f90` (CG).

- **One constructor.** PG:506 prepares the response pair (density or number response, and $e+p$).
  EQ:130–149,183–185 build two ordinary and three refined fixed Gauss rules on a fresh rule,
  plus the tail join and possible Brent solve at the inverse-EOS join. EQ:225–257 samples each
  interval at 12 nodes, once per pair, then builds a locally rebased binary moment tree for degrees 0–6.
  Setup is linear in $K$ at fixed order apart from EOS lookup cost. EQ:381–401 specifies the EOS calls per pair.
  In-table `pe_at_h` shares one enthalpy bracket and two Hermite values. A response also takes an inverse pressure lookup and a derivative; number form adds a number-density lookup. Bracketing costs up to $O(\log K)$ plus the inverse iterations. The analytic tail has its own branch (`eos_mod.f90:359,488,533,692,712,772`).
- **One ray.** PG:513–549 evaluates $H$ at the supplied nodes through `last+2`, one full Green jet at the
  surface, the floor and radial slope. Cell 1 through the last wet cell produce the five-hat rows
  starting at 4 through `min(ns-1,last+3)`. The last few rows can be outside the fluid and still overlap it.
  On the measured sphere, `git diff 2090af6^ 2090af6 -- src/perturbation/perturbation_grid_mod.f90` gives the old first cell as `last-14`: up to 15 cells per ray. The new rule visits 401 (about 27× as many); fixed route work dilutes the ratio to 15.39×.
- **Regular, full, strictly monotone cell.** EQ:441,501–549 makes **64 Green value requests**:
  3 for the classifier cubic, 6 for output enthalpies, 3 internal panel boundaries and $4\times13$
  for geometry. Formula $3+p+(A-1)+Ag$ with $p=6$, $A=4$, $g=13$. One enthalpy range per positive-span
  panel and seven Legendre coefficients per kind, then a seven-component radial contraction. Clipped
  in-table leaves use 9 Horner nodes (degree $11+6=17$), no live EOS lookup; one or two end leaves and
  at most $O(\log K)$ tree nodes per range. Above the table use 12 live pair evaluations per extrapolated
  clip. Flat panels evaluate one pair and skip the 13 Green calls. Rounded empty panels contribute zero.
- **Exceptional cells.** A monotone join adds one knot solve and the tail part. A stationary candidate
  splits at each interior break using Brent (EQ:463–485,558–586); each residual costs one Green call.
  Each nonempty ordinary fallback panel adds 4 Green calls and 4 EOS pairs plus 6 Green calls per nonempty
  condensed tabulated part. For a pure tail the classifier is bypassed: 6 log-enthalpy requests and
  up to 12 more at the same six nodes for the two kinds outside the eight-spacing slope branch, plus
  2 analytic moment-vector constructions (EQ:635–686). No power-rule eigensolve here.
- **One Green request.** PG:567,781; GE:82–94,355–410. Even a scalar cache hit inspects two length-$N$
  grids and reconstructs angular fields. On a new off-node radius, GE:132–239 locates its native cell
  in $O(\log N)$, projects four coefficients over $M$ rays and $L$ modes, builds two partial nonmatter
  kernel rules per present form (two extra for a scalar field), and requests both wet interval pieces on every wet source ray.
  CG:721–760 caches by exact piece inputs; on a miss it calls EQ:412 with a **cubic** callback and six
  fallback Gauss points. This inner quadrature makes no recursive Green calls. CG:802–874 contracts
  each part at six nodes over the active multipoles. At native nodes GE:148–172 reads prefix/suffix sums.
  A full jet also evaluates the local source and its EOS on wet donor rays (GE:283–316).
- **Other setup and row work.** PG:119–151,289–351,389–407 own the fitted rule.
  For $B$ starting panels and $d\le3$ bisections, up to $B(2^d-1)$ tests at 12 EOS responses per test.
  The first ends are Green values, child bounds are averages. Each nonempty final panel gets 4 nodes;
  within the fitted outer layer each calls `gauss_power_rule`, plus one terminal construction before all
  rays. For nonzero exponent it builds a sampled measure, a three-term recurrence, one small dense SVD
  and Christoffel weights (spectral_hub_mod.f90:111–168). For order $m$ and $h$ sampling subpanels, $h(2m+8)$ samples feed $m$ recurrence stages and an $O(m^3)$ SVD; the growing sample arrays are recopied. Level searches and final jets are extra.
  PG:175–192 batches a jet across latitude for every fitted point (through the padded longest ray and surface), then calls `pe_at_h` and `p_at_e_dual`. The $2^d$ belongs to the fitted timer only. PG:586–612 separately packs 6 points per active part,
  requests a full jet and one EOS pair per point. PG:639–665 applies two endpoint weights to at most
  five rows per endpoint per point and channel, including constant and first radial moments; zero
  Green calls in that assembly.

**First count, SLy_HP sphere.** Before the build worktree was retired, two scratch hooks counted the
unmodified constructor's value requests and entries to GE:105. On the 801×16 receiver, 401 wet cells per
ray produced 410,320 scalar requests at 25,617 distinct radii and 391,430 radial-mode cache misses
(including 16 possible surface jets). Ray 1 alone used 25,645 requests and 25,595 misses. Comparing
all 15 other rays to ray 1 by bytes found zero differing cutoffs, coordinates, log enthalpies or weights.
This measures one donor. GE:453 sums all retained even density-potential multipoles even on a declared sphere.
The original angular basis, donor and caller-supplied nodal arrays determine discrete equality.

**Second count, rotating SLy_HP.** On the 401×16 survey with $M=41$, the constructor visited
3,200 wet cells and made 205,224 scalar requests at 13,886 distinct value radii. Including full surface jets,
GE:105 ran **167,230 times at 13,899 distinct missed radii**. Each of the other 15 cutoffs differed from
ray 1. Against ray 1, 72,360 stored weights differed by bytes, maximum absolute 1.00561
on a maximum weight of 2.43708. Sharing weights across rotating rays fails this check.
The timed region from first ray entry through the scratch comparison took 23.706 s. Inside radial misses
it spent 23.396 s, of which 2.085 s were the first miss at each radius. Repeat misses took **21.311 s**.
Changing only radial-mode reuse has an ideal replay estimate of 2.395 s for this loop before changes in
lookup cost, warm entries, derivative upgrades and inner-cache locality. This is a cost attribution from
the existing algorithm, not a measured optimized build.

Commands and evidence (absolute scratch paths, both drivers exit after the successful product construction):

```sh
S=/private/tmp/claude-501/-Users-horay-ptmp-GRASS/a68909b8-7087-4509-85a8-ff66bbbc2839/scratchpad/surfacelayer/s3
D=/private/tmp/grass-moment-cost.ze81yv
rg 'SLOT_SECONDS|SLOT_CALLS' "$S"/runs/{sphere-instr-SLy_HP/qnm,survey-instr/survey,slyhp-100-instr/replay}.log
rg 'sphere-before-SLy_HP|sphere-item1-SLy_HP|survey-before|survey-item1|slyhp-100-item1' "$S/runs/results.txt"
(cd "$D/sphere" && /bin/zsh "$S/../run-locked.zsh" counts.log "$D/crust_chain" SLy_HP 0.000 1.0 1 qnm)
(cd "$D" && /bin/zsh "$S/../run-locked.zsh" "$D/survey/counts.log" /bin/zsh "$D/count_survey.zsh")
rg '^total ns=|^ray_loop_seconds|different_from_ray1' "$D"/{sphere,survey}/counts.log
```

The first count used the now-retired whole-fluid build (its `src` at 9c4a5d5 matches c825d3c).
The second built `grass_lib` from this worktree and linked scratch copies of PG and GE with C++ counters.
Both read copies of the Stage 3 donor restarts, used one thread, exited 0 and did no eigenvalue solve.
The C++ probes record actual callback arguments as exact double keys, GE entries after its cache test,
and bytewise differences over the full product arrays. Only the second probe timed radial misses.
Arithmetic, requests and cache replacement in both builds are production's. Exact-radius reuse has
already been measured for the old narrow support (`records/core/knot_moment_structures.md:58–59`).
GE:42 now holds 8,192 **direct-mapped** slots. Even an associative cache of that size could not retain
a whole ray here. Measured unique radii per cell summed over all cells were 25,618 and 13,887, respectively.

## Intrinsic information and separability

For a tabulated part, use its unit coordinate $t$, six cardinal polynomials $L_i$, and $P(t)=\prod_i(t-t_i)$.
The two native hats are affine in $t$. For any one EOS measure $F$, the sums $A_i=\int L_i\,dF$
determine its action on degree five; $(t-t_i)L_i=c_i P$ with $c_i=[t^5]L_i$ supplies the seventh
scalar $Z=\int P\,dF$. Thus $\int(\alpha+\beta t)L_i\,dF=(\alpha+\beta t_i)A_i+\beta c_i Z$.
The $L_i$ span degrees 0–5 and $P$ has degree 6. Seven independent linear measurements are necessary
and sufficient for this functional on an arbitrary measure with a nonconstant hat. Six unweighted
cardinals alone lose $Z$. EQ:550–553 **already implements this reduction**. At the tail, the six
point-dependent regular prefactors multiply analytic power moments. Downstream trial functions, metric
maps and carriers vary over the six nodes; two scalar cell averages cannot act on all those inputs.
Earlier checks of the hat lift, coordinate translation and projection degree passed (`wolfram/knot_moments/run_all.log`).

The product API writes 72 doubles per $(s,\mu)$ slot including zeros, hence $\Omega(n_s n_\mu)$ memory
traffic. Independent wet-cell functionals require $\Omega(C)$ scalar outputs at fixed polynomial order.
For genuinely identical rays there are only $\Theta(C_1)$ distinct cell outputs; a radial receiver can
consume these directly. A fresh EOS representation reads $\Omega(K)$ independent row data, and arbitrary
unprojected native source data cost $\Omega(NM)$ to read once. A saved equilibrium already owns the
prefix/suffix and EOS tables. No such full read is intrinsic **per query**. General tabulated EOS and a
nonpolynomial Green first integral give no finite exact continuum point-count bound from output dimension.

For the existing discrete rule let $Q$ be scalar callbacks plus surface requests, $U$ distinct exact
radii in one snapshot, $J$ actual radial misses, and $G$ the cost per off-node miss. GE:178–240, CG:261–342
give $G=O(\log N+ML+F L_{\max}\sum_{segments}\sum_{r=1}^{d_G}2^{r+2}
+M_w(T_{piece}+pL))$ for fixed route count and bounded number of monotone pieces.
$F\le2$ nonmatter forms, $M_w\le M$ wet donor rays and $d_G\le5$ (orders 8–128).
$T_{piece}$ includes both splits and EQ range/clip work above, on cheap cubic profiles; cache hits skip
construction. Source coefficients and prefactor matrices are fixed per native cell.
A cold fixed-order evaluation has $O(K\,T_{EOS}+C\log K+Q(N+L_{\max}^2)+\sum_{misses}G)$ work on regular cells, with mean table-sample cost $T_{EOS}$.
Each regular cell contributes $3+p+(A-1)+Ag$ to $Q$. On common full cells the radii depend only on cell index; one set of these points per radial cell suffices for all angles. Ray-specific cuts, flat panels and root iterates contribute their actual distinct radii. Add $O(n_s n_\mu)$ tensor initialization.
The quadratic angular term comes from separate degree recursions (spin_workspace_mod.f90:177–191).
The present radial operator depends on $s$ alone, so $U$ radial vectors suffice, plus curvature upgrades
when a jet first follows a value. This is the distinct-input bound for **black-box replay of this rule**.
It is not a theorem that a different Green representation must cost $U G$. Equatorial reflection is
already used: PG:746–748 keeps positive Gauss latitudes and GE:401 reconstructs at $|\mu|$.

**What the equilibrium can supply.** `spin_integration_mod.f90:246,344` requests $(e+p,p)$ on native rays. CG:649–736 clips and sometimes reflects the equilibrium cubic $H_E$. Its returned weights sum the two hats and omit the node enthalpies (CG:759–760,770–791).
PG:525–549 instead uses receiver latitudes (16 here versus 41 native), fitted floor and slope, both hats, and the point Green first integral $H_P$. Rotation couples $s$ and $\mu$ inside the nonlinear EOS. Grid coincidence alone supplies neither $H_P$ nor the response in EQ:388–400.
Reuse identical $e+p$ leaf polynomials/moments at EQ:238–256 only for the same EOS generation and interval. EQ:168–180 can add a response-only break. A new fit on that subinterval samples the EOS again. Separate discrete interpolants prevent substituting $dp/dH$ for $e+p$.
CG:723 certifies its own inputs. Exchanging full cell outputs would additionally require identical profiles, partitions, normalization, requested kinds and hats. The existing common body is EQ:412. Changing $H_P$ to the native cubic is an approximation.
For $H=(2-s)^2$, $F(H)=H^7$, the panel projection subtracts $(\Delta H)^7 P_7(z)/\binom{14}{7}$ from $F$, with $z\in[-1,1]$. Clipping changes that polynomial. Summing cardinals and hats recovers the constant receiver.
The four-panel integral minus its two four-panel half integrals is the exact rational test in `split_projection.wls` (GL13 integrates these radial polynomials exactly). A nonzero difference disproves an additive primitive for the implemented moving projection. Global prefix subtraction also loses thin-clip precision (`records/core/knot_moment_structures.md:82,85–86`).

## Ranked changes and implementation handoff

1. **Share exact radial modes across the whole constructor. High confidence, both routes.**
   GE:242–255 gives $D_{n\ell}(s)=(r_l/r)^p I_{l,n\ell}+I_{piece,n\ell}
   +(r/r_r)^q O_{r,n\ell}+O_{piece,n\ell}$. Each piece already sums over donor rays.
   The receiver angle appears only after this sum in GE:397–410,453–495. Keep every EOS callback,
   its original $s$ expression, both kinds, all donor rays and all receiver angular reconstructions.
   Extend GE:375–395's existing lookup with a constructor-scoped associative store for actually requested
   radii. Full-key equality plus snapshot identity and derivative availability, invalidation at GE:49–79.
   Keep the current ray and summation order. Do not quantize $s$ or treat a value-only entry as a jet.
   One value/slopes/curvatures store at $L_{\max}=10$ takes $3\times55\times8U$ bytes plus keys,
   about 32.3 MiB sphere or 17.5 MiB survey. These are alternatives to a cell-major schedule using
   a small per-cell dictionary; propose the former first since it preserves callback order.
   Within an immutable batch, reuse the grid validation and the axis/receiver angular bases at GE:373,401–408, including distinct jet basis data. A second lookup body is unnecessary. Exact keys also work for fallback calls whose node schedules diverge.
   Public GE callers outside PG are spin_updates_mod.f90:63 and green_matter_mod.f90:43.
   Exactness target: **bitwise** for successful results and same refusal for bad inputs, including
   same-size grid replacement and fresh state. Reuse the current GE:105 body for every miss.
   First check a frozen product set against the reference and count misses, including warm-cache hits
   and curvature upgrades. Any value difference or $J$ still far above $U$ falsifies the implementation.

2. **Evaluate only the independent radial product for spherical Dirac. High confidence for that receiver.**
   PG:450–462 gives $v^2=(\Omega-\omega)^2 r^2(1-\mu^2)e^{-2\rho}$. On a radial static background
   $v=0$ and $H-H_*=-[(\gamma+\rho)(s)-(\gamma+\rho)(s_*)]/2$. With identical represented
   profiles and boundaries the entire pair of cell weights is ray-independent, including its tail.
   A stronger discrete argument avoids assuming this symmetry: dirac_qnm_mod.f90:80–94,117,150,271,511
   uses only the first **original** latitude for product rows when $\Omega=0$ and the polar trial component
   vanishes. Its Gram, fitted pencil and node counts still use all original latitudes
   (displacement_qnm_mod.f90:319; dirac_qnm_mod.f90:176–192,591–629). Keep every wet radial cell.
   In the private Dirac trial preparation request that product ray from PG:470 via displacement:290,293,
   keeping its physical $\mu(1)$, fitted cutoff and node potentials. Preserve the rejection behavior of
   the general setup. Full product requests, meridional trials at zero spin and rotating callers retain
   all rays. For arbitrary supplied arrays use full validation/fallback; a public partially filled set
   would violate its contract. A one-point Gauss latitude would also change the receiver.
   Exactness target: **bitwise** for consumed data and the radial pencil. An all-angle broadcast for other
   receivers needs an exact certificate, since spin_integration_mod.f90:249–251 retains high $\rho$
   modes. Sphere flag or agreement of surface radii alone is insufficient. Compare ray 1, $K,M$, F and
   the rotating/meridional dispatch. For general broadcast, a sufficient operational certificate is bitwise equality of the nodal inputs, floor, slope and first integral at every callback of the representative ray. Induction then gives identical branch choices. Reopen only for measurable residual cost after 1.

3. **Share cell geometry on distinct radial misses. Exact algebra, payoff requires residual profile.**
   For each donor cell GE:181–193 projects the same four coefficients on every query, and :217 forms
   the same smooth prefactor. Hoist those two quantities into the saved cell state, retaining donor sum order.
   For donors with exactly identical clipped-piece inputs, linearity gives
   $\sum_m b_m\mathcal L_{s,w}(a_m)=\mathcal L_{s,w}(\sum_m b_m a_m)$ per route and mode.
   Group by CG:721–735's exact geometry/profile/serial and reflection, including the wet topology.
   Reuse CG:802's existing contraction; the preprojection may change rounding. Turned, reflected, dry
   and unequal pieces retain their own integrals. Inspect one miss profile after 1; if donor inputs differ
   or preprojection costs as much as the removed contractions, stop. Enthalpy-only calls need no
   $\psi$, axis $\gamma$, $\alpha$ or slopes; GE:453–495 and PG:460 identify the needed components.
   A component mask must preserve cache completeness, failed field reconstruction and CG:321–330's both-side convergence test. Hoisting the same operations targets bitwise equality; regrouping donors is identical to rounding and requires a pencil comparison.

4. **Tail moments across kinds. Exact for the represented analytic measure, small scope.**
   $M_k(q)=\int_0^1t^k(1-ft)^{q-1}dt$. Integrating the derivative of $t^{k+1}(1-ft)^q$ gives
   $(q+k+1)M_k(q+1)=q M_k(q)+(1-f)^q$. The right side adds nonnegative terms, including at $f=1$.
   In EQ:645–676 compute the base vector once for the lowest exponent present and advance once per
   distinct higher exponent. Store the six **raw**, pre-floor-addition $H$ values to use for each
   prefactor with its existing endpoint branch: normally 18 calls become 6. Different roundings of
   the existing alternating sum remain possible; test powers 1 and noninteger, $f$ adjacent to 0, 1/2
   and 1, a clipped join and empty support. Only do this if the tail takes material residual time.

5. **Approximate alternatives. No pole-preserving error certificate yet.** On a regular part of width
   $d$, seven-degree interpolation of $H$ from its endpoints and six existing Gauss nodes replaces the
   52 interior geometry evaluations. The monic node polynomial on $[0,1]$ is
   $t(t-1)P_6(2t-1)/924$. For a single $C^8$ piece, $\epsilon_H\le d^8\|H^{(8)}\|_\infty/(3696\,8!)$,
   plus endpoint/sample rounding amplified by the interpolation Lebesgue constant. Holding the original
   panel bounds, branches and six output enthalpies fixed gives a normalized weight error at most
   $\sum_g |w_g\,\mathrm{hat}\,L_i|\,2\epsilon_H\sup|F_6'|/\Delta H$ per positive-span panel;
   the supremum covers the perturbed $z$ range. True joins, endpoints, classifications and flat panels
   require their original evaluations. Small $\Delta H$, donor faces and EOS knots preclude a uniform
   frequency bound. No experiment while 1 removes most of the measured time; if reopened compare all
   weights on one frozen state first, then both poles. Reuse EQ:57 or toolkit_mod.f90:789 for cardinals.

## Predicted time and decisive runs

Seconds below refer to the product constructor. Route estimates hold the rest of the original timing fixed. No optimized binary was timed.

| Cumulative change | SLy_HP sphere product / route wall | 401×16 survey product / survey timer |
|---|---:|---:|
| Whole-fluid reference, measured in separate runs | 20.189 / 23.85 | 23.346 / 108.378 |
| 1. Same-radius modes | 1.5–3.2 / 5.2–6.9, scenario | about 2.4 / 87.4, ideal replay |
| 2. Eligible radial Dirac receiver | about 1.3–1.6 / 5.0–5.3 | about 2.4 / 87.4 |
| 3. Shared cell geometry; 4. tail shift; 5. geometry interpolation | carry step 2 for each | carry step 1 for each |

Sphere step 1 uses $20.189[1-a+a(25610/391430)]$ for an assumed miss-time share $a=0.90$–$0.99$ and comparable miss costs. Step 2 scales radial work by $25595/391430$ and other per-ray work by $1/16$, with up to 0.3 s for fixed preparation. It requires cheap validation of the private receiver. Survey uses the first-miss time directly. Store overhead and altered locality are unmeasured. For 3–5 only a measured residual component can support an additional saving.

- **Dispatcher now.** From any directory run `/bin/bash /Users/horay/ptmp/GRASS.wt/moment_cost/wolfram/moment_setup/run_all.sh`. Tail shift 30 s, moving projection 45 s, interpolation remainder 30 s, serial, estimated <1 GiB each, 2 GiB watchdog. All three PASSED 2026-12-01 (dispatcher, each through the 2 GiB watchdog, peak RSS 94/186/186 MB): `PASS tail_shift`; `whole_minus_halves = 5461/75470478130544640`, `PASS split_projection` (nonzero: no additive primitive for the moving projection); `PASS interpolation_remainder`. Run directly per script because the runner refuses while any Wolfram kernel exists and an unrelated 15-day-old kernel was present. A failed identity withdraws its dependent claim. The runner prints the log directory.
- **Implementation step 1.** Replay the two count inputs above, before/after on identical saved states. In one paired setup capture status, first/last, $x,w,\log h$ including dry slots, derivative upgrades and misses. Baseline product budget 20–24 s each, reserve 1 GiB per setup. Require byte equality, $J\le U$ plus first-jet upgrades on a cold associative store, and reduced product wall. Check value→jet→value, reset and same-extent replacement on one radius. Existing refusal cases are in `tests/qnm/test_qnm_surface_moments.f90:216–247`.
- **Implementation step 2.** Compare original ray 1, pencil stiffness/inertia, Gram, mode node counts and the unrounded F eigenvalue in the same build. Include zero-spin meridional trials and a malformed unconsumed ray; dispatch/refusal must agree. Use the full constructor when omitted-ray success cannot be established cheaply. Steps 3–4 compare component/hat errors before the physical check; reject a change to either quoted frequency at its reported precision. Step 5 additionally needs the derived smoothness/weight bound and a propagated pencil error, including the imaginary part, before adoption.
- **Physical checks after matching products.** Copy the sphere donor from `$S/../s2/eq/new/SLy_HP/sphere/Res/res.rst` and the rotating donor from `$S/../../slyhp_fmode/gamma158/rotation/Res/res.rst` to separate scratch runs. Use the implementation build's absolute driver paths with `crust_chain SLy_HP 0.000 1.0 1 qnm` (about 24 s, 0.4 GB), and `overtone_roots run.nml` with `$S/runs/slyhp-100-instr/run.nml` (about 91 s, reserve 8 GiB). The 401 survey setup input is `survey_time SLy_HP 0.100 1.0 2.0 401`; its frozen product already discriminates angular sharing. Serialize under the PID lock, one thread.
- Whole-fluid references are $F=2622.093625$ Hz, $\mathrm{Im}=0$, and the $\chi=.10$ seeded root $(2.0130189505064071,7.4252212636745739\,10^{-7})$. Sphere archival output is rounded; retain the baseline binary value for the bitwise test of 1–2. No new eigenvalue solve was run here.
  The drivers warm-shoot from `./Res/res.rst` with `./eos/SLy_HP.dat`. MD5 of the sphere donor, rotating donor and EOS are respectively `6b08cf9d0a90492b30e93eae06ad1f2d`, `cfbffa2e986105adc9214259a5a683fc`, `579eaef5cccd8a128f9c55a43d577f21`. Table and restart inputs can therefore be identified independently of the disposable builds.

Production functions added: zero. Reuse search: `rg -n 'call (surface_product_quadrature|eos_cell_products|green_evaluate)\(' src`. PG:548 and CG:735 already share EQ:412. Keep that owner and GE:105 for all misses.
PG callers are `stationary_f_mode_mod.f90:163,609`, `potential_qnm_mod.f90:758` and `displacement_qnm_mod.f90:290`. All estimates retain the full wet radius, EOS channels and support of each receiver.
