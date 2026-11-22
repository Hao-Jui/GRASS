# Record: Omega = 0 monopole in maximal slicing + Dirac gauge — scratch prototype (sol xhigh, 2026-11-21)

Dispatcher header: scratch-only prototype, no tracked source change; scratch patch stored beside this record as `qnm_dirac_monopole.patch` (not applied). Strict, loose and kinematic-shift result lines checked by the dispatcher against the logs. Relative links point into the session scratch `dirac0/`, which is not kept.


- **D1** — The elliptic prototype’s bias follows the raw rows or their discretisation. Replacing only the shift row recovered 99.44% of its F error at fixed donor and raw scalar rows. This locates the prototype’s error in its discrete shift treatment. The cause of the original Lorenz bias remains open.
- **D2** — The registered closure is ineligible. It missed accuracy and donor-tolerance bars despite returning a real spectrum.
- **G1 FAIL** — $F=1.398014064781$, $|\Delta F/F_{\rm ref}|=5.10846\times10^{-3}>5\times10^{-5}$.
- **G2 PASS** — $\max |\Im\omega|/|\omega|=0$ for F–H3 and all 9 finite roots. The bar is $3.55271\times10^{-15}$.
- **G3 REPORTED** — The unused spatial trace-free Einstein row has term-relative RMS $1.70788\times10^{-4}$ on the 1,400 interior points. The separately measured $\delta K$ residual is $4.54656\times10^{-3}$.
- **G4 PASS** — Reversing the lapse contribution to the fluid projection moved the nodeless F to $4.410752559838$, a $2.15501$ relative shift versus the $10^{-3}$ bar.
- **G5 FAIL** — Equilibrium tolerance $10^{-7}$ gave $F=1.424656642105$, a $1.90574\times10^{-2}$ drift versus the $10^{-6}$ bar.
- **G6 PASS** — 0 roots in $[3.15,3.95]$. No barred result was marginal.

## Background and equations

The nonrotating `SHOOT_2D` donor used `FIX2='neutral'`, strict tolerance $10^{-12}$, and a $401\times21$ equilibrium. The QNM grid was $401\times8$ with trials $(8,0)$. Spherical assignment sets $2\alpha=\gamma-\rho$ and zero dragging. In the stored metric this makes the determinant-normalised spatial metric the flat spherical reference metric and gives $K_{ij}=0$. [Sphere initialisation](tree/src/core/sphere_mod.f90#L77), [spherical integration](tree/src/theory/spin_integration_mod.f90#L402), [spherical copy](tree/src/theory/rotation_solver_mod.f90#L225), [metric components](tree/src/perturbation/stationary_metric_mod.f90#L140).

Let $N=\sqrt{-g_{tt}}$, $\lambda=i\omega$, $h_{tt}=a\,g_{tt}$, $h_{tr}=\lambda b$ and $h_{ij}=c\,\gamma_{ij}$. Define $Q_{ab}=R_{ab}-8\pi S_{ab}$, $S_{ab}=T_{ab}-g_{ab}T/2$, and
$$
k=\delta K=\frac{D_i\delta\beta^i-\tfrac32\lambda c}{N},
\qquad \delta\beta^r=\frac{h_{tr}}{g_{rr}}.
$$
The sign convention is $K_{ij}=(\mathcal L_\beta\gamma_{ij}-\partial_t\gamma_{ij})/(2N)$. Set the following three reduced combinations to zero.

| Row | Combination formed from the production raw rows |
|---|---|
| Hamiltonian | $\tfrac12\delta(Q_{nn}+\gamma^{ij}Q_{ij})$ |
| Radial momentum | $(\delta Q_{nr}-\tfrac23\,\partial_r k)/\sqrt{g_{rr}}$, divided by $\lambda$ |
| Lapse | $\delta Q_{nn}-\lambda k/N$ |
| Unused row | $\delta(Q^r{}_r-\tfrac12 Q^\theta{}_\theta-\tfrac12 Q^\phi{}_\phi)$ |

The projector is varied with the row. The normal contributes $\delta n^t=h_{tt}/(2N^3)$ and $\delta n^i=-\gamma^{ij}h_{tj}/N$, the spatial inverse contributes $\delta\gamma^{ij}=-h^{ij}$, and the momentum row varies the $g_{rr}^{-1/2}$ factor. The code retains $\delta P\,Q_0$ using the same Ricci contractions for $R_0$. The row routine accepts the monopole jets directly and returns raw $\delta R_{ab}$ before Lorenz-gradient subtraction. [Raw rows](tree/src/qnm/qnm_metric_rows_mod.f90#L44), [displacement matter source](tree/src/qnm/quasiradial/displacement_qnm_mod.f90#L944), [shared curvature](tree/src/perturbation/stationary_metric_mod.f90#L470), [projectors](tree/tests/qnm/dirac_monopole_scratch_mod.f90#L109).

Removing the trace derivatives leaves second-order elliptic radial rows. The scalar rows use static metric columns. The momentum source and $h_{tr}$ share $\lambda$, leaving a real radial matrix for $b$. Production $D_r,D_{rr}$ act on a single spherical ray. At the centre $c'=a'=b=0$. At the outer node $ru'+p u=0$ with $p=1$ for the scalars and $p=2$ for shift. The solve uses unphased jets and real boundary rows. The $1{,}203$-unknown batch used one block factorisation with $3.046\times10^{-13}$ reported solve residual. [Assembly and solve](tree/tests/qnm/dirac_monopole_scratch_mod.f90#L172), [native derivatives](tree/src/qnm/qnm_tensor_grid_mod.f90#L32), [block solver](tree/src/perturbation/perturbation_grid_mod.f90#L288).

The original Gram and quadrature maps enter the affine pencil $K_0-\omega^2(G+M_\beta)$. $K_0$ contains the Cowling, conformal and lapse terms. The odd shift feeds back at $\lambda^2$. Complex `ZGGEV` took the unsymmetrised pencil, with real entries checked before the call. The relative Frobenius antisymmetric parts of stiffness and inertia were $1.46512\times10^{-4}$ and $3.27366\times10^{-6}$. [Projection and pencil](tree/tests/qnm/dirac_monopole_scratch_mod.f90#L336), [production QZ](tree/src/qnm/qnm_mode_mod.f90#L203), [strict log](logs/dirac-strict.log).

## SLy_SRq at $e_c=2\times10^{15}$

The unpatched production F was $1.399947831144323+0.001452534527968i$, a $2.32\times10^{-13}$ relative gap to the registered production value. It is $3.87281\times10^{-3}$ from the same-table F reference. The saved vector drove the raw-row identity. Each residual below is $\sqrt{\sum w\,|{\rm row}|^2/\sum w\,s^2}$ with $w=w_r w_\mu$, $s$ the sum of component magnitudes of $P\delta R,\ -8\pi P\delta S,\ \delta P R_0,\ -8\pi\delta P S_0$, and $s=(|D_i\delta\beta^i|+|\tfrac32\lambda c|)/N$ for $k$. The mask is the 1,400 fluid nodes with $0.05<r/r_e<0.95$ on eight rays. [Base log](logs/base-f.log), [registered mask](tree/records/qnm/qnm_l0_closure_repro.md#L54), [identity log](logs/identity.log).

| F vector | Raw H | Raw radial momentum | Raw lapse | Unused Einstein row | $\delta K$ |
|---|---:|---:|---:|---:|---:|
| Saved production Lorenz | 1.03949e-3 | 1.37293e-3 | 2.43742e-4 | — | — |
| Elliptic prototype | 1.54596e-12 | 9.87140e-6 | 5.96388e-4 | 1.70788e-4 | 4.54656e-3 |
| First-order shift diagnostic | 1.31270e-12 | 9.94418e-6 | 1.40357e-12 | 1.70555e-4 | 4.97987e-15 |

F uses the exact same-table reference. H1–H3 use the archived OscillationTub frequencies converted by $2\pi\sqrt{\mathrm{KAPPA}}/C=7.6910239597752347\times10^{-4}\ {\rm Hz}^{-1}$. All frequencies below are in GRASS code units. [References and conversion](tree/records/qnm/qnm_l0_closure_repro.md#L69).

| Mode | Nodes | Elliptic prototype | OscillationTub | Signed relative error | Areal scratch |
|---|---:|---:|---:|---:|---:|
| F | 0 | 1.398014064781 | 1.405192439512 | −5.10846e-3 | 1.405204621841 |
| H1 | 1 | 5.196636579798 | 5.204285182861 | −1.46967e-3 | 5.204613081710 |
| H2 | 2 | 7.902855374261 | 7.901065824117 | +2.26495e-4 | 7.903235220380 |
| H3 | 3 | 10.410004636168 | 10.399110406252 | +1.04761e-3 | 10.408739027257 |

The two 401-point F errors were comparable on the preregistered $10^{-3}$ scale (strict $5.11\times10^{-3}$, Lorenz $3.87\times10^{-3}$). The single follow-up kept the strict donor, both scalar rows, and the fluid projection fixed and imposed discrete $k=0$ in place of the elliptic shift equation. With $\delta K$ RMS below $10^{-6}$, the announced discriminator was a reduction of at least half the absolute F error. The run returned $F=1.405232849315$, a $2.87575\times10^{-5}$ reference error and 99.44% error reduction. The first-order shift row uses centre regularity as its sole boundary condition. Its exterior decay and donor-tolerance sensitivity remain unverified. [Declared test](plan.md), [trace log](logs/dirac-trace.log).

## Additional cases

| Model | $e_c$ (g cm$^{-3}$) | Radial nodes | F or growth | H1 |
|---|---:|---:|---:|---:|
| SLy_SRq strict | $2.0\times10^{15}$ | 201 | 1.373439579665 | — |
| SLy_SRq strict | $2.0\times10^{15}$ | 801 | 1.404189261104 | — |
| MPA1_SRq | $1.0\times10^{15}$ | 401 | 2.197638375674 | 5.514657219192 |
| N1_K100 | $2.0\times10^{15}$ | 401 | 0.725245988772 | 3.573540204303 |
| N1_K100 unstable | $2.616481053\times10^{15}$ | 401 | 0.152993023358 | — |

For unstable N1_K100 the positive growth rate is $-\Im\omega$, against 0.152985668 (areal) and 0.152663752 (Lorenz). SLy resolution varied the radial count in both donor and QNM grids at fixed angular counts. Each reported case used the elliptic shift row. [Case logs](logs).

## Reproduction and resources

The export used current dev HEAD `cb58665bb4d257a6d846b5712fbc84fe45fc81bd`. The difference from brief HEAD `cbd34b0` is `HANDOFF.md`. Commands ran from the export with `OMP_NUM_THREADS=1`, `VECLIB_MAXIMUM_THREADS=1`, a single lock, a 20-minute cap per command and 10 GiB RSS watchdog. The logs show the exact commands and pre/post swap. Peak measured RSS was 683,687,936 bytes.

```sh
git archive "$revision" | tar -x -C dirac0/tree
cd dirac0/tree
mkdir -p Cont Res
cp tests/CI/para_panel.f90 src/para_panel.f90
cp ../../l0repro/tree/eos/{SLy_SRq,MPA1_SRq,neutral_N1_K100}.dat eos/
shasum -a 256 -c ../logs/eos.sha256
/bin/zsh ../locked.zsh /bin/zsh -ec 'cmake -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build --target grass_lib -j 2'
/bin/zsh ../locked.zsh /bin/zsh ../link.zsh ../inputs/production_root.f90 ../production_root
/bin/zsh ../locked.zsh ../production_root ../inputs/base-one.nml ../logs/production-base-F.bin
git apply ../dirac_monopole.patch
/bin/zsh ../locked.zsh cmake --build build --target grass_lib -j 2
/bin/zsh ../locked.zsh /bin/zsh ../link-dirac.zsh
/bin/zsh ../locked.zsh ../dirac_monopole_cases ../inputs/identity.nml
/bin/zsh ../locked.zsh ../dirac_monopole_cases ../inputs/dirac-strict.nml
```

The remaining runs use their named `inputs/dirac-*.nml` files in the same invocation. EOS fixtures matched the archived hashes. The identity link was repaired by matching the grid’s `intent(inout)`. Prototype compilation was repaired by restoring the existing Lorenz centre phase call and common row-scaling guard in the parameterised assembler. Both failures preceded numerical runs. The patch applied to the baseline files, reproduced all six changed files byte-for-byte, and passed reverse-apply checking. [Patch](dirac_monopole.patch), [fixtures](logs/eos.sha256), [harness diagnoses](plan.md).

| Timed command | Wall s | CPU s (user + sys) | Peak RSS bytes |
|---|---:|---:|---:|
| Base build | 35.09 | 44.66 | 330088448 |
| Identity build | 29.84 | 32.31 | 337592320 |
| Prototype rebuild | 18.69 | 18.35 | 341852160 |
| Production F and vector | 13.86 | 13.55 | 683687936 |
| Lorenz row identity | 0.51 | 0.34 | 26935296 |
| Strict SLy and wrong lapse | 0.48 | 0.38 | 24805376 |
| Loose SLy | 0.34 | 0.33 | 24690688 |
| MPA1 | 0.35 | 0.33 | 25116672 |
| Stable N1 | 0.35 | 0.34 | 24592384 |
| Unstable N1 | 0.34 | 0.33 | 24592384 |
| SLy 201 | 0.25 | 0.24 | 16941056 |
| SLy 801 | 0.58 | 0.57 | 44204032 |
| First-order shift | 0.74 | 0.36 | 24887296 |

## Reuse and scope

- Search used `rg -n 'potential_variation_metric|assemble_qnm_metric_band|solve_block_system|call zggev|delta_K' src` and the existing raw-row callers. The driver adapts `l0repro/inputs/s1a_cases.f90:36–61` for saved-vector input, case control and the Dirac solve. `prepare_displacement_qnm` supplies the production fields and Gram. The production base driver was reused unchanged.
- `monitor_lorenz_projections`, `in_identity_mask` and `monitor_dirac_eigenvector` adapt `l0repro/inputs/metric_identity.f90:51–58,94–116,172–210`. That driver binds its mask and norms to coordinate-component monitoring. The new monitors use the same Lorenz reconstruction via `qnm_mode_mod.f90:1682–1725`, and a direct unphased reconstruction for the monopole. Complex displacement stress calls the production real-displacement body twice (`displacement_qnm_mod.f90:944–999`).
- `tensor_value` unpacks symmetric pair values for the source. The unpacking in `qnm_metric_rows_mod.f90:44–53` is local and also completes spacetime derivatives. `monopole_metric_jets` calls `potential_variation_metric` (`axisymmetric_fluid_rows_mod.f90:102–173`) for diagonal jets and sets the independent $tr$ jet. The nearest pair packer works on outgoing, frame-weighted helicities (`qnm_tensor_grid_mod.f90:215–225`).
- `project_monopole_rows` implements the varied normal projections, distinct from the stationary Hamiltonian diagnostic at `constraint_mod.f90:58–67`. Its background source uses the two equilibrium terms of $S$. The nearest source routine takes first variations (`stationary_metric_mod.f90:451–467`). Background curvature extends the existing contraction in place. `monopole_trace` and `impose_kinematic_trace` supply the first variation and discrete trace equation, whereas `constraint_mod.f90:58–67` uses background $K_{ij}K^{ij}$.
- `run_dirac_monopole` supplies the three-field rows to the parameterised `assemble_qnm_metric_band` (`qnm_tensor_grid_mod.f90:279–471`) and calls `solve_block_system` (`perturbation_grid_mod.f90:288–431`). The earlier `s1a_cases.f90:152–167` integrates a first-order areal lapse and is specific to that scalar equation.
- `form_dirac_pencil` reuses `interp` (`toolkit_mod.f90:188–221`) and the production weak projection (`displacement_qnm_mod.f90:432–449,715–719`) with three separately projected metric responses. `print_dirac_spectrum` uses the existing QZ body for all eigenpairs and `sign_changes` for node counts. The nearest node-counting body consumes one polished vector (`displacement_qnm_mod.f90:816–828`). `require` is a scratch driver assertion.
- Validation covers one interior mask and the listed spherical cases. The unused row is far below the proposed $\mathcal O(10^{-1})$ field-level blocker, with exterior, surface and rotating checks still open. Production landing and symbolic dispatch were outside the completed experiment. The checkout gained no edits, branch, worktree or commit.

## Kinematic-shift variant

**G5 FAIL.** On SLy_SRq at 401 radial nodes, the relative F drift was $9.89955\times10^{-5}$ against the $10^{-6}$ bar, about 99 times the limit. The registered stop took effect at item 1.

| Equilibrium tolerance | F (code units) | Evidence |
|---|---:|---|
| $10^{-12}$ | 1.405232849315347 | [Saved strict result](logs/dirac-trace.log#L30) |
| $10^{-7}$ | 1.405093737557070 | [One loose run](logs/dirac-trace-loose.log#L30) |

The loose case used the existing executable and the kinematic shift selector. Wall 0.34 s, CPU 0.33 s, peak RSS 24,854,528 bytes. [Input](inputs/dirac-trace-loose.nml), [locked run](logs/dirac-trace-loose.log).

## Kinematic-shift variant: gates

- **G1 PASS.** Strict SLy_SRq F was 1.405232849315, with relative error $2.87575\times10^{-5}$ against $5\times10^{-5}$.
- **G2 PASS.** Zero imaginary fraction for F–H3 and all nine finite roots against $16\epsilon_{\rm wp}=3.55271\times10^{-15}$.
- **G3 REPORTED.** On the strict F vector and the 1,400-point mask, the unused Einstein row RMS was $1.70555\times10^{-4}$ and the $\delta K$ RMS was $4.97987\times10^{-15}$.
- **G4 PASS.** The wrong lapse sign moved nodeless F to 4.448541397902, a relative shift of 2.16570 against the $10^{-3}$ bar.
- **G5 FAIL.** The saved $10^{-7}$ donor shifted F by $9.89955\times10^{-5}$ relative, against $10^{-6}$. The signed overtone drifts are below.
- **G6 PASS.** Zero roots in $[3.15,3.95]$. No barred result was marginal. [Strict log](logs/kinematic-strict.log), [saved loose log](logs/dirac-trace-loose.log), [code-unit references](tree/records/qnm/qnm_l0_closure_repro.md#L69).

| Variant case | Nodes | Strict frequency or growth | OscillationTub / signed relative error | $10^{-7}$ frequency / signed relative drift |
|---|---:|---:|---:|---:|
| SLy_SRq 401 F | 0 | 1.405232849315 | 1.405192439512 / +2.87575e-5 | 1.405093737557 / −9.89955e-5 |
| SLy_SRq 401 H1 | 1 | 5.204592363035 | 5.204285182861 / +5.90245e-5 | 5.204485192475 / −2.05915e-5 |
| SLy_SRq 401 H2 | 2 | 7.903201212999 | 7.901065824117 / +2.70266e-4 | 7.903102304482 / −1.25150e-5 |
| SLy_SRq 401 H3 | 3 | 10.408896489311 | 10.399110406252 / +9.41050e-4 | 10.408876310496 / −1.93861e-6 |
| SLy_SRq 201 F | 0 | 1.405776729179 | 1.405192439512 / +4.15808e-4 | — |
| SLy_SRq 801 F | 0 | 1.405104537539 | 1.405192439512 / −6.25551e-5 | — |
| MPA1_SRq $10^{15}$ F / H1 | 0 / 1 | 2.208699565178 / 5.520216413204 | — | — |
| N1_K100 $2\times10^{15}$ F / H1 | 0 / 1 | 0.725245459699 / 3.573500249058 | — | — |
| Unstable N1_K100 growth | 0 | 0.152993153118 | — | — |

Growth is $-\Im\omega$ at $2.616481053\times10^{15}\ {\rm g\,cm^{-3}}$, beside 0.152985668 (areal) and 0.152663752 (Lorenz). [Unstable case](logs/kinematic-unstable.log).

At radial nodes 399, 400 and 401, $r/r_e=(199.0,399.0,1.00000014\times10^9)$ and $|r^2b|/\max_{\rm grid}|r^2b|=(3.99824\times10^{-14},1.59909\times10^{-13},1)$. The raw orthonormal momentum residual was $0.999464$ term-relative RMS on 1,600 vacuum points, including the outer node. These exterior measurements do not establish the intended decay or field-level agreement. [Exterior diagnostic](logs/kinematic-strict.log#L36), [monitor](tree/tests/qnm/dirac_monopole_scratch_mod.f90#L581).

## Donor-tolerance drift

**No tested change removed 90% of the drift.** The fractions below are $1-d/d_{\rm base}$, where $d=|F_{\rm loose}-F_{\rm strict}|/|F_{\rm strict}|$. The scalar and exterior substitutions leave the strict control and each donor's metric RHS in place. The scalar substitution also keeps the loose $\delta P Q_0$ terms and interior kinematic row. [Registered tests](plan.md), [row transfer](tree/tests/qnm/dirac_monopole_scratch_mod.f90#L306), [reductions](logs/kinematic-reductions.log).

| Metric-row change | Strict F / signed reference error | Loose F / signed reference error | Relative drift | Drift removed |
|---|---:|---:|---:|---:|
| Baseline | 1.405232849315 / +2.87575e-5 | 1.405093737557 / −7.02409e-5 | 9.89955e-5 | 0% |
| Omit $\delta P Q_0$ in H and lapse, both donors | 1.405336583399 / +1.02579e-4 | 1.405195529549 / +2.19901e-6 | 1.00370e-4 | −1.38858% |
| Strict interior scalar coefficients on loose donor | 1.405232849315 / +2.87575e-5 | 1.405093385806 / −7.04912e-5 | 9.92458e-5 | −0.252855% |
| Strict exterior rows on loose donor | 1.405232849315 / +2.87575e-5 | 1.405093737557 / −7.02409e-5 | 9.89955e-5 | −4.77e-8% |

Background $Q_0$ on the 1,400-point mask, in the order (term-relative RMS, maximum pointwise relative, maximum absolute):
- **Hamiltonian** — strict $(3.76655{\times}10^{-5},5.93488{\times}10^{-4},8.16105{\times}10^{-3})$, loose $(3.76989{\times}10^{-5},5.93573{\times}10^{-4},8.16684{\times}10^{-3})$.
- **Momentum** — zero everywhere on both donors. Both terms in the normalising scale vanish, so the relative RMS and maximum are undefined.
- **Lapse** — strict $(4.42261{\times}10^{-5},5.37604{\times}10^{-4},9.31140{\times}10^{-3})$, loose $(4.42523{\times}10^{-5},5.37694{\times}10^{-4},9.31595{\times}10^{-3})$. [Strict background](logs/kinematic-omit-strict.log), [loose background](logs/kinematic-omit-loose.log).

**Landing condition unmet.** No change reached $10^{-6}$ drift with strict F error at or below $5\times10^{-5}$.

The new `monopole_grid_point` shares the vacuum branch between assembly and monitoring. `displacement_grid_point` needs a fluid map, and vacuum calls `prepare_point_geometry`. `monitor_background_residual` extends the scratch normal projection to the background Ricci and source terms. The production background Hamiltonian diagnostic has a different equation and norm. `transfer_metric_rows` saves and substitutes only the chosen radial jet coefficients before the existing band assembly. [Grid point](tree/src/qnm/quasiradial/displacement_qnm_mod.f90#L332), [background constraint](tree/src/core/constraint_mod.f90#L58), [band assembly](tree/src/qnm/qnm_tensor_grid_mod.f90#L358).

The driver was relinked against the same library (matching SHA-256) and reused production geometry, raw curvature, fluid projection and block solver. The strict run used 1.75 s wall, 0.38 s CPU and 24,821,760 bytes peak RSS. The maximum run RSS was 44,171,264 bytes at 801 nodes. The single updated patch passed forward and reverse checks. [Patch](dirac_monopole.patch), [run inputs](inputs), [run logs](logs).

## Dispatcher note on convergence (2026-11-21)

F error to the same-table OscillationTub value on SLy_SRq is +4.16e-4 / +2.88e-5 / -6.26e-5 at 201 / 401 / 801 radial nodes for this variant: the 401 value passes the 5e-5 bar at a sign crossing and the 801 value misses it. The areal-gauge scratch closure shows the same pattern (`qnm_l0_closure_repro.md:84-94`; 801: 1.405076940, -8.2e-5 against the same reference). The two constrained closures agree with each other to 2.0e-5 at 801. Whether the common ~1e-4 offset is trial order (8,0), the GRASS background, or the reference is not measured.

## Donor-tolerance drift: ingredients

**Drift follows the displacement matter source.** Replacing that source alone recovered 99.84073% of the F drift, reducing it from $9.899552\times10^{-5}$ to $1.576728\times10^{-7}$ relative. The other seven swaps each recovered less than 0.07% in magnitude. This attribution is for SLy_SRq 401×8 with trials (8,0) and the kinematic shift.

The strict and loose control roots were 1.405232849315 and 1.405093737557. Each row with a frequency replaces one ingredient on the loose donor. Relative drift uses strict F as the denominator. The recovered percentage uses the signed displacement toward strict F. Frobenius changes compare whole blocks from the two unmodified donors, divided by the strict block norm.

| Strict ingredient or baseline block | Hybrid F | Relative drift left | Drift recovered | Relative Frobenius change |
|---|---:|---:|---:|---:|
| S · displacement matter source | 1.405232627748 | 1.576728e-7 | +99.84073% | — |
| K · kinematic shift row | 1.405093730042 | 9.900087e-5 | −0.005402% | — |
| P · lapse projection | 1.405093641549 | 9.906384e-5 | −0.069015% | 5.290905e-3 |
| P · radial conformal projection | 1.405093728816 | 9.900174e-5 | −0.006283% | — |
| P · angular conformal projection | 1.405093720076 | 9.900796e-5 | −0.012566% | — |
| P · shift projection into $M_\beta$ | 1.405093733688 | 9.899827e-5 | −0.002781% | 5.382884e-2 |
| F · Cowling stiffness $K_C$ | 1.405093640275 | 9.906475e-5 | −0.069931% | 2.973461e-8 |
| F · Gram $G$ | 1.405093759631 | 9.897981e-5 | +0.015868% | 2.794878e-8 |
| Conformal stiffness, radial plus angular | — | — | — | 6.402686e-3 |
| Total metric-response stiffness | — | — | — | 1.574909e-3 |

The signed shares total 99.69062%, leaving 0.30938 percentage points in the first-order additivity check. Cowling-only F rose from 3.502828004833 to 3.502828018084, a relative drift of $3.783027\times10^{-9}$. All returned F roots were real and nodeless. [Strict log](logs/ingredient-strict.log), [loose log](logs/ingredient-loose.log).

Native compact and angular nodes matched exactly. The maximum relative fitted-abscissa difference was $8.174650\times10^{-9}$ and the weight norm changed by $1.372592\times10^{-8}$. The radial-normalised trial map differed by $2.966085\times10^{-15}$ on native nodes and by $1.833902\times10^{-6}$ in quadrature. The fractional Gauss abscissae matched exactly. The strict weak projection interpolated the same loose metric profiles at the strict fitted nodes and used strict test maps and weights. The source swap matched native compact nodes and retained the loose metric projectors. The kinematic row was transferred in loose radius units. [Preregistered plan](plan.md).

The single spatial follow-up used the same loose F vector to contract the two saved displacement-source tensors. The fitted surface moved from $s=0.499999999997981$ to $0.499999995910657$, crossing native node 201 at $s=0.499999999500000$. The last supported source node moved from 201 to 200. The production density weights on the last two supported nodes changed from $(1,0.5)$ at 200–201 to $(0.500001436,1.999997129)$ at 199–200. Nodes 199–201 contained 99.99999999997% of the squared diagonal source difference, with its peak at node 200 ($r/r_e=0.9900497493$). The support and weight changes were measured together. [Location log](logs/ingredient-source-location.log), [support](tree/src/qnm/quasiradial/displacement_qnm_mod.f90#L232), [source weighting](tree/src/qnm/quasiradial/displacement_qnm_mod.f90#L988), [surface weights](tree/src/qnm/potential/potential_qnm_mod.f90#L1407).

`solve_dirac_profiles` calls `assemble_qnm_metric_band` and `solve_block_system`. `project_ingredient_source` applies the existing scratch row projection to saved tensors, retaining the production fluid source. `ingredient_root` calls `smallest_qnm_eigenvalue`. The split projection helpers call `displacement_projection_column` and the shared interpolator. The nearest production setup, `prepare_displacement_projection`, bundles metric components into phased helicity maps and cannot isolate these swaps. `compare_source_support` calls `surface_cell_weights` and adds the two-donor reduction. The remaining new helpers orchestrate substitutions, packet I/O and difference norms. [Scratch solve](tree/tests/qnm/dirac_monopole_scratch_mod.f90#L314), [band assembly](tree/src/qnm/qnm_tensor_grid_mod.f90#L279), [block solve](tree/src/perturbation/perturbation_grid_mod.f90#L288), [root solver](tree/src/qnm/qnm_mode_mod.f90#L203), [production projection](tree/src/qnm/quasiradial/displacement_qnm_mod.f90#L432).

One locked Release rebuild at `-j 2` took 35.56 s wall, 45.60 s CPU and 337,559,552 bytes peak RSS. A scratch wrapper intent mismatch required one relink and was corrected before any measurement. The strict and loose runs took 0.46 and 0.30 s wall, with peak RSS 34,111,488 and 44,449,792 bytes. The follow-up took 0.21 s wall without another solve. The updated patch passed forward and reverse checks against the archived export. [Build](logs/ingredient-build.log), [relink](logs/ingredient-relink.log), [patch](dirac_monopole.patch).

## Production Lorenz route: surface-weight swap

**Production drift follows the surface weights.** Swapping native support and weights together removed 99.99879% of the complex drift in A. The reverse swap reproduced 99.99888% by agreement with the loose endpoint and 99.99890% by drift amplitude. Both exceed 90%, so the additional swap was unnecessary.

SLy_SRq at $e_c=2\times10^{15}$, 401×8, trials (8,0), outgoing production pointwise solver. Both controls passed the $10^{-9}$ reproduction bar. The strict relative gap to the quoted reference was $2.321\times10^{-13}$ and the loose gap to the archived full-precision root was zero. The control drift was $1.45610245\times10^{-2}$ complex relative. Each case used the recorded seed for its receiving donor and returned a nodeless root. [Reproduction record](tree/records/qnm/qnm_l0_closure_repro.md#L96), [strict log](logs/production-surface-strict.log), [loose log](logs/production-surface-loose.log).

| Case | Re F | Im F | Relative drift left, complex / Re / Im | Drift removed, complex / Re / Im |
|---|---:|---:|---:|---:|
| Strict control | 1.399947831144 | +0.001452534528 | 0 / 0 / 0 | — |
| Loose control | 1.419695023033 | −0.003605510867 | 1.45610245e-2 / — / — | — |
| A · loose with strict support and weights | 1.399948076475 | +0.001452516819 | 1.75698810e-7 / 1.75242934e-7 / 1.21918980e-5 | 99.998793% / 99.998758% / 99.999650% |
| B · strict with loose support and weights | 1.419694795170 | −0.003605499691 | 1.45608649e-2 / 1.41054999e-2 / 3.48221273 | 0.001096% / 0.001154% / 0.000221% |

Relative drift divides the absolute change from strict F by the strict root magnitude or the corresponding strict component magnitude. Removal is the complement of the residual fraction of the control drift, signed componentwise. Reverse endpoint agreement is $1-|F_B-F_{\rm loose}|/|F_{\rm loose}-F_{\rm strict}|$. B reproduced 99.998846% of the real change and 99.999779% of the imaginary change. [A log](logs/production-surface-a.log), [B log](logs/production-surface-b.log).

| QNM ray | Strict fitted $s$ | Strict last node | Strict weights | Loose fitted $s$ | Loose last node | Loose weights |
|---:|---:|---:|---|---:|---:|---|
| 1 | 0.49999999999798139 | 201 | (1, 0.5) | 0.49999999591065669 | 200 | (0.500001435736, 1.999997128526) |
| 2 | 0.49999999999798145 | 201 | (1, 0.5) | 0.49999999591065669 | 200 | (0.500001435736, 1.999997128526) |
| 3 | 0.49999999999798139 | 201 | (1, 0.5) | 0.49999999591065669 | 200 | (0.500001435736, 1.999997128526) |
| 4 | 0.49999999999798139 | 201 | (1, 0.5) | 0.49999999591065669 | 200 | (0.500001435736, 1.999997128526) |
| 5 | 0.49999999999798139 | 201 | (1, 0.5) | 0.49999999591065669 | 200 | (0.500001435736, 1.999997128526) |
| 6 | 0.49999999999798139 | 201 | (1, 0.5) | 0.49999999591065669 | 200 | (0.500001435736, 1.999997128526) |
| 7 | 0.49999999999798145 | 201 | (1, 0.5) | 0.49999999591065669 | 200 | (0.500001435736, 1.999997128526) |
| 8 | 0.49999999999798139 | 201 | (1, 0.5) | 0.49999999591065669 | 200 | (0.500001435736, 1.999997128526) |

Support and both weights were identical across the eight rays for each donor. Strict fitted $s$ differed by up to $5.5511\times10^{-17}$ and loose fitted $s$ agreed exactly. The ray measurements came from setup, before any solve. [Support](tree/src/qnm/quasiradial/displacement_qnm_mod.f90#L227), [weight call](tree/src/qnm/quasiradial/displacement_qnm_mod.f90#L250), [weight calculation](tree/src/qnm/potential/potential_qnm_mod.f90#L1430).

Both hybrids matched native compact and angular nodes exactly. A's initial setup was refused before solving because the loose node 201 was vacuum. A used the next representable log enthalpy above the EOS floor at the eight newly activated points, with the loose metric and enthalpy gradient. The receiving log enthalpy there was $-6.12224\times10^{-9}$ before applying the floor, and the resulting production maps had $n=6.55347\times10^{-89}$ and $c_s^2=8.21730\times10^{-33}$. B deactivated those points and needed no map initialisation. The joint swap tests support and weights together. [Vacuum refusal](logs/production-surface-a-vacuum-refusal.log), [EOS floor](tree/src/core/eos_mod.f90#L479), [map checks](tree/src/neutral/axisymmetric/axisymmetric_fluid_rows_mod.f90#L207).

Only the scratch `production_root` gained the switch and diagnostics. Its wrapper reuses `prepare_point_geometry`, `uniform_background_enthalpy` and `prepare_local_maps` from the nearest production setup body, which only initialises nodes in its own support. The production matter block, RHS and root solver were called directly. One root solve per case used 13.93–16.64 s wall and at most 690,601,984 bytes RSS. The scratch library hash was unchanged. The updated patch passed forward and reverse checks. [Driver](tree/tests/qnm/production_root.f90#L130), [pointwise calls](tree/src/qnm/quasiradial/displacement_qnm_mod.f90#L639), [plan](plan.md), [patch](dirac_monopole.patch).

## Kinematic shift with production surface moments

**D2.** The donor-tolerance gate now passes. Native SLy_SRq 401 still fails the registered F accuracy gate. With the frozen 1601 donor the F and H1 perturbation errors at 401 are about 30.2 and 21.4 times smaller than the recorded Lorenz errors on the same pair.

**Known answer.** The outgoing pointwise Lorenz control ran first and reproduced $1.4060253213606528-0.00017516827938831735i$ exactly at printed precision. The MDIV 41 SLy control comes from the current `root_own` record for 401×8 and (8,0). The strict SLy background was $e_c=2\times10^{15}$ at tolerance $10^{-12}$. Every equilibrium used MDIV 41. `Pin`, `control log`.

| Gate | SLy_SRq strict at 401 unless indicated | Result |
|---|---|---|
| G1 | F = 1.405370380817, relative error $+1.26631\times10^{-4}$ versus $5\times10^{-5}$ | Fail |
| G2 | $\max \lvert\operatorname{Im}\omega\rvert/\lvert\omega\rvert$ was zero on all nine finite roots versus $3.55271\times10^{-15}$ | Pass |
| G3 | Unused Einstein row RMS $1.72337\times10^{-4}$ and $\delta K$ RMS $4.58746\times10^{-15}$, 1,400 interior points | Reported |
| G4 | Wrong lapse sign gave nodeless F = 4.442165644156, relative move 2.16085 versus $10^{-3}$ | Pass |
| G5 | F at $10^{-7}$ = 1.405370521308, relative drift $9.99677\times10^{-8}$ versus $10^{-6}$ | Pass |
| G6 | Zero roots in [3.15, 3.95] | Pass |

| Strict mode | Nodes | Frequency | Signed relative error |
|---|---:|---:|---:|
| F | 0 | 1.405370380817 | +1.26631e-4 |
| H1 | 1 | 5.204728069777 | +3.50706e-5 |
| H2 | 2 | 7.903377354220 | +2.92559e-4 |
| H3 | 3 | 10.409111280794 | +9.61705e-4 |

| Native SDIV | F | H1 | Signed F error | Signed H1 error | Order from previous grid, F / H1 |
|---:|---:|---:|---:|---:|---:|
| 201 | 1.406043245011 | 5.205498598947 | +6.05473e-4 | +1.83120e-4 | — |
| 401 | 1.405370380817 | 5.204728069777 | +1.26631e-4 | +3.50706e-5 | 2.257 / 2.384 |
| 801 | 1.405233667018 | 5.204611676745 | +2.93394e-5 | +1.27068e-5 | 2.110 / 1.465 |

Use the requested F reference 1.405192439512 and the same-table H1 reference 5.204545543452 from 6767.038525263218 Hz. H2 and H3 retain the earlier brief references. Orders use $\log_2$ of the absolute relative-error ratio. `Same-table H1`, `higher references`, `numerical reduction`.

| Report-only case | F | H1 | Signed relative error, F / H1 |
|---|---:|---:|---:|
| N1_K100 native 401 | 0.725326223502 | 3.573542198247 | +1.83161e-4 / +4.28787e-5 |
| SLy frozen 1601→401 | 1.405214478098 | 5.204597423293 | +1.56837e-5 / +9.96818e-6 |
| SLy frozen Lorenz 1601→401, recorded | — | — | +4.73e-4 / +2.13e-4 |

N1 OscillationTub references are 0.725193396368 and 3.573388975851 in code units. Both reported F/H1 pairs have 0/1 nodes. The frozen case reused the native snapshot with nested restriction and donor jets. Its perturbation-side error is $J_{1601}/R-1$. The native-minus-frozen SLy contributions are $+1.10948\times10^{-4}$ and $+2.51024\times10^{-5}$ relative to reference. The strict 401 exterior momentum term-relative RMS is 0.999370 on 1,600 points. `N1 log`, `frozen log`, `error split`, `exterior log`.

### Port and reproduction

- `displacement_qnm_mod.f90:38,390–410,439` exposes the archived scratch call surfaces and extracts the existing displacement-only row stress into a shared body called by the production RHS. The production setup still computes number-form moments at :258. The metric-induced matter block stays on the production path at :355–387.
- `dirac_monopole_scratch_mod.f90:81–88,123–136,250–276,493–498,948–973` replaces the deleted weights API with that shared body, including vacuum-side deposits, and updates the monitors. `dirac_monopole_cases.f90:36` sets MDIV 41. The kinematic equation, scalar rows, radial stencil, weak fluid projection and QZ selection are as archived.
- `perturbation_grid_mod.f90:17,389–395` reuses the archived frozen-jet hook. `dirac_error_split.f90:156,170,234` reuses snapshot load and native nested restriction, then runs the existing Dirac body. `dirac_gate_summary.f90` reduces the logs with Fortran 2003. The full patch and port diff pass forward checks and byte comparison with the export. `Port diff`, `full scratch patch`.

The fresh archive stayed pinned at `d5f7863f797252415b3db127c867503878e59e3a`. Checkout HEAD moved from `5cc9ce4` to `dfe147f` independently. All builds and runs held the suite lock and recorded zero host swapouts. Lorenz used 16.52 s wall and 693,878,784 bytes peak RSS. Dirac native cases took 0.47–0.76 s wall and the frozen case 0.45 s. Attribution swaps were untriggered. The frozen comparison used only 1601→401. `Build`, `inputs`, `logs`.

Port diff against `d5f7863`: `records/qnm/qnm_dirac_monopole_port.patch`.

## Landing (2026-11-21, base `6d15c70`)

**Landed.** `src/qnm/quasiradial/dirac_qnm_mod.f90` is the kinematic-shift closure with production surface moments, and `solution_properties` calls it whenever `Omega_e == 0` (`src/core/analysis_mod.f90:362`). Rotating stars keep the survey. Roots come from one real generalised eigen-solve of K u = ω²(G + M_β) u (`real_generalized_eigenpairs`, DGGEV). A complex pair or an infinite ω² refuses the spectrum. ω = √μ for μ ≥ 0, and ω = −i√(−μ) for μ < 0. Stable roots therefore have Im ω = 0 and unstable roots Re ω = 0, both by construction. The Cowling term is `prepare_displacement_projection`'s `d0`. The trial set comes from `select_qnm_trial_set`, which the survey also calls. The radial count comes from `quasiradial_grid_nodes()` (the survey's former `grid = [SDIV, 8]`).

| Gate (401×8, trials (8,0), MDIV 41) | Landed value | Result |
|---|---|---|
| SLy_SRq F / H1, relative to the port pins | −1.61e-13 / −5.0e-15 | pass (≤ 1e-10) |
| SLy_SRq H2 / H3, nodes | 7.9033773542203 (2) / 10.409111280794 (3), +4.0e-14 / −4.2e-14 | pass |
| SLy_SRq drift, tolerance 1e-12 → 1e-7 | 9.99675e-8 | pass (≤ 1e-6) |
| SLy_SRq wrong lapse sign, relative F move | 2.16085 | pass (> 1e-3) |
| SLy_SRq roots in [3.15, 3.95] | none | pass |
| N1_K100 2e15 F / H1 | −5.4e-14 / −1.0e-13 | pass |
| N1_K100 drift / wrong lapse | 8.96e-8 / 3.237 | pass |
| N1_K100 2.616481053e15 growth | 0.152525840673321, −3.05e-3 against 0.152993153118 | **fails the 1e-3 bar**; pinned at 1e-10 pending the ruling |
| Complex pairs, Im ω on stable roots, Re ω on unstable roots | none; 0; 0 | pass |

The SLy_SRq runs used a sha256-checked copy of the main checkout's untracked table (7b3478…df48) in the worktree's ignored `eos/`. CTest `test_dirac_qnm{,_loose,_unstable}` holds the N1 rows and the refusals: rotation, non-monopole trials, a refused setup and a scalar-tensor background. It also checks that the `solution_properties` entry returns exactly the roots of the direct solve.

**Growth bar.** MDIV 21 and 41 give the same growth to 3.7e-12 (0.15252584067388 and 0.15252584067332), so MDIV is not the cause. Two inputs changed between the recorded 0.152993153118 and the landed code: MDIV and the switch from surface weights to production surface moments. The shift in ω² is δμ = +1.43e-4 at the unstable star and +1.17e-4 at the stable 2e15 star, which also moved under the port (F 0.725245459699 → 0.725326223502). Near the turning point a relative growth change is δμ/(2|μ|) = 21.5 times an ω² change, so the 1e-3 growth bar tolerates only δμ ≤ 4.7e-5. Attribution to the moments port is inferred from the matching sign and size of δμ; it was not isolated by a swap. For comparison, the current Lorenz survey at the same unstable star gives growth 0.15271834, +1.26e-3 from Dirac.

**Shared-code edits, all bitwise on existing paths.** `linearized_ricci` gains `background_only` (`stationary_metric_mod.f90:479`). `qnm_radial_blocks` gains `radial_fields`, and `assemble_qnm_metric_band` gains `radial_block` (`qnm_tensor_grid_mod.f90:248,282`). `displacement_grid_stress` is extracted from `displacement_grid_rhs`. `select_qnm_trial_set` is extracted from `survey_qnm_band` (`qnm_mode_mod.f90:1614`). `quasiradial_grid_nodes` is added, plus public names in `displacement_qnm_mod`. The unchanged-output rows were run once each with the base and the landed binaries; their stdout is byte-identical apart from timing lines: `test_static_tide`, `test_potential_qnm`, `test_displacement_qnm`, `test_qnm_band_survey` with the Loewner namelist (13 lines, fully identical) and `test_m0_rotating_qnm`.

**Changed pins.** None. `test_quasiradial_block` (N1, 201 nodes, Omega = 0) now takes the Dirac route and stays within its 2e-3 tolerance. Old (Lorenz) and new (Dirac) frequencies against the reference:

| Mode | Reference | Old (Lorenz) | New (Dirac) |
|---|---:|---:|---:|
| F | 1442.45 | 1442.883297 | 1442.867732 (+2.9e-4) |
| H1 | 3953.87 | 3954.556984 | 3954.551864 (+1.7e-4) |
| H2 | 5914.63 | 5915.548269 | 5915.552924 (+1.6e-4) |

The row's wall time fell from 23.5 s to 1.2 s and its peak RSS from 993 MB to 27 MB. Survey coverage through `solution_properties` moves to the new `test_quasiradial_block_rotating` (r_ratio 0.95, surrogate 1, 42.5 s): it pins the (0,0) root 1411.79 Hz at 2e-3 and the equator Omega 347.659 Hz.

**Cost and jump (SLy_SRq 2e15, 401, F + H to 15 kHz, one process per route).** The Dirac route took 0.418 s and peaked at 45.7 MB for the whole process. The Loewner survey took 40.8 s and peaked at 1.96 GB. Dirac minus Lorenz, relative to Lorenz: F Re −4.66e-4 (Lorenz Im/|ω| = −1.25e-4), H1 −2.08e-4, H2 −1.57e-4, H3 +8.67e-5. The survey also returns the two 0-node roots at 3.512 and 3.551; Dirac has none there. Zero host swapouts in every job.

**Exterior momentum row.** It does not enter ω. The Hamiltonian and lapse rows carry coefficients only on the c and a columns (`dirac_qnm_mod.f90:194-207`); the shift column appears only in the δK rows (`:182-189`, centre row b = 0 at `:177`). b reaches the pencil only through the h_tr response on fluid quadrature nodes (`:269-295`). Continuum consistency is to be confirmed by a Codex-written `.wls` (dispatcher-run) on the identities below. Setting: the isotropic Schwarzschild slice γ_ij = ψ⁴ diag(1, r², r² sin²θ), ψ = 1 + M/(2r), lapse N = (1 − M/(2r))/(1 + M/(2r)), background K_ij = 0. Perturbation: vacuum, h_ij = 0 (c = 0, no mass change), δβ^r = β(r), δβ^θ = δβ^φ = 0, δK_ij = (D_iβ_j + D_jβ_i)/(2N) with the record's sign convention (∂_tγ_ij = 0). Each of the following must reduce to zero, computed from the Christoffel symbols of γ:
- (E0) 1 + 2rψ'/ψ − N.
- (E1) D_iβ^i for β = B/(ψ⁶r²), with B constant.
- (E2) δK^r_r + 2B/(ψ⁶r³) and δK^θ_θ + δK^r_r/2 for that β, i.e. the 1/N cancels through (E0).
- (E3) the momentum constraint D_jδK^j_i − D_iδK for i = r, θ, φ for that β.

The interior statement (∂_r(√γ N² δM^r) = 0 from Hamiltonian-constraint propagation, given H = 0, δK = 0, fluid energy conservation and regularity at the centre) is an assumption, not checked symbolically. It is also not established that the measured 0.999 exterior residual is a discrete 1/r tail of c; that remains an interpretation.

The Omega = 0 mode list now covers every real root below 15 kHz plus every unstable root. The output note in `miscellaneous_mod.f90:252` about discretisation-dominated imaginary parts is now wrong at Omega = 0; it is left for the owner. A disposable measurement driver (`route_cost.f90`) and the logs stay in the lane scratch.
