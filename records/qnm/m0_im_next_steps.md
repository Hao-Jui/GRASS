# What sets the spherical F-mode width after the receiver-jet change?

**Decision.** Fund one diagnostic on the 401-point receiver to locate the equilibrium contribution to the complex pole. Defer production changes.
The combined donor and receiver change reduced the spherical error by 19.85× at 401 and 8.55× at 801. The measured donor map requires zero spin, and the measured receiver layout runs out of uniform cells on the rotating sequence and below 100 points.

## Six direct pole measurements

MPA1_SR, zero spin, fixed central energy density, 1601 × 41 donor, eight perturbation rays, displacement (5,3), P0 receiver jets and the working five-hat moments throughout. Im is in **10⁻⁶ code units** unless specified. Positive and negative signs refer to the outgoing pole with exp(+iωt). Its exact spherical Im is zero.

| Donor and receiver | [M] Im 401 | [M] Im 801 | [M] Re 401 | [M] Re 801 | [D] Re error, ppm 401 / 801 |
|---|---:|---:|---:|---:|---:|
| GRASS, uniform (saved) | +0.752114 | −0.628707 | 2.438592008 | 2.438595447 | +35.22 / +36.63 |
| Matched TOV, uniform (M1/M2) | +1.361342 | +0.030016 | 2.438580628 | 2.438583965 | +30.56 / +31.92 |
| GRASS, redistributed (M3/M4) | −0.693500 | −0.750714 | 2.438595560 | 2.438595742 | +36.68 / +36.75 |
| Matched TOV, redistributed (M5/M6) | −0.037893 | −0.073498 | 2.438584079 | 2.438584221 | +31.97 / +32.03 |

[M] The GRASS controls are in `build-test/five_hat/logs/G2a.tsv:2–3`. The independent OscillationTub Re is 2.438506118766213 (`qnm_f_spin_mpa1.tsv:23–26`). New values are the `POLE` lines in the six logs specified below.

- M1/M2 asked whether swapping the whole donor improves each uniform receiver and whether the sign change survives. The shifts were +0.609228 / +0.658723. Both TOV poles are positive.
- M3/M4 asked whether the same number of nodes, redistributed on the GRASS donor, improves both endpoints. The shifts were −1.445614 / −0.122007. Both poles are negative. The coarser |Im| improves by 7.8% while its Re error grows.
- M5/M6 were conditional on the separate changes helping at different resolutions. They tested the joint endpoint directly. Its shifts from native were −0.790007 / +0.555209. The interactions (joint shift minus both individual shifts) were +0.046379 / +0.018493.

## Signed error budget

[D] Take the path GRASS uniform → TOV uniform → TOV redistributed. Each contribution to the starting error is **source minus endpoint**. Only the first three rows below add. The subsequent rows locate effects or give independent controls. A question mark denotes an unidentified signed contribution to the present pole.

| Contribution | 401 | 801 | Evidence and dependence on spacing |
|---|---:|---:|---|
| Whole equilibrium at fixed uniform receiver | −0.609228 | −0.658723 | [M] M1/M2. Includes potentials, first-integral fluid, mass, isotropic radius and exterior. Fixed central density allows baryon mass to move. Pole order unknown. |
| Radial receiver change on fixed TOV | +1.399235 | +0.103514 | [M] M1−M5 / M2−M6. Tied to the specified node transfer, including new jets, cut rows, weak return and exterior thinning. Centred smooth D1/D2 are sixth order, one-sided D2 fifth. No measured full-pole order. |
| Remaining TOV, redistributed | −0.037893 | −0.073498 | [M] M5/M6. Finite TOV sampling, trials and the rest of the discrete outgoing problem remain here. |
| Equilibrium bulk / surface layer | ? / ? | ? / ? | The whole-profile map changes both plus the scales in the outgoing phase (`tov_map.f90:52–75`, archive below). Spherical mass/radius had order two in a separate donor audit. No corresponding Im order or signed regional split here (`equilibrium_donor_audit.md:28–34`, `qnm_m0_im_budget.md:50–59`). |
| Equilibrium angular variation | 0 | 0 | [D] Copying the equatorial metric onto all rays is an identity on this sphere (`rotation_solver_mod.f90:110–111,236–242`, [M] `qnm_m0_im_residual.tsv:41–42`). [C] Angular quadrature could bias all radial columns equally. The old 8→12 sine-quadrature control projected +0.000138 at 801 (TSV:78). Its present sign/order is unknown. |
| Perturbation bulk / surface rows separately | ? / ? | ? / ? | [M] GRASS redistribution shifts −1.445614 / −0.122007. Earlier exterior thinning alone projected −6.71e−14 **code** at TOV R1601. Neither isolates the current wet rows. Before P0 the surface-only 401→801 projected −9.126887 and 801→1601 polished −2.440491 (`qnm_m0_im_residual.md:28,42–52,76–89`). |
| Surface moments and background jets | ? | ? | [M] Nine→five on P0 shifted −0.016985 / +0.001380. [D] Five hats remove the constant principal mismatch. For q=1.25 the consistent-jet model leaves variable-coefficient and matter-moment terms of order h^(q+2)=h^3.25 under a smooth adjoint. The injected-jet h^(q+1) term is suppressed. This is a surface model order (`surface_rows_design.md:65–82,133,278`, `five_hat_prediction_audit.md:26–37`). |
| Radial / angular trial truncation | ? / ? | ? / ? | [M] P0 with nine hats, (5,3)→(12,0), shifted +0.114672 / +0.073778 (`coarse_jets_evidence.tar.zst::logs/G2bc-table.tsv:2–6`). Before P0 at 801, radial 5→8→12 gave +0.071817 then +0.000971. The angular Schur shift was below 6e−25 code and 8→10 rays gave −1.29e−12 code. Fixed trial degree has no assigned h-order (`qnm_m0_im_residual.md:89–90`). |
| Exterior and gauge closure | ? | ? | [M] Old fixed-donor 801→1601 exterior rows below the boundary polished +0.042821, outer row projected −0.020968. Removing one manufactured residual-gauge readout projected +0.000108. No present absolute shift/order. Native analytic Schwarzschild selected the required columns in 30/30 cases, with one near-zone angle bar missed (`qnm_m0_im_residual.md:46–49`, `qnm_m0_im_budget.md:119–131`, `qnm_lorenz_exterior_step1.md:3–9`). |
| Physical constraint content of the metric feedback | ? | ? | [M] Native Lorenz norms 6.206e−4 / 6.205e−4, TT 3.006e−13 / 2.863e−13, despite opposite Im. On an earlier MPA1 D pole (+1.73517), mass/current including compression contributed −2.56539 and lapse +4.28894 in the signed work. These describe the same metric response. They supply no extra additive share or h-order (`logs/new-D{401,801}.log:19`, `qnm_m0_im_budget.md:98–111`). |
| Root, branch and certification | ? | ? | [M] Native reduced residuals 2.52e−16 / 6.21e−16, final step magnitudes 9.57e−13 / 1.97e−12 **code**, zero nodes. Historical independent polishes differed by order 1e−13–1e−12 code. These test the discrete root. An absolute damping enclosure and a full root count remain open (`logs/new-D{401,801}.log:18–20`, `qnm_m0_im_residual.md:91`, `structural_floors.md:20–22,117`). |

**Why the sign changes.** [D] On the uniform TOV receiver, the positive residual falls by 1.331326 from 401 to 801. The GRASS donor contributes a negative offset at both counts, slightly more negative at 801. The two effects account for 96.42% and 3.58% of the native fall of 1.380821 along this path. At 401 the positive residual exceeds the donor offset. At 801 it is smaller. The same GRASS donor on the redistributed receivers changes by only −0.057214. Two grid counts do not establish an asymptotic order.

The older +0.653621 donor shift at R1601 is consistent in size. The pre-P0 801 donor shift was −0.967997 with injected jets (`qnm_m0_im_residual.md:22,34`). The freeze-and-transfer protocol in `background_error_split.md:5–16,29–38` concerns different stars, trials and observables.

## Ranked changes for review

1. **Full equilibrium balance plus radial redistribution.** [M] Same-operation spherical targets −0.037893 / −0.073498 (M5/M6). These are the best worst-case errors of the three changes. At 801 the uniform TOV pole alone is closer to zero. [D] A sequence-wide formulation could use the complete equilibrium residual at fixed central enthalpy, with the matched TOV state as its exact zero-spin fixed point (item 2), and the common radial operator of item 3. Cost and pin scope combine those below. Cheap falsifier already found: the fixed band cannot contain the required supports over the sequence at 401. Defer implementation.
2. **Whole-star equilibrium balance on the uniform receiver.** Let X include radius, fluid and metric, and X★ be the mapped TOV state at the same central enthalpy. Solve F_h(X,χ)−F_h(X★,0)=0 and export each needed integral as I★+[I_h(X)−I_h(X★)]. [D] At χ=0 this admits X★. The predicted Im is +1.361342 / +0.030016 **only if** the computed state supplies the same fields, cut, r_e and outgoing mass as M1/M2. A fixed-Mb reshoot can change h_c. [M] The coarser pole already falsifies improvement at both counts. A seed-only change or α-only correction cannot inherit these targets (`records/core/sphere_limit.md:105–111`).
   Reuse the equilibrium iteration (`src/theory/rotation_solver_mod.f90:29,85–113,197`), its targets (`spin_integration_mod.f90:463`) and exported integrals (`src/core/analysis_mod.f90:4,134–144`). The existing frozen residual at `rotation_solver_mod.f90:245–249,282–296` returns only four metric fields. A complete balance must include the radius and hydro updates. Cost is a reference TOV integration and one residual evaluation per distinct h_c, plus consistently balancing the exported scalars. Pins at risk include M, Mb, J, the shoots, neutral tangent, tides and frequencies on regenerated equilibria.
   All direct production callers of `rotation_solver` are `starting_model_mod:70`, `shoot_solver_1d_hc_mod:180`, `shoot_solver_1d_r_ratio_mod:121`, `shoot_solver_2d_mod:205`, `MRcurve_mod:36`, `shoot_mod:118,160`, `scalar_burning_mod:21,29,48`. The same three shoot solvers call `mass_radius` at 181/122/206, as do `rotation_solver_mod:197` and `analysis_mod:357`. The two target calls are `rotation_solver_mod:103,284`. Frozen-residual callers are `axisymmetric_neutral_mod:155` and `radial_neutral_mod:75`.
3. **Fixed radial bands at constant receiver count on GRASS.** Halve h in s/smax∈[0.475,0.525], double it in [0.70,0.80], and form both coefficient and field jets on these nodes. [M] Same-operation Im −0.693500 / −0.750714 (M3/M4). No additional unknowns or radial stencil reach. Cost is nonuniform interpolation/D1/D2 at transitions and extra wet quadrature points. The 801 result falsifies improvement there. A wider band would require its own measurement.
   Reuse `src/perturbation/perturbation_grid_mod.f90:711,732,739,759,767` and `src/tool/toolkit_mod.f90:232,385` for interpolation. Replace the global uniformity check at grid:287–288 with the archived check over the support defined at grid:329–340. The archived implementation uses `barycentric_weights` and `barycentric_diff_matrices` from `spectral_hub_mod.f90:175,188`. A production layout would pass explicit grid geometry. Grid length alone cannot identify an irregular mesh.
   All direct production grid callers are `qnm_tensor_grid_mod:43`, `axisymmetric_neutral_mod:158` and `stationary_f_mode_mod:126,524`. Select the layout at the QNM caller. Its callers are displacement:228 and potential:653, with Dirac through displacement at `dirac_qnm_mod:117`. Direct product-rule callers are displacement:260, potential:691 and stationary:167,549. The radial D-matrix has one caller at grid:739. Direct stencil callers are toolkit:290, displacement:1123 and potential:1078. Dual-interpolation callers are toolkit:378,446 and analysis:321,580,581. Pins exposed by a QNM layout include refined D/IL/Dirac poles, Re, branch labels and nonradial truncation shifts (`logs/G2a.tsv`, `logs/G3-decision.txt:2–6`).

**Small-grid and rotation falsifier.** [D] The tested layout needs 13 locally uniform intervals inward of the tail join (first corrected row = join node −7, guard another 6). At 401 the last ray has 15 such intervals on the sphere, 11 at χ=0.15 and 8 at χ=0.20 using the archived joins 0.49487337, 0.48991702 and 0.48607826. Below 100 there are fewer than four even on the sphere. This is a geometric check on measured cut positions. The local support guard passed in all four redistributed spherical solves. The old rotating cuts disqualify the literal fixed-band recipe. For scale, at 81 a half-step band covering the measured χ=0.20 join needs its lower edge at or below 0.48607826−13/160 ≈ 0.40483. No pole has been measured for that wider interval. See archived `six-spin-rays.tsv:9,41,49`, `local-receiver.patch:24–34` and the working `perturbation_grid_mod.f90:329–340`.

**Next funded diagnostic.** On the 401 redistributed grid, locate the measured +0.655607 GRASS→TOV shift before choosing a global equilibrium change. Use the existing row-load and left/right pencil instruments (`qnm_m0_im_residual.md:11–13,42–59`). At the GRASS pole, set S=F+CA⁻¹B, Δ=TOV−GRASS, and u_T=A_T⁻¹B_T x for the native fluid vector x. Compare unscaled equations on the same compact nodes and helicity indices, including the donor dependence of the outgoing carrier in A, B and C. The exact fixed-frequency identity is

    ΔS x = ΔF x + ΔC u_T + C_G A_G⁻¹ (ΔB x − ΔA u_T).

Accumulate the last load over disjoint wet-bulk, product-support and exterior rows, retaining centre and terminal rows, and keep the direct fluid and readout terms. Contract with −yᴴ/(yᴴS′x). Charge one forced TOV evaluation at the GRASS pole, a GRASS adjoint/linearisation and contractions. The row sum must reproduce the full fixed-frequency action. Compare the projected whole to the polished +0.655607 before assigning a mechanism. Dominant weak return would direct work there. If bulk metric rows dominate, isolate the global M and r_e dependence before considering a change to the equilibrium quadrature. Comparable cancellations leave the production decision open. This locates where the donor difference acts. Identifying which equilibrium equation generated it needs a separate same-operation control.

**Metric reformulation.** The constrained radial action gave real spherical poles on N1 and SLy, while its prototype refused rotation. The rotating Dirac degree-2 star check failed. Neither supplies a numerical forecast here (`qnm_lorenz_spurious_im.md:5–13`, `qnm_rotating_constrained_stage1.md:56`, `qnm_rotating_dirac_stage2.md:150–154`). A future retarded change must shrink both signed sphere errors while retaining an independently known radiating quadrupole pole (`qnm_im_retrospective.md:66–73`).

## Commands and limits

From the repository root, `logs/` above is relative to `build-test/five_hat`. Archived source paths are members of `records/qnm/qnm_m0_im_residual_evidence.tar.zst` (map in `replay/tov_map.f90`). The six decisions were recorded before the runs in `$a/decisions.txt`.

```sh
git rev-parse HEAD && git status --short
shasum -a 256 -c build-test/five_hat/logs/donor-sphere.sha256
a=build-test/five_hat/audit/next
bash "$a/build.sh" > "$a/build.log" 2>&1
bash "$a/run.sh" 401 TOV 0
bash "$a/run.sh" 801 TOV 0
bash "$a/run.sh" 401 GRASS 2
bash "$a/run.sh" 801 GRASS 2
bash "$a/run.sh" 401 TOV 2
bash "$a/run.sh" 801 TOV 2
rg '^POLE |^A9SPLIT_RESOURCE' "$a"/cases/*/root.log
rg -in '\bcall\s+(rotation_solver|mass_radius|get_all_targets|evaluate_axisymmetric_equilibrium_residual|prepare_(stationary|qnm)_grid|surface_product_quadrature|radial_derivative_matrices|prepare_radial_stencil|interp_dual)\b' src tests -g '*.f90'
```

[M] Working HEAD `50c1092`, accepted audit on dev `14947a2`. One scratch build directory under the suite lock. After M1 the driver was relinked there to omit the optional band-residual copy at 801. Both versions linked to `build-new/libgrass_ci.a`. The 48k-row converted EOS and mapped TOV input matched both archived SHA256s. The layout ports `replay/local-receiver/{plan,derivatives}.f90` and `local-receiver.patch` onto P0. The selected indices use the 1601 donor directly at 801 and every other fine index at 401 (20 / 40 nodes transferred at 401 / 801).

[M] Log paths are `$a/cases/{TOV,GRASS}-{401,801}-{0,2}/root.log` for the six cases above. Each root took two Müller iterations, had zero nodes on all rays, kinetic-Gram overlap >0.99999999999, isolation >5e11 and reduced residual <1.85e−15. Walls 13.6–27.4 s, peak RSS ≤1.37 GiB. At 801 the driver retained metric conditioning and reduced residual, skipping the duplicate band copy for the optional physical-band residual (`perturbation_grid_mod.f90:975–1009`).

These tests also call the bodies above directly. Filenames omit the Fortran extension.

- Equilibrium iteration — `physical_f_mode_driver:69`, `test_dirac_qnm:176,353`, `test_displacement_qnm:68`, `test_gr_uryu:55`, `test_m0_radial:66,137,213,215,280`, `test_m0_rotating:74,89,182,195,245,260,335,343,346,385`, `test_m0_rotating_qnm:63,128`, `test_m0_tangent:128`, `test_neutral_dispatch:118,125,128`, `test_potential_qnm:122,861,885`, `test_qnm_band_survey:75`, `test_qnm_sampled_roots:119`, `test_static_tide:103`. Frozen residual — `test_m0_radial:87`, `test_m0_tangent:64,71,82,98,144,178,180,182,218`.
- QNM grid — `test_qnm_block_sweep:40`, `test_qnm_tensor_grid:112`. Stationary grid — `test_qnm_tensor_grid:551`. Stencil — `test_interp:65`. Product rule — `test_qnm_surface_moments:91,168,176,200,203,206,210,213,221,475`.

**Not checked.** Independent rotating Im, fixed-Mb TOV reshoot, per-region equilibrium origins, signed constraint work on these six modes, nine-hat targets for these changes, and sub-100 pole accuracy. The current six spinning-sequence samples include the sphere. Their five-hat Im spans −0.972 to +2.878 mHz (`logs/G2b.tsv:2–7`). Earlier surface replays accounted for 94.1% of the first spin sign reversal and 0.25% of the second (`qnm_m0_im_residual.md:124–129`). A smaller spherical error alone does not establish more accurate rotating damping.
