# Cost of the four-point panel rule

The panel construction is a one-time setup cost. The new points cost most when the pointwise root solver interpolates each trial's complex metric on every frequency evaluation. In the IL band survey, the coefficient form already reuses the interpolation weights. Its largest cost is the metric solve.

## Cases and baselines

2026-11-24, detached `2ee4235be1c682544aef77f44856129cbbb5d4e6`. MPA1_SR sphere, central energy density 8.662279704628e14, restart 1601 × MDIV 41, eight perturbation rays. The four Gauss nodes per panel, surface cut, EOS join, tail weights and padding are identical in every executable (`perturbation_grid_mod.f90:66,181,517`). At 801 there are 1,588 points per ray. Damping comes directly from the outgoing complex pole.

| Case | Receiver and trials | Baseline result |
|---|---|---|
| D, displacement m=0 | 801, (5,3), 45 trials | 2.43859287143481307 + 1.76250372637120311e−6 i, two Muller iterations, certified, 0/0 nodes |
| I, pointwise IL m=+2 | 801, (8,1), 18 trials | 1.42513247793007158 + 7.05262678064211778e−4 i, three Muller iterations, status 0 |
| S, coefficient-form IL m=+2 survey | 401, complete [0.3,11.5] band, selected (8,1) | Seven poles, zero incomplete windows and admission refusals, nine samples, seven certifications, 16 LU, Gram condition 11.05487 |

The scratch displacement driver returns after certifying its root, before its separate m=0 IL grid census. The IL driver uses the supplied pointwise root settings at 801 and calls the production full-band survey with its spherical and rotating trial sets at 401. The standalone IL root and the first survey pole have different receiver grids. The donor restart SHA256 is `8d2334cb1f435a70de240134798489592ff2dd275fff9c3afd35e96408903e7f`. The EOS table SHA256 is `5f850d4a4f1f1de0530798629e0f9259fb177919acf1c90bbab1408d91e54e92`. Both matched the recorded inputs. [Seven survey poles and node labels](weak_rule_cost_evidence/s-base-p1.log)

## Baseline profile [M]

| Whole-job wall s | D | I | S |
|---|---:|---:|---:|
| First run, existing timers | 36.64 | 70.60 | 24.57 |
| Repeat, 5 ms sampling | 39.01 | 72.60 | 25.49 |

| Main-thread wall-time share, % | D | I | S |
|---|---:|---:|---:|
| Setup, including rule and coefficient preparation | 0.44 | 0.25 | 13.46 |
| Metric assembly, sources and field jets outside the weak projection | 27.28 | 19.51 | 17.70 |
| Block LU, solves, residual and condition estimation | 21.62 | 9.33 | 45.57 |
| Weak projection, including its interpolation and jets | 39.06 | 61.61 | 12.55 |
| Eigensolve and mode diagnostics | 5.74 | 2.65 | 0.16 |
| Other or unresolved | 5.86 | 6.64 | 10.56 |

`GRASS_TIMING=1` supplied no weak/solve split in these drivers. The IL timer measured setup/root at 0.305/70.157 s and survey setup at 3.312 s. A macOS `sample` of the repeat attributed 6,605 / 12,570 / 4,288 main-thread samples. The table counts each leaf once. Optimised line tables and 5 ms sampling limit precision. Survey sampling and certification consumed 39.46% and 35.42% of wall across the kernel rows above. [Profile reductions and raw samples](weak_rule_cost_evidence/)

D and I spent 31.32% and 46.83% of wall in direct weak interpolation. The two real-array conversions span 801 radial entries for a nine-node interpolation. IL also reads strided jet data. Both costs recur per field and trial. In I the weak metric unit blocks, native field jets and unit-to-physical contraction took another 4.47%, 3.64% and 3.37%. In S, native-to-quadrature sums took 3.71% and the final weighted trial accumulation took 5.08%.

The coefficient-form IL cache allocates 3×33×5 complex doubles per point (7,920 bytes) at `potential_qnm_mod.f90:1316`. The pointwise IL root does not allocate this cache. The displacement affine cache allocates 2×45×10 complex doubles per point (14,400 bytes) at `displacement_qnm_mod.f90:727`. These counts describe individual arrays. Whole-process RSS below also includes metric factors, workspaces, trial fields and diagnostics.

## Measured comparisons [M]

<!-- measurements -->
| Variant | Lines changed | D, s (×) | I, s (×) | S, s (×) | Peak GiB D / I / S |
|---|---:|---:|---:|---:|---|
| Stock | 0 | 37.13 (1.00) | 73.72 (1.00) | 24.92 (1.00) | 1.77 / 1.75 / 1.48 |
| Shared interpolation stencil | 92 | 27.69 (1.34) | 41.22 (1.79) | 31.73 (0.79) | 1.96 / 1.64 / 1.37 |
| Displacement affine projection | 20 | 29.81 (1.25) | — | — | 2.08 / — / — |
| IL first jets and radial reach | 31 | 42.20 (0.88) | 69.25 (1.06) | 24.76 (1.01) | 1.92 / 1.65 / 1.22 |
| Classifier unit rows | 2 | — | — | — | — / — / — |
| First four combined | 143 | — | — | — | — / — / — |
| Scalar tensor product | 62 | 36.33 (1.02) | 70.03 (1.05) | 23.83 (1.05) | 2.23 / 1.92 / 1.21 |

| Variant | Max relative ΔRe | Max relative ΔIm | Max absolute ΔRe | Max absolute ΔIm |
|---|---:|---:|---:|---:|
| Shared interpolation stencil | 0 | 0 | 0 | 0 |
| Displacement affine projection | 3.82e-15 | 5.63e-15 | 9.33e-15 | 1.37e-14 |
| IL first jets and radial reach | 6.12e-14 | 2.17e-16 | 8.73e-14 | 3.09e-16 |
| Scalar tensor product | 0 | 0 | 0 | 0 |
<!-- end measurements -->

EXACT requires both |ΔRe|/|ω| and |ΔIm|/|ω| ≤ 1e−12. Each comparison matches the full set of complex poles, statuses, trial choices, iteration counts where available, and survey work and node counts. An ACCURACY-PRESERVING candidate also needs an analytical justification and absolute differences ≤1e−9 Re, ≤1e−8 Im on every case. No changed-sum proposal has met that standard.

Initial stencil medians were D 37.13 → 27.69 s, I 73.72 → 41.22 s, and S 24.92 → 31.73 s. The three stock survey walls spanned 24.57–32.66 s, and the stencil survey spanned 24.91–36.88 s. Setup stayed between 3.31 and 3.48 s. Three alternating pairs (stock/new, new/stock, stock/new) gave stock 26.35, 35.06, 36.18 s and stencil 24.55, 35.06, 34.98 s. Medians 35.06 → 34.98 s. The slowdown did not repeat, and there is no demonstrated survey speedup. All six runs returned the same seven poles and work counts.

The D affine cache bypasses the direct weak interpolation loop. Its standalone median was 29.81 s, against 27.69 s for the stencil in a different time window. Three alternating stencil/affine pairs under one lock resolved the overlap. The stencil took 25.96, 26.05, 25.88 s. The affine cache took 23.22, 23.23, 22.99 s, or 1.12× faster by paired medians. Peak RSS was 1.91 and 2.30 GiB respectively. The cache bought 2.74 s per standalone displacement root at this resolution. [Paired runs](weak_rule_cost_evidence/replicates.tsv)

The affine rearrangement changes floating-point roundoff in the displacement eigensolve. The two Euler defects and Lorenz ratio agree at the driver's printed precision. The TT ratio moved from 1.292e−13 to 1.739e−13 and the band residual from 2.094e−11 to 1.823e−11. Both roots certified in two iterations. [Stock diagnostics](weak_rule_cost_evidence/d-base-p1.log) · [Affine diagnostics](weak_rule_cost_evidence/d-affine-b1.log)

The standalone IL jet change appeared to slow D by 12% in the initial series. Alternating stock/jet pairs gave medians of 35.98/36.08 s, a 0.3% difference with mixed signs across the pairs. The initial displacement penalty did not reproduce. All six timed children returned 0, certified the same pole and recorded zero swapouts. I edited the timing wrapper while it was running. After closing the sixth log its shell reread the new file tail and exited 2. Parsing that tail separately reproduced the shell error. The six individual logs supply these medians. [Verified child results](weak_rule_cost_evidence/displacement-jets-verification.txt) · [Wrapper exit](weak_rule_cost_evidence/displacement-jets-crossover.log)

## Identities, placement and risks

All five prototypes are in the EXACT class. They retain every point, trial and frequency evaluation required by the corresponding solver.

1. **Prepare a radial stencil once per quadrature point.** For a fixed x, the barycentric terms tₖ and their denominator d depend only on the grid. Apply Σtₖ Re(zₖ)/d and Σtₖ Im(zₖ)/d in their original orders using the same nine nodes. An ε-node hit returns that node directly. This avoids two entire radial array conversions and repeated index searches per channel. The raw weights keep division after summation. The existing normalised `interp_stencil` output (including optional dual slopes) retains its public semantics. Interpolating the phase at native nodes would change the operator. Use actual panel points, including end-clamped stencils, partial tail panels and duplicates. [Patch](weak_rule_cost_evidence/stencil.patch) · [Identity 2](../../wolfram/weak_cost_2.wl)

   New scratch procedures `prepare_radial_stencil` and `radial_stencil_value` move the index/term construction and scalar sum from `toolkit_mod.f90:225`. The stencil preparation calls `barycentric_terms:203`. `complex_radial_value` replaces `potential_qnm_mod.f90:1171` and the equivalent displacement calls at `displacement_qnm_mod.f90:1120`. Scalar `interp` calls the same body. A separate binary compared 768 cases against the original module, including minimum length, nonuniform lookup, clamped ends, midpoint ties, both sides of the ε-node test, repeated abscissae, signed zero, NaN/Inf and strided complex fields. Finite outputs were bitwise equal and NaN locations matched. Grids shorter than nine radial nodes are outside this interpolation contract. Existing scalar users include Dirac (`dirac_qnm_mod.f90:622`), stationary m≠0 (`stationary_f_mode_mod.f90:409`), axisymmetric neutral (`axisymmetric_neutral_mod.f90:280,657`), and the fitted rule itself (`perturbation_grid_mod.f90:124`). Their end-to-end performance is unmeasured.

2. **Reuse the displacement projection through the standalone root.** With λ=iω, the native source is (B₀+λB₁)/χ at the receiving row. The direct fluid block is D₀+λ²G. The metric block sums (C₀+λC₁)χ(x)I(x) on each ray, with χ(x)=(1−x)exp(−λφ(x)). Form its native-grid projection and multiply all trial columns together. The fitted weights and phase stay at their original points. The cache is prepared once for the root, including its surface sources, and shared by the existing sampled and Muller callbacks. Keep the field workspace for Euler diagnostics. Incoming-phase and Cowling controls retain their existing arithmetic. Risk is additional live storage, especially the two nt×10×nq×nμ complex coefficient arrays. At (45,1588,8) these two arrays alone occupy 174.5 MiB. [Patch](weak_rule_cost_evidence/affine.patch) · [Identity 1](../../wolfram/weak_cost_1.wl)

   No new procedure. `prepare_displacement_projection:713`, `apply_displacement_grid_phase:769`, `displacement_projection_matrix:802`, and its ZGEMM at `:1092` already serve displacement surveys. The new scope is `solve_displacement_qnm:1460`. The landed survey projection and the refuted cross-frequency LU certificate have separate evidence. [Prior displacement measurements](qnm_cert_projection.md)

3. **Restrict the IL weak metric reconstruction to first derivatives.** A metric component is the phased frame times the helicity field. Its value and first derivatives use three input jets. At `potential_qnm_mod.f90:1051,1070,1083` the direct path interpolates three, contracts six, then zeroes the last three. Request three unit inputs from `qnm_node_block:180` and restrict both input and output in `metric_jets_from_units:726`. Store three native jet planes. The existing `helicity_field_jets:694` can pass the actual radial reach to `field_jets`. The existing `prepare_stationary_grid` scans the derivative matrices for exact zero support at `perturbation_grid_mod.f90:739`. Check the combined metric column for finiteness before applying the band. Unused jet components must be initialised for the closure's finite checks. [Patch](weak_rule_cost_evidence/jets.patch) · [First-jet identity](../../wolfram/weak_cost_3.wl) · [Radial support identity](../../wolfram/weak_cost_4.wl)

   No new procedure. Removing three stored planes saves 3×801×8×10×18×16 bytes (52.8 MiB) in the trial-jet array. Full classification still reconstructs six jets. A prior byte-level rotated pointwise oracle deliberately kept the dense radial product. This investigation tests the componentwise complex-pole tolerance. Rotated byte identity remains unverified. [IL phase 1, D5 and G0](il_phase1.md)

4. **Omit the unused unit Einstein rows during classification.** `classify_qnm_root` at `qnm_tensor_grid_mod.f90:773` asks for the 60 basis jets and discards their Einstein rows. Its next call at `:777` evaluates the combined physical field, including the full Lorenz diagnostic. Set the existing `skip_rows` argument at this one call. Input checks on the combined jets/geometry and the TT calculation remain. Unit-row evaluation accounted for 4.13% of D and 2.07% of I. The existing classifier control at MDIV 41 returned finite Lorenz ratio 1.5213 for its regular input and NaN for the overflowing input, both assertions passed. No new procedure. [Patch](weak_rule_cost_evidence/classify.patch)

5. **Multiply a tensor jet by its scalar operand directly.** For each derivative pair in the six-component product rule, A(bI)=bA. The phase, radius-squared and two meridional Dirac-shift sites have known scalar operands (`qnm_tensor_grid_mod.f90:88,218`, `dirac_qnm_mod.f90:786,788`). The Jacobian composition at `qnm_tensor_grid_mod.f90:112` requires full matrix products. One internal function `product` selects the multiplication according to the operand inside the existing `jet_matmul:678`. The six derivative equations have one shared body. The unit-frame multiplication occupied 2.47% of D, 5.66% of I and 1.49% of S. Omitting explicit zero multiplications can change NaN propagation on nonfinite matrix inputs. On eight dense-matrix and 56 scalar-operand tests the largest component differences from the original were 0 and 4.44e−16. The classifier reproduced both its finite Lorenz ratio and the overflow NaN. [Controls](weak_rule_cost_evidence/scalar-edges.log) · [Patch](weak_rule_cost_evidence/scalar.patch) · [Identity 5](../../wolfram/weak_cost_5.wl)

The production analysis entry points call surveys (`analysis_mod.f90:370`, `miscellaneous_mod.f90:129`). The standalone root routines are public and used by the supplied jobs and tests. Apply the D/I speedups only when those entry points or their pointwise kernels are used.

## Other directions and standing results

- **All five changes together [P].** The first four total 143 changed lines. Adding the scalar product would bring the patch to about 205 lines, beyond the 150-line prototype budget. Standalone speedups overlap in the tensor kernels. There is no measured all-five speedup.
- **IL frequency separation.** The weak maps are M₀+λM₁+ΣRₖ/(s−σₖ), with s=−i uᵗ(λ+i mΩ). For σ=0 the reciprocal separates into i/uᵗ times 1/(λ+i mΩ). The affine and zero-pole *unphased* fluid trial blocks can therefore be integrated once. Nonzero local poles and the metric carrier vary across the ray. One fixed matrix for the full operator would change the sum. The fluid-only trial multiplications took 1.82% of S. Both specified standalone roots spend zero time fitting IL weak coefficient maps and the fit took 1.12% of S. Drop under the 3% root rule. [Landed factorisation](il_phase1.md) · [Guard rulings](il_setup_guards.md)
- **Weighted IL tests.** A single per-ray matrix with columns w(T,−∂rT,−∂θT) could multiply the three local outputs of every trial and frequency derivative. This preserves the local phase and poles. The final weighted sum consumed 0.08% of I, versus 5.08% of S, so a separate IL contraction prototype misses the root-share condition. The displacement native-grid contraction is measured above.
- **IL Gram.** Gᵦₖ=ΣwTᵦTₖ at `potential_qnm_mod.f90:720` has no EOS density factor. For nonsingular G, det S=0 is independent of its choice. However G controls the generalised eigenpair used to find and polish a pole (`:1118`), trial-set selection (`qnm_mode_mod.f90:1872`), nested estimates (`:2140`), degree labels (`potential_qnm_mod.f90:297`) and reflection checks (`:361`). All of I's setup, including G, took 0.43% of its unsampled wall. Drop a cheaper Gram under the 3% rule.
- **Selective density integration.** The prior frozen displacement density-only and full weak increments differ by 7.2111e−8 Re and 3.5883e−9 Im. The Re difference is 72 times the allowed absolute error. Those frozen-increment experiments leave the complementary-term bound and the new-rule mixed-sum pole unverified. The physical attribution to the density term does not establish accuracy on the complementary terms. [Two prior roots, rows 2968 and 3255](qnm_m0_im_budget.tsv) · [Error budget](qnm_m0_im_budget.md)
- **Common panel weights and moments.** The constructor, tail moments and background interpolation all belong to setup, under 0.5% on each root. Finite-panel end cuts, the tail join and clamped source stencils also preclude one reference matrix for every ray. Keep the one existing `surface_power_moments` and use the shared stencil on the actual x. A zero-volume padded point can still enter unweighted diagnostics or admission checks. Removing those points would require preserving both.
- **Broader solver work.** The block-tridiagonal sweep, Hermite–Loewner search, order-K jets and form certification already serve the baseline. Reusing a factor at a different complex frequency previously fell back on every measured attempt. The sampled inverse-application work outside recognised BLAS was ≤0.21% of either root (0.70% of S), below the gate for removing RHS copies. The one-sided global reduced-space sweep was a no-go. The local stencil above retains the full metric space. [Survey research, §§3–5](il_algorithm_research_2.md) · [Displacement certificate](qnm_cert_projection.md)

## Reproduction and scope

Apple M4 Max, 14 cores, 36 GiB, macOS 27.0.1. GNU Fortran 15.2.0, Release `-O3 -march=native -g`, Accelerate BLAS, one configured build tree, Ninja `-j 2`. Other GRASS lanes used the suite lock between timed jobs. Replicate logs include one-minute load and user/system CPU.

The [evidence directory](weak_rule_cost_evidence/) contains compact build/driver instructions, source patches against the rule commit, each time/RSS log, and a [replicate table](weak_rule_cost_evidence/replicates.tsv). Scratch source and incremental build live under `build-test/weak_cost/`. Numerical and compiler jobs use the shared suite lock, single-thread BLAS and `/usr/bin/time -l`. Baseline medians use the unsampled profile run and two more uninstrumented runs. The sampled repeat contributes only to the profile. Changes are total added plus deleted Fortran lines. The 150-line prototype cutoff and 10 GiB/zero-swapout stops apply. Four independently failing dev CTests were excluded as requested.

<!-- finish -->

**Scope.** Rotation, other EOSs, other donor resolutions, Dirac/neutral end-to-end timings and an end-to-end displacement band survey were outside these measurements. The survey result covers the seven-pole m=+2 band at 401. The pointwise root results cover the two specified 801 receivers. The four independently failing dev tests supplied no numerical reference here.

The dispatcher runs the five symbolic checks with `bash wolfram/run_weak_cost.sh`, under the suite lock and a 2 GiB Wolfram watchdog. The checks cover the affine projection, barycentric interpolation, first metric jets, radial derivative support and the scalar matrix product. Numerical results above are from the Fortran binaries. Dispatcher logs are pending.

**Dispatcher 2026-11-24.** Astra stopped before finishing (Codex credits). The five identities ran under the RSS watchdog and each printed PASS with exit 0 (`wolfram/egal_weak_rule_cost.wl <1..5>`). Not measured: the combined patch and the classifier-row change. Evidence directory is `weak_rule_cost_evidence.tar.zst`.
