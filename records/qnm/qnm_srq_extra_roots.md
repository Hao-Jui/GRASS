# SLy_SRq extra spherical m=0 roots

_2026-11-20 · GRASS scratch measurement_

## Reproduction

[M] `git rev-parse HEAD` at export gave `7292d8595257c3cd15502f22f4cb1da844bce081`. `git diff --name-status 36f5f2f HEAD` showed only `HANDOFF.md`. The checkout acquired the independent docs commit `1e92adf` during the run (`logs/source-and-parity.log`).
[M] `md5 tree/eos/SLy_SRq.dat` gave `ce6cc60a31ca995b20888d2f55ba76ce`. All control checksums are in `logs/eos-md5.log`. `eos_mod.f90:62–63` opens these tables read-only.
[P] `inputs/base.nml` reuses the A1 model, with central energy density 2.0e15 g/cm³, SDIV=401, MDIV=21, n_mu=8, trials (8,0), axis ratio 1, equilibrium tolerance 1e-12 and band [0.3,11.6]. The standard band uses 8 windows, rational search on and ellipse parameter 1.1 (`qnm_mode_mod.f90:24–37`).
[P] From this directory, configuration, Release build and links ran in `tree/` through `/bin/zsh ../locked.zsh`. The commands were `cmake -S . -B build -DCMAKE_BUILD_TYPE=Release`, `cmake --build build --target grass_lib -j 2` and `gfortran -ffree-line-length-none -O3 -march=native -Ibuild/mod -I../inputs ../inputs/extras_driver.f90 bin/libgrass.a -framework Accelerate -L/opt/homebrew/opt/fftw/lib -lfftw3 -o ../extras_driver`. `locked.zsh` provides the suite lock, single-thread settings and `/usr/bin/time -l`.
[M] Base replay equivalent to `/bin/zsh ./run.zsh base`. The normalized root-field diff against `rational_impl/logs/check-e.log` was empty (`logs/source-and-parity.log`). Comparing each tracked scratch source's `git hash-object` to `git ls-tree -r 7292d85 src` identified only the fit logging diff (`logs/fit-logging-only.diff`). The initial build stopped on a malformed print string and the first launch could not find the untracked EOS file. Both were corrected before the base measurement.
[P] `polish_true` iterates the A1 check's central derivative at ω(1±1e-7), retaining a root at relative step ≤1e-10. These checks evaluate the discrete closure directly and skip the condition estimate on the full route. Reuse search `rg -l 'prepare_survey_trial|evaluate_survey_trial|barycentric_spectrum|metric_logdet|Newton' tree/src ../rational/drivers ../rational_impl/inputs` located the survey callbacks, the existing pole pencil and the log determinant in `rational/drivers/dump_rational_samples.f90:120`. The scratch helper `polish_true` iterates the A1 check's one-step body in `rational_impl/inputs/survey_driver_check.f90:93–105`. The scratch survey and callback wrappers reuse the existing model, projection and node-count paths.
[P] Reference labels F, H1, H2, H3 use pole/equator radial node counts 0/0 through 3/3. Reference shifts are complex relative distances abs(ω−ω_base)/abs(ω_base), in that order. The full reference frequencies appear below.

## Base roots

[M] `logs/base.log` gives E1 = 3.438027761915 + 0.054767459887i and E2 = 3.615214919585 − 0.056878551303i, both with nodes 0/0. True relative Newton steps were 7.9611e-13 and 6.0880e-13, with derivative magnitudes 2.577785 and 2.472670.
[P] The (j,0) trials are spherical monopoles (`trial_functions_mod.f90:92–114`). Their continuum radial problem has real ω². The discrete weak form includes the response of an outgoing tensor metric block (`displacement_qnm_mod.f90:438–469,487–509,527–552`, `qnm_tensor_grid_mod.f90:133–160`), which permits complex discrete frequencies.

## C1 · Trial space

[M] `/bin/zsh ./run.zsh trial5 trial11`. Each frequency below was checked using `NEWTON` and recovered by the band survey.
[P] The driver sets `settings%spherical_trials` for the varied orders (`qnm_mode_mod.f90:24–26`).

| Trial set [P] | E1 [M] | E2 [M] | Relative reference shifts [P] |
| --- | --- | --- | --- |
| (5,0) | 3.4382304017 + 0.0548534033i | 3.6149211215 − 0.0569961892i | 5.225e-5, 6.761e-5, 6.709e-4, 1.379e-3 |
| (8,0) | 3.4380277619 + 0.0547674599i | 3.6152149196 − 0.0568785513i | Base |
| (11,0) | 3.4380484699 + 0.0547821664i | 3.6152128986 − 0.0568713818i | 1.689e-5, 3.344e-5, 8.172e-5, 1.852e-4 |

[M] Verdict. Both extras persist at every trial order. Their relative shifts are at most 8.76e-5 [P], below the brief's 1e-3 trial-change bar [P]. H3 exceeds that bar at (5,0). These tests disfavor trial truncation as the source.

## C2 · Radial grid

[M] `/bin/zsh ./run.zsh grid201 grid801`. True Newton from the base seeds recovered all six at both resolutions. The 201-node band survey returned the four references, while true polishing found both extras beyond its default window ellipse. The 801-node band survey returned all six.

| SDIV [P] | E1 [M] | E2 [M] | Relative reference shifts [P] |
| --- | --- | --- | --- |
| 201 | 3.3194989144 + 0.1426075093i | 3.7017872462 − 0.0942706721i | 1.417e-2, 4.952e-3, 4.660e-3, 3.864e-3 |
| 401 | 3.4380277619 + 0.0547674599i | 3.6152149196 − 0.0568785513i | Base |
| 801 | 3.4996910500 + 0.0123507059i | 3.5613328791 − 0.0274658943i | 3.434e-3, 1.329e-3, 1.361e-3, 1.175e-3 |

[M] Verdict. Both extra branches are grid-sensitive. Their real parts approach each other and both imaginary magnitudes decrease at each refinement. All four reference imaginary magnitudes also decrease. The 401→801 extra shifts are 2.177e-2 and 1.698e-2 [P], against a maximum reference shift of 3.434e-3 [P]. SDIV varies the background, projection and metric grid together, so this comparison alone locates the effect in the coupled discretization.

[M] `logs/grid801.log` records the full band and true polishes at 248.72 s wall, 224.65 s user, 23.07 s system and 3,781,279,744 bytes peak RSS. Swapouts held at 136736.

## C3 · EOS

[P] Legacy SLy and the N=1 K=100 control use the base central energy density. MPA1_SRq uses 1.0e15 g/cm³ from `records/eos/sr_quadratic_gamma.md:101–103`. Each local survey pads the real band to [3.15,3.95] and targets [3.2,3.9] × [−0.1,0.1]i.
[M] `/bin/zsh ./run.zsh legacy mpa1 polytrope`. The one-window local attempt used ellipse parameter 1.6 with rational search on. All three required fallback, and legacy returned E2 with the left leaf incomplete. The table records the direct seed polishes, with mode correspondence across EOS identified by node count for the references.

| Setting [P] | E1 seed landing [M] | E2 seed landing [M] | Relative reference shifts [P] |
| --- | --- | --- | --- |
| SLy_SRq base | 3.4380277619 + 0.0547674599i | 3.6152149196 − 0.0568785513i | Base |
| Legacy SLy_SR | 3.3972591842 + 0.0839855922i (0/0) | 3.6476051336 − 0.0718824382i (0/0) | 3.924e-3, 1.428e-3, 1.431e-3, 9.017e-4 |
| MPA1_SRq | 3.2747604549 + 0.6680448697i (0/0, outside box) | 3.4614546676 + 0.5989777234i (0/0, outside box) | 5.693e-1, 5.994e-2, 2.607e-2, 9.768e-3 |
| N=1 polytrope | 3.5735067677 − 0.0000507234i (H1, 1/1) | Same H1 | 4.819e-1, 3.123e-1, 3.099e-1, 3.082e-1 |

[P] `/bin/zsh ./run-box.zsh legacy mpa1 polytrope` uses four windows and ellipse parameter 3.0 in scratch only. The worst summed distance from the nearest window's foci in the target box is 0.323607, below the ellipse bound 0.333333 from `qnm_mode_mod.f90:685–689`.
[M] The widened searches finished with fallback in all three cases and returned both legacy SLy roots, zero MPA1 roots and only H1 for the polytrope (`logs/{legacy,mpa1,polytrope}-box.log`). The MPA1 full band had one incomplete leaf, [3.83125,4.5375], and returned all four node-matched references.
[M] Verdict. The pair survives on legacy SLy, so it does not require the quadratic crust extension. The two other models have no certified counterpart in the target box. MPA1 changes central density as well as EOS, and its distant Newton landings do not establish continuation of the pair.

## C4 · Metric response

[M] `/bin/zsh ./run.zsh cowling`. `evaluate_displacement_qnm(cowling=.true.)` skips the metric solve and uses h=0 in the projection (`displacement_qnm_mod.f90:441–452,539–552`). The band returned four roots with nodes 0/0 through 3/3 and imaginary magnitudes ≤4.11e-32. The one-window local search with ellipse parameter 1.6 also returned only the real F.

| Closure [P] | E1 [M] | E2 [M] | Relative reference shifts [P] |
| --- | --- | --- | --- |
| Full | 3.4380277619 + 0.0547674599i | 3.6152149196 − 0.0568785513i | Base |
| Cowling | Seed goes to F at 3.502828004833 | Seed goes to the same F | 1.5021, 1.563e-1, 6.858e-2, 3.788e-2 |

[M] Verdict. The full metric response is necessary for the measured pair. In Cowling the original seeds have relative Newton steps 0.02491 and 0.03429, and both converge to the one real fundamental. This switches off the entire metric response, including the outgoing solve.
[M] Base SLy_SRq reference imaginary magnitudes are 1.401e-3 to 1.222e-2, compared with 8.382e-7 to 5.072e-5 for the node-matched polytrope references. The SLy_SRq values shrink at each refinement and exceed the polytrope values by factors of about 28 to 1.19e4 [P]. E1 and E2 have magnitudes near 0.055 at the base grid. [P] The refinement and Cowling results are consistent with discretization-level imaginary parts on the references for a real radial continuum, at different scales for the two models.

## C5 · Rational poles and metric determinant

[M] `/bin/zsh ./locked.zsh ./fit_poles ./inputs/base-fit.txt ./inputs/base-seeds.txt` used the final base AAA fit's 32 support points and weights. The 31 finite denominator poles are in `logs/fit-poles.log`. The table lists all poles with real part in [3,4] and their Euclidean distances to the base extras.
[M] `/bin/zsh ./run.zsh det` sampled det A at 32 points per circle. The log determinant uses the block LU pivots and positive row scales (`inputs/metric_logdet.inc`, `perturbation_grid_mod.f90:435–472`). `ruby inputs/contour.rb logs/det.log` reports the winding for all points, even points and odd points, respectively. [P] The new offline helpers `measure_winding` and `reductions` use the unscaled log determinant from that existing routine. They divide det A by an entire, zero-free exponential fitted to the contour's log modulus, preserving the argument-principle count.

| Base-setting diagnostic | E1 | E2 | Relative reference shifts |
| --- | --- | --- | --- |
| Pole 3.1460809591 + 0.5240119581i [M] | 0.5526511872 [P] | 0.7466729249 [P] | Base |
| Pole 3.3926088103 + 0.4826472562i [M] | 0.4302836288 [P] | 0.5836450778 [P] | Base |
| Pole 3.7529747896 + 0.5865603831i [M] | 0.6180577185 [P] | 0.6580208538 [P] | Base |
| det A winding, radius 0.1 [P] | 0/0/0 [M] | 0/0/0 [M] | Base |

[M] Raw E2 winding was 1/−1/0 with phase increments near π. Removing the linear harmonic gave zero winding on both circles and all subsets, with maximum increment 0.206 rad. Removing the first two harmonics gave the same counts and a maximum increment of 0.003162 rad. The offline reduction recovered the expected 1/1/1 and 0/0/0 for synthetic interior and exterior zeros (`ruby inputs/contour.rb --self-check`, `logs/contour-winding.log`).
[M] Verdict. The second listed pole is the closest to both roots over the whole fit. The resolved winding and pole distances give no evidence of a det A zero or fit pole within 0.1 of either extra.

## Trial coefficients and symmetry

[M] `COEFF` in `logs/base.log` gives the absolute eigenvector coefficients, maximum normalized to one and ordered by radial index j=0,…,8 [P]. F and both extras are dominated by j=0, also after scaling each coefficient by the square root of its Gram diagonal. They share nodes 0/0.

```text
F   1  0.10799387  0.021155482  0.0016848249  0.0023129835  0.00055651331  0.00056387922  0.00022724958  0.000096508196
E1  1  0.18557167  0.036964931  0.0089985765  0.0023713247  0.00074148988  0.00019803086  0.000068086069 0.000026132920
E2  1  0.22839754  0.049111598  0.0119335090  0.0035007898  0.00091657654  0.00035588800  0.000059938727 0.000050802882
```

[M] `NEWTON` in `logs/base.log` records one true polish from each requested symmetry seed. The conjugated seeds go back to E1 and E2. The sign-reversed seeds go to −conj(E1) and −conj(E2). The first relative steps for the E1 and E2 seed pairs were 0.03259 and 0.02366, and the landings moved by 0.10953 and 0.11376, respectively. All four starting points fail the root tolerance. The roots found exhibit ω → −conj(ω), corresponding to conjugation of λ = iω (`displacement_qnm_mod.f90:438`) [P].

## Diagnosis and observable

[M] E1 and E2 are grid-sensitive zeros of the discrete metric-coupled closure. They persist across trial sets and both SLy tables, and Cowling returns only the real fundamental in their neighbourhood. The base |Im ω/Re ω| is 1.593% and 1.573% for the extras, against a maximum of 0.1263% for the references [P, base frequencies]. Across the three grids, the smaller extra ratio is at least 4.9 times the largest reference ratio at the same resolution [P, C2 and reference frequencies]. This measured relative imaginary part separates the pair from the references. The larger complex grid shifts provide independent evidence.

Unverified. The Cowling control removes both interior metric feedback and the outgoing boundary response. The measurements leave the responsible term, stencil and angular coupling unresolved, along with the continuum fate of the two branches, the EOS feature controlling their locations and whether any MPA1 root outside the target box is their continuation.

## Reference frequencies

[M] `SURVEY_ROOT BAND` rows in `logs/{base,trial5,trial11,grid201,grid801,legacy,mpa1,polytrope,cowling}.log`. The columns are F, H1, H2, H3 by pole and equator node count. Cowling imaginary parts round to zero at the precision shown.

```text
base      1.3999478311+0.0014525345i  5.1966913572-0.0014012681i  7.8956426491-0.0099701524i  10.4160720724-0.0122152260i
trial5    1.4000199055+0.0014400454i  5.1970400815-0.0013584276i  7.9009222929-0.0095428358i  10.4304258576-0.0128674354i
trial11   1.3999247851+0.0014577944i  5.1965193999-0.0014264189i  7.8951048292-0.0103266134i  10.4143395138-0.0130634727i
grid201   1.3809064379+0.0070289000i  5.1715763030-0.0070204749i  7.8756002928-0.0408238511i  10.4372177655-0.0464551832i
grid801   1.4045827825+0.0001746170i  5.2034879287-0.0001865170i  7.9020144590-0.0013184915i  10.4097902147-0.0017059849i
legacy    1.3946517961+0.0029112006i  5.1894134287-0.0028554981i  7.8883693323-0.0186166459i  10.4162156586-0.0216059034i
mpa1      2.1969313100+0.0093113148i  5.5081733662+0.0018245116i  8.1014333635-0.0130659419i  10.5176784426-0.0068828987i
polytrope 0.7252916481-0.0000014546i  3.5735067677-0.0000507234i  5.4486664117-0.0000008382i   7.2055690907+0.0000069448i
cowling   3.5028280048                6.0087008348                8.4370713036                10.8104259887
```
