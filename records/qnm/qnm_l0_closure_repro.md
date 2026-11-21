# Constrained monopole metric closure reproduction

| Verdict | Ruling | Measured result |
|---|---|---|
| C1 reproduces | **Refuted at the literal bar** | All five stable quotes within 1.65e-8 relative. Unstable F = +0.152985668379i differs from the literal +0.1530i by 9.37e-5, above 1e-6. All unchanged Test 2 result lines match the archived print exactly. |
| C1 accurate | **Not established (marginal across conversions)** | SLy_SRq 401, same-table F / brief H1 absolute errors 8.67e-6 / 6.30e-5 with the code conversion and 3.11e-5 / 2.32e-5 with the archived conversion. H1 fails 5e-5 with the code factor and passes with the archived factor. The factors differ by 3.98e-5 relative. |
| C1 real | **Confirmed** | Max stable `abs(Im ω)/abs(ω) = 4.77e-16` across the complete eight-node spectra of the three models, below 1e-12. Complex QZ used the unsymmetrised real pencil. SLy_SRq stiffness asymmetry is 3.36e-5 at 401. |
| Sensitive | **Confirmed** | Flipping the lapse term moves the lowest SLy_SRq root 1.40520462 → 4.37884760, a 2.11616 relative change against the 1e-3 bar. |
| C2 | **Not established** | Spectral L1 eigenvalue reproduced at 3.531184848 − 0.008466045i. Distance to the 401-node production pair midpoint is 8.70e-3. The spectral nodes, background and outer row differ from production. No production eigenvector or multiplicity check associates the pair with this mode. |
| C3 | **Confirmed for the six tested roots** | SLy_SRq 401, F–H3 and E1/E2. Max `abs(ω_in − conjg(ω_out))/abs(ω_out) = 0` at the printed 17 significant digits, all solves status 0. |

The stiffness symmetry subclaim is refuted by measured Frobenius ratios of 2.78e-5 to 3.36e-5 on the three 401-node models. The interior row identity on the production F vector also fails as an identity of the discrete operators. The unchanged Test 2 reproduction was completed before the attacks. I used the exact match to the archived result lines to continue, since the literal unstable bar is finer than the archive's printed precision.

## Reproduction and production gate

The archive was made at `62cb5877308d033aa73836dc90679eaa4ec18ffe`. Live `dev` advanced during the lane and was `86733bbb8060bfa06aadf5341d3a171db5271eec` at verification. The intervening changes concern documentation and research evidence. The source, CI panel and build configuration are identical between these revisions. The archive's CI panel was selected explicitly. EOS table hashes are in `inputs/eos.sha256`. The working checkout and EOS originals were untouched by the lane.

The gate used `prepare_displacement_qnm(..., coefficient_form=.false.)` and the public `solve_displacement_qnm` pointwise route. Setup was nonrotating GR, `SHOOT_2D`, `FIX2='neutral'`, `MDIV=21`, `SDIV=401`, `n_mu=8`, trials (8,0), tolerance 1e-12. F–H3 and E1/E2 agree with the recorded production seeds to max 3.74e-11 complex relative. F is 1.399947831144 + 0.001452534528i. F–H3 have node counts 0–3 and both extras have zero nodes. See the phase table below, `tree/records/qnm/qnm_srq_extra_roots.md:113–120` and `tree/records/qnm/qnm_cert_projection.md:75–84`. The corresponding archived MPA1_SRq 401 outgoing F–H3 are 2.1969313100 + 0.0093113148i, 5.5081733662 + 0.0018245116i, 8.1014333635 − 0.0130659419i and 10.5176784426 − 0.0068828987i (`qnm_srq_extra_roots.md:119`).

`diag5_structure_preserving.f90` compiled unchanged. The format-only copy changes two writes at lines 652–653, with original and diff in `inputs/`. The four Test 2 metric summaries and four frequency lines match the external `.out` byte for byte. The reproduction verdict uses the original two-ray setup and the widened print. The eight-ray cases reuse the Test 2 body. Densities are in g/cm³. The table gives Re ω for stable roots and full ω for unstable F.

| Model and central density | Mode | Brief quote | n_mu = 2 | n_mu = 8 | Two-ray relative gap to quote |
|---|---|---:|---:|---:|---:|
| SLy_SRq 2.0e15 | F | 1.4052046 | 1.40520462184 | 1.40520462184 | 1.55e-8 |
| | H1 | 5.2046131 | 5.20461308171 | 5.20461308171 | 3.51e-9 |
| | H2 | — | 7.90323522038 | 7.90323522038 | — |
| | H3 | 10.408739 | 10.40873902726 | 10.40873902726 | 2.62e-9 |
| MPA1_SRq 1.0e15 | F | 2.2087025 | 2.20870253640 | 2.20870253640 | 1.65e-8 |
| | H1 | 5.5202320 | 5.52023196550 | 5.52023196550 | 6.25e-9 |
| | H2 | — | 8.10710857631 | 8.10710857631 | — |
| | H3 | — | 10.50489456906 | 10.50489456906 | — |
| N1_K100 2.616481053e15 | F | +0.1530i | +0.152985668379i | +0.152985668379i | 9.37e-5 |
| | H1 | — | 3.70214280517 | 3.70214280517 | — |
| | H2 | — | 5.69168132270 | 5.69168132270 | — |
| | H3 | — | 7.54688065292 | 7.54688065292 | — |

There are nine finite ω² eigenvalues per model in the full eight-ray solve at (8,0). The maximum relative two-ray/eight-ray difference across F–H3 in each model is 1.67e-14, 7.66e-15 and 9.59e-14, respectively. At eight rays SLy_SRq has zero constrained roots in the production E1/E2 band [3.15, 3.95]. Assignments F–H3 in S1a use frequency order. The stable absolute `abs(Im ω)` maximum is 1.1341e-15 among the original two-ray reported modes and 1.0338e-15 across the three eight-ray spectra, both from SLy H2. These exceed the shorthand absolute 1e-15 figure. The registered relative bar passes.

## Test 2 source and equation audit

Source shorthand used here: `D` is `tree/src/qnm/quasiradial/displacement_qnm_mod.f90`, `T` is `tree/src/qnm/qnm_tensor_grid_mod.f90`, and `diag5` is `inputs/diag5_structure_preserving.f90`. File lines refer to the archive or unchanged scratch originals.

| Item | Test 2 | Production source or counterpart |
|---|---|---|
| Equilibrium and radial grid | `diag5:586–595` calls production EOS, `make_grid`, `sphere`, and `rotation_solver`. Uses `setup%grid` and `setup%q`. | `tree/src/core/sphere_mod.f90:21–104`, `tree/src/theory/rotation_solver_mod.f90:48–50,76`, `D:217–234`, `T:32–46`. |
| Geometry, quadrature and fluid maps | `diag5:600–607,629–638` reads `setup%x`, `setup%q`, `setup%quad_maps`, and `setup%weight`. Regenerates point geometry from those potentials using production `prepare_point_geometry`. First ray for the spherical constraint, all rays for the fluid integral. Max SLy_SRq eight-ray radial abscissa spread 5.55e-17. | `D:246–268,422–434`, `tree/src/perturbation/perturbation_grid_mod.f90:43–111`, `tree/src/perturbation/stationary_metric_mod.f90:130`. EOS maps formed in `tree/src/neutral/axisymmetric/axisymmetric_fluid_rows_mod.f90:190–213`. |
| Trials and Gram | `diag5:595,602,609,638–644` uses `setup%quad_xi` and copies `setup%gram`. | `D:239–245,254–273`, `tree/src/perturbation/trial_functions_mod.f90:92–114`. |
| Fluid stiffness D₀ | Reassembles the spherical Euler projection at λ = 0, `diag5:638–644,1406–1425`. The zero-metric copy and public Cowling S(1) + G agree to 2.09e-15 relative Frobenius on SLy_SRq. | `D:436–452,498–525,555–585,732–760,970–1025`. `logs/s1a-sly.log` records the comparison. |
| Metric and EOS sources | Computes h_rr algebraically and h_tt by inward trapezoids on the surface-fitted nodes, `diag5:604–627,636–637,1061–1076`. Other metric components are zero. Test 2 gets EOS quantities from the production maps. Separate TOV, Chebyshev and EOS reevaluation occur in the spectral tests, e.g. `diag5:83–144,262–331`. | Original discrete metric solve at `D:654–708`, `T:164–204,249–350`. Test 2 already uses the production array sources. |
| Realness, symmetry and selection | Real entries imposed at `diag5:619,644,1100`. Full complex `ZGGEV` at `1101` without symmetrisation. Sorts by Re ω² and takes the principal square root at `1105–1117`. Only the first four print at `653–656`. | Compare `tree/src/qnm/qnm_mode_mod.f90:142` for the minimum-modulus pencil solve. No reference frequencies or tunable constants enter Test 2 assembly. The eight-ray driver checks QZ status and nonzero denominators, then prints all principal roots. All printed roots were finite. |

Let `R = sqrt(g_θθ)` and `A = 4πR g_rr/R′`, with prime denoting the isotropic radial derivative. Test 2 uses `δΛ = −A(e+p)ξ^r`, `δν′ = A[δp − (e+p)(R′/R + 2ν′)ξ^r]`, `h_rr = 2g_rr δΛ` and `h_tt = 2g_tt δν`. The radial-pulsation equations in areal radius give these expressions after halving the potential perturbations and substituting `ξ^R = R′ξ^r` and `exp(λ₀) = g_rr/(R′)²`. Test 2 uses the linear fluid-row pressure `δp = n Re(local(2))` with this h_rr. It integrates `δν′ dr/ds` inward with δν = 0 at the surface, using a trapezoid and zero derivative at the surface endpoint (`diag5:1068–1074`). [Chandrasekhar 1964, eqs. (31)–(32)](https://adsabs.harvard.edu/pdf/1964ApJ...140..417C)

**Numerical identity.** On the saved production F vector, the radial gauge shift sets h_θθ = 0 and the time derivative condition sets h_tr = 0. The displacement and pressure use the same shift. On 1,400 native interior points, eight rays, `0.05 < r/r_e < 0.95`, the term-relative RMS defects are 2.1873e-3 (δΛ), 3.3708e-4 (δν′), 1.9127e-4 (δp) and 2.6726e-13 (remaining angular gauge condition). See `inputs/metric_identity.f90:120–146` and `logs/metric-identity.log:17–30`.

For the converse, the quadrature-node S1a metric is interpolated to the native grid and driven by the **same production** F trial vector and frequency. Rows are `δR_ab − ∇_(a C_b) − 8πδ(T_ab − g_ab T/2)`. Adding back the production Lorenz gradient gives the unreduced Einstein residual. Both use weighted orthonormal-component RMS divided by the RMS of the summed magnitudes of δR and the matter term. A purely Lorenz-gradient discrepancy would disappear in the Einstein column. This comparison tests one interior production vector and leaves the surface, exterior and global gauge match untested.

| Row | Production reduced | Production Einstein | S1a reduced | S1a Einstein |
|---|---:|---:|---:|---:|
| tt | 3.80e-11 | 1.788e-3 | 8.811e-2 | 7.411e-2 |
| tr | 9.48e-12 | 2.090e-3 | 9.165e-1 | 1.363e-12 |
| rr | 1.34e-11 | 2.777e-3 | 2.000 | 2.377e-1 |
| θθ | 1.28e-11 | 2.835e-3 | 3.133 | 2.842e-5 |
| φφ | 1.55e-11 | 2.835e-3 | 3.133 | 2.842e-5 |
| Combined | 1.84e-11 | 2.695e-3 | 9.327e-1 | 9.624e-2 |

## Reference and adversarial checks

The CI panel uses C = 2.99792458e10 and G = 6.67408e-8 in CGS, with KAPPA = 1e-15 C²/G. The factor from Hz to ω is `2π sqrt(KAPPA)/C = 7.6910239597752347e-4 Hz⁻¹` (`tree/tests/CI/para_panel.f90:174–182` and `tree/src/core/miscellaneous_mod.f90:10,241–242`). The historical factor is 7.69133e-4 (`tree/records/eos/sr_quadratic_gamma.md:139–155`). That record gives F in Hz and outgoing closure ω in code units, including SLy 1.399947831146 + 0.001452534529i and MPA1 2.196931310181 + 0.009311314706i at 401. Its associated OscillationTub seed in code units is 1.405248354746930 (`tree/records/qnm/m0_grid_error.md:15–17`).

| OscillationTub input | Hz | Code factor | Archived factor |
|---|---:|---:|---:|
| SLy_SRq F, exact-table record | 1827.055079872 | 1.405192439512 | 1.405248354747 |
| SLy F, brief | 1827.03 | 1.405173150523 | 1.405229064990 |
| SLy H1, brief | 6766.7 | 5.204285182861 | 5.204492271100 |
| SLy H2, brief | 10273.1 | 7.901065824117 | 7.901380222300 |
| SLy H3, brief | 13521.1 | 10.399110406252 | 10.399524206300 |
| MPA1_SRq F, exact-table record | 2871.723547372 | 2.208649460869 | 2.208737347161 |

The factor spread is 3.9792e-5 relative. The brief and same-table SLy F inputs differ by 1.3727e-5 in Hz. Their combined reference spread is at most 5.3520e-5 across input and conversion choices. This is a spread of documented conventions and inputs, beyond the roughly 1e-5 table-reference accuracy in the brief. The older precise H1 (6766.6846 Hz, `tree/HANDOFF.md:1105–1121`) gives +6.53e-5 with the code factor and +2.55e-5 with the archived factor, the same pass/fail split. The SLy grid errors below use the brief's Hz values and the code factor.

| SDIV | F with signed relative error | H1 | H2 | H3 | Frobenius stiffness asymmetry |
|---:|---|---|---|---|---:|
| 201 | 1.405737248 (+4.014e-4) | 5.205330401 (+2.008e-4) | 7.904262595 (+4.046e-4) | 10.410080997 (+1.055e-3) | 1.33472e-4 |
| 401 | 1.405204622 (+2.240e-5) | 5.204613082 (+6.301e-5) | 7.903235220 (+2.746e-4) | 10.408739027 (+9.259e-4) | 3.36078e-5 |
| 801 | 1.405076940 (−6.847e-5) | 5.204489757 (+3.931e-5) | 7.903058413 (+2.522e-4) | 10.408500829 (+9.030e-4) | 8.43279e-6 |

| Observed order on halving nominal spacing | F | H1 | H2 | H3 |
|---|---:|---:|---:|---:|
| Absolute reference error, code factor, 201→401 / 401→801 | 4.16 / −1.61 | 1.67 / 0.68 | 0.56 / 0.12 | 0.19 / 0.04 |
| Absolute reference error, archived factor, 201→401 / 401→801 | 4.38 / −2.64 | 2.79 / 5.59 | 0.64 / 0.14 | 0.20 / 0.04 |
| Successive frequency differences, independent of reference | 2.06 | 2.54 | 2.54 | 2.49 |

F crosses the reference and has its smallest measured error at 401. H2 and H3 retain relative errors of 2.52e-4 and 9.03e-4 at 801 with the code factor. Successive differences shrink faster than these reference errors at fixed trial order.

| 401 tolerance | S1a F (Re) | S1a signed error to brief F | Lorenz F | Lorenz Re F in Hz |
|---|---:|---:|---|---:|
| 1e-12 | 1.405204621841 | +2.23968e-5 | 1.399947831144 + 0.001452534528i | 1820.235951 |
| 1e-7 | 1.405204687750 | +2.24437e-5 | 1.419695023033 − 0.003605510867i | 1845.911585 |

The loose run sets the neutral driver value to the default OneModel `convergence_tol` (`tree/src/theory/rotation_solver_mod.f90:48–50,76`). S1a shifts by 4.6904e-8 relative and the Lorenz root shifts by 1.4561e-2 complex relative. Lorenz Re F errors to the brief reference are −3.719e-3 and +1.033e-2. Strict Lorenz H1–H3 Re errors are −1.459e-3, −6.864e-4 and +1.631e-3.

| 401, eight rays | F with signed relative error | H1 | H2 | H3 | Stiffness asymmetry |
|---|---|---|---|---|---:|
| (5,0) | 1.405212525 (+2.802e-5) | 5.204810728 (+1.010e-4) | 7.905466417 (+5.570e-4) | 10.415923292 (+1.617e-3) | 2.37719e-5 |
| (8,0) | 1.405204622 (+2.240e-5) | 5.204613082 (+6.301e-5) | 7.903235220 (+2.746e-4) | 10.408739027 (+9.259e-4) | 3.36078e-5 |
| (11,0) | 1.405202968 (+2.122e-5) | 5.204577773 (+5.622e-5) | 7.902929357 (+2.359e-4) | 10.406820934 (+7.415e-4) | 4.36659e-5 |
| (8,0), flip h_tt | 4.378847595 (+2.116) | 6.503180991 (+2.496e-1) | 8.781218079 (+1.114e-1) | 11.074556979 (+6.495e-2) | 1.93161e-1 |

The wrong variant flips the assembled lapse term with the same radial constraint and lapse quadrature. Its four roots are shown by order. The loose-tolerance asymmetry is 3.36078e-5. Strict 401 asymmetries at two/eight rays are SLy_SRq 3.36078e-5 / 3.36078e-5, MPA1_SRq 2.79553e-5 / 2.79553e-5, unstable N1 2.78313e-5 / 2.78313e-5, stable N1 2.49330e-5 / 2.49330e-5, with full precision in `logs/measure-results.log`.

MPA1_SRq F has signed relative error +2.403e-5 in code units and −1.576e-5 with the archived factor. A same-table reference was available for F alone. The legacy MPA1_SR proxies (7175.2562, 10525.509, 13596.168 Hz, `tree/HANDOFF.md:1137–1147`) give H1–H3 differences of +3.126e-4, +1.472e-3 and +4.595e-3 in code units. Those compare different crust tables.

The unstable N1_K100 F is the pair ±0.152985668379i because the computed ω² is negative real. With `exp(iωt)` the negative sign grows. Production gives −0.152663751633i (growing) and +0.152663842220i (decaying), both Re ω below 1e-15 in magnitude. The constrained magnitude exceeds those by 2.10867e-3 and 2.10807e-3, respectively. The growing ray anchor is `tree/records/qnm/quasiradial_block.md:105–107`. The unstable model comparison uses production rays alone.

| Stable N1_K100 mode | Independent ω | S1a 401 with relative error | Production 401 with relative Re error |
|---|---:|---|---|
| F | 0.725193227085 | 0.725256535 (+8.730e-5) | 0.725291648 − 1.45456e-6i (+1.357e-4) |
| H1 | 3.573388886282 | 3.573521955 (+3.724e-5) | 3.573506768 − 5.07234e-5i (+3.299e-5) |
| H2 | 5.448452959499 | 5.448642888 (+3.486e-5) | 5.448666412 − 8.38204e-7i (+3.918e-5) |
| H3 | 7.205370665930 | 7.205613484 (+3.370e-5) | 7.205569091 + 6.94479e-6i (+2.754e-5) |

Stable N1 reference is the independent TOV plus Chandrasekhar shooting integration in `tree/records/qnm/m0_radial_qnm.md:107–119` and `tree/records/qnm/m0_radial_qnm_evidence/reference_integrator.log:13–16`. The 8,000-step scratch reuse gives identical F–H2 at all printed digits and extends the existing root scan at the same spacing to return H3 (3 nodes). H3 uses this single integration resolution. See `inputs/polytrope_reference.diff` and `logs/polytrope-reference.log:5–9`.

## Phase reversal and vector resonance

`incoming_phase` reaches the pointwise solver via `D:1031,1071,1081,1095`, flips the phase parameter at `D:654–668` and is passed to assembly at `D:701–708`. `T:182–188,277–279,315–337` uses the sign for tensor-node jets and centre regularity. The time dependence remains λ = iω. The six incoming polishes used conjugated seeds from the record and stayed on the corresponding branches.

| Root | Outgoing ω | Incoming ω |
|---|---|---|
| F | 1.399947831144 + 0.001452534528i | 1.399947831144 − 0.001452534528i |
| H1 | 5.196691357323 − 0.001401268041i | 5.196691357323 + 0.001401268041i |
| H2 | 7.895642649074 − 0.009970152369i | 7.895642649074 + 0.009970152369i |
| H3 | 10.416072072396 − 0.012215225996i | 10.416072072396 + 0.012215225996i |
| E1 | 3.438027761920 + 0.054767459894i | 3.438027761920 − 0.054767459894i |
| E2 | 3.615214919584 − 0.056878551306i | 3.615214919584 + 0.056878551306i |

Unchanged `diag3` gives L1 roots 3.5311848 − 0.0084661i at (48,32) and 3.5311848 − 0.0084660i at (80,48), matching the archive. Unchanged `diag4` at (80,48) gives 3.531184848 − 0.008466045i from a targeted seed and spectral E1/E2 of 3.52353345 − 0.0036435i and 3.53877173 − 0.013176i. Overlaps of both radial displacements with the rescaled radial gauge vector are 0.9999944. Its F control also overlaps at 0.9828803. The spectral pair midpoint differs from the vector eigenvalue by 6.49e-5, the production midpoint by 8.70e-3. Individual production distances are 0.11259 and 0.09698. The recorded production pair narrows with grid refinement (`tree/records/qnm/qnm_srq_extra_roots.md:33–46`).

The continuum gauge variation of C_b is `δC_b = □z_b + R_b{}^a z_a`, corresponding to the Lorenz contraction in `tree/src/qnm/qnm_metric_rows_mod.f90:20–70`. The spectral programmes directly assemble the t,r covector rows, use separate TOV data with Chebyshev interior/exterior matching and set the highest Chebyshev coefficient to zero at compact infinity (`inputs/diag3_spectral_l0.f90:29–157,314–375,698–854`, `inputs/diag4_exact_sources.f90:377–395,1163–1245`). Both call the shared outgoing factor `χ = (1 − s) exp(−λ[r − 2M log(1 − s)])` or its jet transform (`T:133–162`). The production rows are tensor `δR_ab − ∇_(a C_b)` in ten helicity components with matter and finite-grid outer sixth differences (`T:164–204,327–350`, `D:701–708`). This route has tensor centre and outer rows. The separate spectral resonance and overlap survive reproduction. Its multiplicity as a limit of the production Schur roots and equivalence of the outgoing boundary prescriptions remain unverified.

## Replay, resources and code reuse

Commands run from `tree/`. `locked.zsh` records the command, swap snapshots, `/usr/bin/time -l` and a process-tree watchdog. The wrapper holds `/tmp/GRASS-suite.lock.d` during each build/run, releases it on exit and uses a 1,200 s timeout and 10 GiB RSS limit. `OMP_NUM_THREADS=1` and `VECLIB_MAXIMUM_THREADS=1`. Job classes were serial. The initial estimates for 401 and 801 production-size jobs were 2.5 and 3.5 GiB. The measured footprint reflects the pointwise seeded path for production and small dense pencils for S1a.

```sh
/bin/zsh ../locked.zsh /bin/zsh -ec 'cmake -B build -DCMAKE_BUILD_TYPE=Release -DGRASS_PARAMETER_PANEL="$PWD/tests/CI/para_panel.f90" && cmake --build build --target grass_lib -j 2'
/bin/zsh ../locked.zsh /bin/zsh ../link.zsh ../inputs/diag5_structure_preserving.f90 ../diag5_structure_preserving
/bin/zsh ../locked.zsh ../production_root ../inputs/production-base.nml ../logs/production-base-F.bin
/bin/zsh ../locked.zsh ../diag5_structure_preserving
/bin/zsh ../locked.zsh ../diag5_precision
/bin/zsh ../locked.zsh ../s1a_cases ../inputs/s1a-sly.nml
/bin/zsh ../locked.zsh ../metric_identity
/bin/zsh ../run-attacks.zsh
/bin/zsh ../locked.zsh ../polytrope_reference modes 2.0 8000
/bin/zsh ../locked.zsh ../production_root ../inputs/production-incoming.nml
/bin/zsh ../locked.zsh ../diag3_spectral_l0
/bin/zsh ../locked.zsh ../diag4_exact_sources
```

| Job or class | Wall s | User + system s | Peak RSS bytes |
|---|---:|---:|---:|
| Release `grass_lib` | 30.29 | 32.02 + 7.69 | 316,964,864 |
| Production gate F–H3 | 52.48 | 47.87 + 4.59 | 690,651,136 |
| Unchanged / wider-print diag5 | 19.51 / 21.85 | 17.98 + 1.36 / 20.11 + 1.62 | 47,595,520 / 47,759,360 |
| S1a SLy 201 / 401 / 801 | 0.21 / 0.46 / 0.40 | 0.19 + 0.01 / 0.29 + 0.02 / 0.38 + 0.01 | 15,925,248 / 27,901,952 / 40,697,856 |
| Metric identity | 0.75 | 0.63 + 0.01 | 27,574,272 |
| Lorenz loose / unstable / stable | 17.49 / 27.17 / 56.09 | 15.67 + 1.79 / 24.85 + 2.29 / 50.62 + 5.41 | 690,503,680 / 689,750,016 / 689,766,400 |
| Stable polytrope reference | 1.91 | 1.83 + 0.00 | 2,162,688 |
| Outgoing extras / incoming six | 27.97 / 80.63 | 24.39 + 3.55 / 71.04 + 9.55 | 690,651,136 / 690,618,368 |
| C2 diag3 / diag4 | 27.62 / 17.44 | 26.85 + 0.60 / 15.80 + 1.54 | 78,856,192 / 75,972,608 |

The remaining per-case timings and successful exit records are in `logs/`. Swapouts held at 136736 and the lane finished inside both budgets. The first production invocation stopped before assembly because scratch `Cont/` was missing (`tree/src/core/sphere_mod.f90:217`). Creating the output directory resolved it. The first S1a wrapper link had an escaped format literal, and the metric audit first used the wrong angular derivative arity (`tree/src/perturbation/perturbation_grid_mod.f90:187`). Corrected the scratch drivers before taking measurements. Diagnostic logs retain the errors.

Reuse search `rg -n 'displacement_point|displacement_projection|prepare_local_maps|surface_fitted_quadrature|smallest_qnm_eigenvalue|trapezoid|cheb_diff_matrix' tree/src`. `production_root.f90` uses public setup and solve calls throughout. `measure_results.f90` (`read_production`) parses text logs and has no production solver analogue. `measure_c2.f90` does arithmetic on printed roots.

| Scratch routine or imported body | Nearest production code and reason |
|---|---|
| S1a `test_S1a_on_grass_bg`, `eval_disp_euler_1d` | `D:436–452,555–585,970–1025`. Preserves the external spherical-only injection and fluid projection for reproduction. Calls public setup, geometry and fluid-row evaluation. |
| S1a `integrate_from_right_nonuniform`, `solve_complex_gz` | `tree/src/tool/donutization_mod.f90:246–261` is a scalar definite trapezoid. The imported routine builds the whole inward primitive with the specified endpoint. `tree/src/qnm/qnm_mode_mod.f90:142` returns one eigenvalue. The imported solve returns the full complex QZ spectrum. |
| Identity `displacement_point`, `complex_stress`, `measure_constraint`, `measure_rows` | `D:939–959,970–1025` are private. Copied the point body and exposed local δp, with the production real/imaginary split. Called public metric row evaluation. The two measurements use interior weighted RMS. Compare the max-based diagnostic at `tree/src/qnm/qnm_mode_mod.f90:1563–1616`. |
| Independent polytrope `eos`, `tov`, `coefficients`, `full`, `outward`, `rhs_u`, `log_branch`, `rhs_t`, `equilibrium`, `roots`, `report_modes` | Reused the reference from `tree/records/qnm/m0_radial_qnm_evidence/chandrasekhar_disposable.f90`. Nearest equilibrium at `tree/src/core/sphere_mod.f90:109–245`. The active modes use the distinct production displacement closure in `D:595–805`. Extended the archived scan bounds and storage length. |
| Imported isotropic TOV and geometry (`solve_isotropic_tov`, `iso_tov_rhs`, `iso_tov_rk4`, `eos_at_h_loc`, `iso_point_at_r`) | Nearest `sphere_mod.f90:109–245`, `T:32–46`, `stationary_metric_mod.f90:130`. Kept the external diagnostics as written for reproduction, with their separate 1D background. |
| Imported spectral assembly and interpolation (`l0_spherical_node_block`, `build_spectral_A_terms`, `assemble_spectral_A`, `setup_2dom_grids`, `cheb_lobatto_diff_exact`, `build_cheb_bary_interp`, `build_bary_interp`) | `T:164–204,249–350`, `tree/src/tool/cheb_mod.f90:144–176`, `tree/src/tool/toolkit_mod.f90:188–221`. Separate Chebyshev matching, boundary rows and interpolation retained as written. |
| Imported vector and spectral solves (`build_spectral_L1_terms`, `assemble_spectral_L1`, `l0_vector_node_block`, `report_quadratic_spectrum`, `find_L1_eigenpair`, `eval_S_spec`, `eval_S_3dom`, `polish_spec_root`, `smallest_ev`, `eval_disp_stress_1d`, `eval_disp_euler_1d`) | `tree/src/qnm/qnm_metric_rows_mod.f90:20–70` for the gauge contraction, `D:555–585,595–805,970–1102` for metric response, fluid and roots. The vector spectrum is a separate calculation. Original imported bodies retained for the rerun, including the spectral tests outside Test 2. |

## Scope limits

Discrete gauge equivalence, multiplicity of a production vector root, phase conjugation beyond the six checked roots and an independent unstable reference remain open. Scope is the spherical models and the archived phase and vector tests. This lane added no production implementation, new OscillationTub calculation, wider model survey or further vector-resonance experiments.
