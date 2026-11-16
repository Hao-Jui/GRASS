# Rotating MPA1 neutral solver: measured split, incomplete attribution

2026-11-16; diagnosis only. Private archive `0639afc209a4d1fde8bf28c3ce2efe6c417b882e`.
Source citations below refer to that archive. Production source/tests unchanged; no fix.
Restart 18:48:43 UTC, hard stop 21:48:43 UTC; private path `~/.celephais/scratch/grass-rotdiag`.
401x41, trials (5,3), axis .99 for diagnostics; N1 before MPA1 for every instrument.
Only the two EOS-name refusals were removed; reproduction omitted unrelated variant/refusal checks.

## Verdict and mechanism

**Measured C:** radial quadrature underintegrates the MPA1 projected operator.
`src/neutral/nonaxisymmetric/stationary_f_mode_mod.f90:416` uses one 401-point Gauss rule
per surface-fitted ray; EOS sampling and volume weights are at `:434–444`.
Those weights enter A/G at `src/neutral/axisymmetric/axisymmetric_neutral_mod.f90:302–307`;
`prepare_local_maps:779–801` supplies the sound-speed factors, including kappa_tilde.
Keeping background, metric columns, trials, angular nodes and quotient space fixed, replacing
radial integration by native-cell/EOS-knot panels moves lambda from +1.250696e-8 to
-9.377916e-4. Whitened A/G change 1.6235%/1.5708%; branch overlap 0.999991156.
Falsifier checked: 4-/8-point panels differ by only 7.6791e-8 in lambda; N1 shift is -3.1263e-9.
This establishes integration error, not an incorrect continuum weight or EOS evaluation.
**Inferred:** the old root slope maps this to -0.6794% in central energy at axis .99,
comparable to the reproduced +0.64569% gap. This is a local estimate, not a corrected root.
The +1.5837% nonrotating extrapolant is **not attributed** by an axis-.99 observation.

**Measured A:** the chain-rule displacement map violates the native-grid transport identity.
`axisymmetric_neutral_mod.f90:770` sets grad(n)=(n/cs2)grad(ln u^t), through
`prepare_local_maps:779`, used by `fluid_source:356–375` and `quadrature_response:463–487`.
Differentiation of the sampled density does not commute with this chain evaluation.
MPA1 signed baryon source is 2.369333e-3; density-chain contribution is 2.377034e-3,
product-rule contribution 2.906122e-6, conservative flux -1.060715e-5.
The crust-stencil chain contribution is 2.739359e-3, versus -3.623247e-4 elsewhere.
These are mode-normalized geometric integrals including 2pi, not converted baryon masses.
Falsifier checked: independent u^t agrees to 4.44e-16 and the signed split closes to roundoff;
N1 chain energy in the same feature mask is only 8.25e-11.
**Inferred:** A explains this discrete nonclosure. Its root effect remains unassigned.

**Measured Euler:** the failure is real, but its producing body is **not established**.
`physical_defects:657–664,704` regrids delta-H and differentiates it with `field_jets`;
replacing that reconstruction by derivatives of the direct algebraic response changes
0.541108 to 0.870590, not to a pass. Changing only grad(delta-H) gives 0.870593.
Direct values match `quadrature_response:487` to 8.77e-14 relative; derivative half-step
changes the normed row vector by 4.6124e-4. B as a measurement-only explanation is refuted.
More than 99.97% of the measured squared norm lies outside stencils spanning H=.02551.
Largest terms are at s=.30785–.30815, H=.46391–.46408, near the inner EOS feature
(`eos/MPA1.dat:5543`), rather than the known crust feature (`:5183–5186`).
The one allowed trial enrichment does not assign this defect to E (details below).
Stop under the pre-registered unresolved-size rule; no .995 diagnostic or further trial sweep.

## Observations and commands

Full reproduction commands/root steps: [rotdiag_reproduction.log](m0_realistic_evidence/rotdiag_reproduction.log).
Ordered D/B/A/C/E commands and key output: [rotdiag_observations.log](m0_realistic_evidence/rotdiag_observations.log).
From `n1` then `mpa1`, each command is
`../run_job.sh ../logs/<case>_<tag> ../build/tests/rotating_diagnosis <namelist>`.
Exact runnable loops, namelists and archive recipe: [rotdiag_reproduce.sh](m0_realistic_evidence/rotdiag_reproduce.sh).

| Observation (tag / namelist) | Key measured result, N1 / MPA1 | Candidate removed or retained |
|---|---|---|
| Reproduction: `test_m0_rotating reproduce.nml` | gaps -.0027910,-.0013516,-.00047752 / +.0064569,+.012738,+.014597; limit +.00010520 / +.015837 | All main quoted digits reproduced; MPA1 expected 12 pass, 2 fail |
| D: `d / stage1.nml` | combined true residual 1.5358e-8 / 4.6829e-6; MPA1 half-step 4.6868e-6, nonadditivity 1.3518e-8 | FD nonadditivity is small; D as equilibrium bias remains open |
| B: `b / stage2.nml` | measured/direct Euler .0013254/.0011536 / .541108/.870590 | Refutes B alone and crust-localized Euler failure |
| A: `a / stage3.nml` | native modal energy -5.428985e-4 / -2.944432e-3; MPA1 density-chain part -1.778337e-3 | Establishes discrete chain mismatch, not its root shift |
| C: `c / stage4.nml` | panel lambda -1.849568e-9 / -9.377916e-4 | Establishes radial integration error; does not remove asymmetry |
| E: `e / extra.nml` | (7,3) measured/direct Euler .000687409/.000194012 / .538704/.867208 | Only a 0.44% measured-defect decrease for MPA1; E not established |

Reproduction at axis .99: Euler band .99248/.96193; metric true 2.8963e-8/4.8607e-8;
baryon 3.7468e-16/3.3258e-16; Delta-j 5.2821e-16/1.1226e-14;
A/W asymmetry .058425/.28461 and .28571/.99613, respectively.
The pointwise baryon/Delta-j checks use their construction maps; they do not test native transport.
D uses `metric_operator:379–402` and the production frozen equilibrium tangent;
its denominator is norm(J_metric)+norm(J_fluid), unlike the per-column RHS normalization.
combined MPA1 residual exceeds the columnwise report. Separate J_metric+J_fluid gives 4.6843e-6;
block residuals rho/gamma/alpha/omega are 1.3498e-5/2.3446e-8/4.5963e-6/1.8577e-6.
No response-correction sensitivity or equilibrium-first-law diagnosis was performed.
B feature/else contributions (add in quadrature) are .00902865/.541032 measured,
.00897669/.870543 direct. N1 derivative half-step change is 5.4600e-8.
A native MPA1 energy splits into chain -1.778337e-3, product -1.965295e-6,
j-gradient +8.236864e-7, flux -1.164954e-3; closure -9.50e-19.
Feature/else chain energies are -2.041242e-3/+2.629056e-4.
Quadrature-minus-native energy is +2.944445e-3; this is not the C correction.
Native totals include surface-stencil errors: N1 total chain energy +7.516999e-4;
therefore this native form is not certified as a replacement operator.
C uses 232878 MPA1 panels; 4-/8-point original-mode actions -1.024893e-3/-1.025059e-3.
A/W asymmetry remains .285908/.996212; hence integration does not explain that asymmetry.
N1 uses 377746 panels; its 4-/8-point lambda difference is 5.60195e-11.
Only inactive vacuum samples were omitted for N1, angular-mean s width <1e-12; none for MPA1.
Harness repairs: tolerate either H ordering in the first cell and inactive vacuum at the existing
surface-root tolerance. No background change. Panel comparisons were completed once per EOS.
E uses the existing polynomial families (`trial_functions_mod.f90:101–126`) with j=7,k=3.
Ranks 44->50 / 43->50; lambda -7.220822e-6 / +8.120843e-5; overlap .999999922/.999962456.
Euler band .992469/.985087; A/W asymmetry .062920/.326168 and .315396/1.102264.
Metric residual unchanged; baryon/Delta-j remain <1.2e-14. The same inner MPA1 nodes dominate.
This is one decrease, not evidence of convergence or a refutation of every possible trial-space error.

## Limits, radial contrast and proposal only

Postprocessing uses logged root secants and adjacent EOS-table d(ln e)/dH, with no new solver run.
MPA1 slopes are -0.2028263 and 1.469440: C implies -0.0067942 in ln e; E implies +0.00058825.
N1 C/E estimates are -1.82e-8/-4.20e-5. These are not additive causal corrections.
Original MPA1 middle root lies 0.0011931 off the line through the outer two deltas;
no claim of a linear physical limit, corrected extrapolant, or complete explanation of +1.5837%.
The 0.2–1.4% equilibrium first-law violation is standing evidence, not newly measured or caused here.
No EOS or equilibrium-solver fault is established. Large Euler defect remains unassigned.

`src/neutral/axisymmetric/radial_neutral_mod.f90:98–102` imposes integrated Euler directly.
It evaluates baryon compatibility on fixed-s perturbations (`:131–137`), including 3 delta(r_e)/r_e,
and uses the actual EOS number derivative (`:244–249`). The Eulerian map (`:119–130`) is output-only.
**Inferred proposal:** preserve that fixed-coordinate/conservative principle in rotating baryon transport;
reuse `radial_baryon_compatibility` as the zero-spin reference. Its spherical body cannot directly replace
rotating rows 3,4,7 or supply Delta-j. Replacing only grad(n) would leave product-rule inconsistency.
The smallest established-target proposal is C: parameterize `surface_fitted_quadrature` with
cell/EOS-knot panels, retaining `quadrature_response`, `gauss_legendre` and `brent_core`.
Neither proposal is a demonstrated fix of the Euler defect or the nonrotating limit; no fix implemented.

## Reuse, evidence and resource limits

Production functions added: **none**. Search used
`rg -n -w 'apply_jacobian_fd|prepare_local_maps|physical_defects|quadrature_response|radial_baryon_compatibility|surface_fitted_quadrature' src tests records/neutral/m0_realistic_evidence/astra_diagnose.f90`.
Disposable Fortran in [rotdiag_private.patch](m0_realistic_evidence/rotdiag_private.patch):
`diagnose_tangent` reuses `apply_jacobian_fd`; `response_column` moves, rather than duplicates,
`quadrature_response`; `diagnostic_background/point` call existing interpolation, geometry and maps;
`diagnose_euler/transport` reuse field jets/integrals and `astra_diagnose.f90:267–297`'s split;
`diagnose_quadrature`, `quadrature_enthalpy`, `accumulate_panels` extend `astra_diagnose:314–372`
to rotating bilinear forms and call existing eigenpair/overlap bodies. No solver implementation in Python.
Disposable [postprocessor](m0_realistic_evidence/rotdiag_postprocess.py) reads only logs/EOS tables.
Guard estimates were <0.8 GiB initially, <0.4 GiB for C; E peak RSS <0.4 GiB.
Longest completed job: MPA1 reproduction 205.87 s; largest measured RSS <0.4 GiB; all zero swaps.
Each numerical class used `/usr/bin/time -l` and the [PID-owned guard](m0_realistic_evidence/rotdiag_guard.sh).
No main-checkout build/run, branch, worktree, push, HANDOFF edit, or tracked source/test edit.
Private archive, build and raw root-state dumps deleted (12 MiB allocated), 2026-11-16 19:27:12 UTC.
