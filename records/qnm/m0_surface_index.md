# SLy surface index and nonrotating displacement F

2026-11-20. GRASS source `874548b556817e29edcc8244af9f626b2e39e19a`.
[M] denotes a measurement, [P] arithmetic, protocol or interpretation.
All commands below run from the session scratchpad `surface_index/` on the copied source and copied OscillationTub.
Scratch prefix: `/private/tmp/claude-501/-Users-horay-ptmp-GRASS/7b9f980c-6b04-4847-963a-de3beb916ebc/scratchpad/surface_index`.
`locked.zsh` acquires `/tmp/GRASS-suite.lock.d` for each build, generation and solver command, retries every 20 s,
runs `/usr/bin/time -l`, sets OpenMP, Accelerate and OpenBLAS thread limits to 1, and releases the lock on exit.
Builds use `-j 2`. Build scripts and named logs are in the scratch directory.

[P] Fixed: nonrotating GR, central energy density 2.0e15 g/cm³, 21 angular background points,
closure n_mu=8, trial (8,0), Jacobi `alpha=0`, coefficient form requested,
default half surface source weight, and background tolerance 1e-12. Setup-only (5,0) supplies the other Gram condition.
Seed the existing degree-4 sampled search from OscillationTub F, using 7.69133e-4 per Hz.
On this tree the seeded interface accepts one numeric tolerance. Evaluate B2's archived Rule R interpolation at the
OscillationTub seed and pass that value to the seeded search.
No production functions added. Scratch callback `sample` binds the state and delegates to `evaluate_survey_trial`.
Searches `rg -n 'sampled_qnm_roots|evaluate_survey_trial|survey_node_counts' src/qnm` and
`rg -n 'mass_radius' src` located existing search, evaluation, node check and radius routines.
Reuse the B2 `model_at.inc` background and the archived `grass_to_ot.awk` tail converter.

## N0. Known answer

```sh
/bin/zsh ./locked.zsh /bin/zsh ./build_grass.zsh > build_grass.log 2>&1
/bin/zsh ./locked.zsh /bin/zsh ./build_harness.zsh > build_harness.log 2>&1
/bin/zsh ./n0.zsh
```

[M] `n0.zsh` invokes `gen.zsh SLy_g18`, `run_ot.zsh ot_step SLy_legacy eos/SLy_g18.dat 0 2.0e15` and
`run_grass.zsh SLy_g18 401 ot_step/Dat/SLy_legacy_radial.dat` under the lock.
The generator uses `grass/eos/SR_Lindblom/spectral_eos out=eos/SLy_g18.dat`.
`gen_SLy_g18.log`: MD5 `b410e54ed448987d4e0eb38f06e2e024`.
Legacy two-row-secant conversion gives OscillationTub M=1.9881809919 M☉, R=10.4210 km and F 1827.03209485 Hz
(`ot_SLy_legacy.log`, `ot_step/Dat/SLy_legacy_radial.dat`), reproducing the archived control.
`grass_SLy_g18_401.log`: `ROOT 1.394651796137868E+00 2.911200628486296E-03 1.807313909899336E-12 0 0`.
[P] Relative difference from 1.3946518 is 2.77e-9, within 1e-8.
[M] GRASS and harness builds 20.03 and 6.62 s wall; N0 generation/load, OT and GRASS 0.25, 0.65 and 19.43 s.
Peak RSS 3.087 GB (GRASS). Timing excludes lock wait.

## N1. Generated variants and joins

[M] `/bin/zsh ./n1.zsh`, followed by
`/bin/zsh ./locked.zsh /bin/zsh gen.zsh SLy_g2near name=SLy gamma_start=1.9999999999999998`.
Each generator call uses `name=SLy gamma_start=<request> out=eos/<name>.dat` after N0.
The fixed SLy cubic is continued to its first crossing of the requested Γ below p0
(`eos/SR_Lindblom/spectral_eos_mod.F90:136–180,227–249`).
GRASS infers Γ from the three-row log-p/log-n PCHIP endpoint (`src/core/eos_mod.f90:143–169,226–241`).
The exact 2.0 request refused at generator validation (`:270–271` in the generator module):
`ERROR STOP validate_table: first-row Gamma outside (1.1, 2], nothing written`.
The immediately preceding binary64 input passed with spectral first-row Γ=1.9999999999999998 and the loaded value below.
Exact Γ=2, including the loader's exact-2 surface response branch (`src/core/eos_mod.f90:483–487`), is untested.

| Scratch EOS | Request | Loaded Γ [M] | N [P] | Join e/c² (g/cm³) [M] | Δln p [P] | Maximum adjacent Δln(dp/de) [M] |
|---|---:|---:|---:|---:|---:|---:|
| SLy_g18 | 1.8 | 1.799999910035 | 1.25000014 | 7.845283601445e13 | 1.609870951532e-3 | 1.1955e-3 |
| SLy_g15 | 1.5 | 1.499999827786 | 2.00000069 | 5.407840243662e13 | 1.712874391290e-3 | 1.2720e-3 |
| SLy_g43 | 4/3 | 1.333333111157 | 3.00000200 | 4.243216580305e13 | 1.770618777458e-3 | 1.3149e-3 |
| SLy_g2near | 1.9999999999999998 | 1.999999957058 | 1.00000004 | 9.779400691114e13 | 1.539518113999e-3 | 1.1433e-3 |

[M] `gen_<name>.log` prints join energy density, tail Γ and stiffness. All are below the neutral solver's stiffness warning
threshold of 0.1 (`src/neutral/neutral_result_mod.f90:25–28`).
[P] Variants differ in join density and table spacing as well as N.
The continuous EOS can differ from the control below the higher of the two join densities:
7.845283601445e13 g/cm³ for Γ=1.5 and 4/3, and 9.779400691114e13 g/cm³ for near 2.
Above that density the continuous spectral EOS is shared. The changed interpolation grid spans the full table.

## N2. Matched references and convergence

```sh
/bin/zsh ./n2_corrected.zsh
/bin/zsh ./locked.zsh /bin/zsh ./summary.zsh > summary.log 2>&1
```

[P] For each loaded EOS, `run_ot.zsh <ot_step|ot_half> <name> eos/<name>.dat <loaded Γ> 2.0e15`
uses the loader's printed Γ in the existing converter's polytropic tail. OscillationTub keeps its archived
surface cutoff (`ot_step/src/background/mod_tov_tab.f90:90`). TOV steps are 0.005 and 0.0025 km.
`run_grass.zsh <name> <201|401> ot_step/Dat/<name>_radial.dat` prints the exact seed and tolerance.
The control 401 root is reused from N0. Matching the tail Γ shifts its nominal OT F by 5.12e-9 relative.
The scratch converter initially received column 9 (tail a) of the loader line, which caused OT's
`radial_modes: total node count disagrees with root count` on the control. The field dump in `plan.md`
identifies Γ in column 8. The corrected runner checks the field and its range, and the matched run reproduces
the control mass and frequency. Excluded wrong-input attempts remain in scratch.

| EOS | GRASS M at 401 (M☉) | GRASS areal R at 401 (km) | OT M (M☉) | OT R (km) | OT F (Hz) | Half-step ΔF/F |
|---|---:|---:|---:|---:|---:|---:|
| SLy_g18 | 1.988789605 | 10.422142 | 1.988180989 | 10.4210 | 1827.032104 | −6.6551e-7 |
| SLy_g15 | 1.988671694 | 10.450964 | 1.988181832 | 10.4415 | 1827.019470 | −3.4786e-7 |
| SLy_g43 | 1.988691120 | 10.484209 | 1.988180836 | 10.4545 | 1827.020224 | +1.1750e-8 |
| SLy_g2near | 1.988831904 | 10.410113 | 1.988179535 | 10.4100 | 1827.047013 | −9.8615e-7 |

[M] Frequencies and backgrounds above are in `grass_*.log`, `ot_{step,half}_*_matched.log`,
and `ot_{step,half}/Dat/<name>_radial.dat`. All eight closure roots have zero nodes on both rays,
status 0, and certificate estimates below 1.9e-12. OT F has zero radial nodes.

| Γ target | n_s | Re ω [M] | Im ω [M] | Re error (%) [P] | cond₂ G (5,0) [M] | cond₂ G (8,0) [M] |
|---|---:|---:|---:|---:|---:|---:|
| 1.8 | 201 | 1.379686116867 | +7.529188660e-3 | −1.8178202 | 179.3941 | 516.6364 |
| 1.8 | 401 | 1.394651796138 | +2.911200628e-3 | −0.7528221 | 179.4560 | 516.8827 |
| 1.5 | 201 | 1.396925104040 | +2.303773851e-3 | −0.5903600 | 235.8600 | 885.9802 |
| 1.5 | 401 | 1.401962148802 | +8.623974824e-4 | −0.2319078 | 235.9626 | 886.5841 |
| 4/3 | 201 | 1.415583901497 | −2.602918201e-3 | +0.7374179 | 323.0884 | 1644.7381 |
| 4/3 | 401 | 1.406423934279 | −3.001110558e-4 | +0.0855657 | 323.1698 | 1645.3095 |
| near 2 | 201 | 1.405191523407 | +8.326312498e-5 | −0.0036027 | 160.2308 | 415.1436 |
| near 2 | 401 | 1.404969472929 | +8.722744952e-5 | −0.0194043 | 160.2747 | 415.2833 |

[P] Relative real error uses the nominal OT F, and p uses its absolute value.
Complex p uses |ω−ω_OT|/ω_OT. All arithmetic reproduced by `summary.zsh`.

| Γ target | p, real | p, complex | p, abs(Im ω) | Gram exponent at 401 | 2N |
|---|---:|---:|---:|---:|---:|
| 1.8 | 1.272 | 1.279 | 1.371 | 2.251 | 2.500 |
| 1.5 | 1.348 | 1.353 | 1.418 | 2.816 | 4.000 |
| 4/3 | 3.107 | 3.108 | 3.117 | 3.463 | 6.000 |
| near 2 | −2.429 | −1.555 | −0.067 | 2.026 | 2.000 |

## N3. 801-point confirmation

`/bin/zsh ./n3.zsh SLy_g43 > n3.log 2>&1`. [P] Select Γ=4/3 by the highest 201→401 observed p (3.107),
the only value above 1.5. Linear scaling with fixed angular grid and block bandwidth (`src/qnm/qnm_tensor_grid_mod.f90:291–312`)
gave 6.212 GiB for Γ=4/3 and 5.743 GiB for the control before launch, from measured 401 peak RSS in `n3.log`.
Both are below 10 GiB.

| Γ target | Re ω [M] | Im ω [M] | Re error (%) [P] | p real 401→801 [P] | p complex [P] | p abs(Im ω) [P] | RSS (GB) [M] |
|---|---:|---:|---:|---:|---:|---:|---:|
| 4/3 | 1.405194316913 | +2.914879228e-5 | −0.0019377 | 5.465 | 4.957 | 3.364 | 5.258 |
| 1.8 | 1.401151723569 | +1.081577801e-3 | −0.2902698 | 1.375 | 1.379 | 1.428 | 5.174 |

[M] Both status 0 and zero nodes on both rays. Estimates 5.89e-12 and 6.97e-12.
At 801, cond₂ G for (5,0)/(8,0) is 323.197/1645.489 (4/3) and 179.469/516.929 (1.8).
`grass_SLy_g{43,18}_801_matched.log` contains the exact invocations, roots and `time -l`.

## N4. Interpretation and cost

[P] (a) Integer N alone fails as a finite-grid predictor. The near-1 model's real error increases 5.39× on refinement,
the near-2 model's p (1.348) is close to the 1.25 control (1.272), and the near-3 model has p=3.107.
The loader gives all four noninteger N, including 3.000002, so exact-integer regularity remains untested.

[P] (b) Changing the low-density continuation changes convergence in this family. Γ=4/3 gives 8.8× smaller
absolute real error than the control at 401 and 150× smaller at 801. Its absolute imaginary part at 801 is 37× smaller.
At 801 the near-3 real and imaginary errors both reverse sign. The two refinement intervals support an accuracy gain
over the control. They leave the asymptotic exponent and attribution to N alone unresolved.

[P] (c) A common interior fit did not give common convergence. A strictly tail-insensitive outcome would have shown
similar errors and orders across these runs, which the matched comparison excludes for the regenerated tables.
The join, interpolation spacing, and derivative representation vary with the endpoint. Their separate contributions
remain unverified. TOV step halving changes F by at most 9.87e-7 relative. OT's surface cutoff was held fixed.

[P] The 401 Gram exponents log(cond₈/cond₅)/log(8/5) rise with N. Near 1 gives 2.026 versus 2N≈2.
For N≈2 and 3, the observed 2.816 and 3.463 are below 4 and 6. This finite-degree comparison leaves the
asymptotic j^(2N) law untested.

[P] Γ=4/3 is the candidate for an SLy_SR regeneration aimed at radial refinement accuracy. The near-2 variant
has the smallest 401-point real error and worsens on refinement. Retain the existing production tables until a
regeneration decision is made. MPA1_SR is outside this measurement and would need its own matched reference
before carrying over the recommendation. Production Jacobi α remains 0 throughout this comparison.

| Step | Wall (s) [M] | CPU (s) [M] | Peak RSS (GB) [M] |
|---|---:|---:|---:|
| One-time builds | 26.65 | 38.33 | 0.287 |
| N0 control | 20.33 | 19.92 | 3.087 |
| N1 generation/load, including 2.0 refusal | 0.22 | 0.16 | 0.009 |
| N2, 8 matched OT and 7 new closure runs | 106.78 | 106.20 | 3.339 |
| N3, 2 closure runs | 79.38 | 79.31 | 5.258 |
| N4, summary calculation | 0.05 | 0.03 | 0.003 |

Step costs sum named `time -l` logs and exclude lock wait and wrong-input attempts.
No solver log reported a swap, and observed system swap usage stayed at 1434.44 MB through the 801 runs.
