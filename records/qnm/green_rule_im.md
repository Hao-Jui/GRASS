# Cell Green rule and Im ω of the m = 0 F pole

**GAIN on MPA1_SR and SLy_SR at QNM 801 × 8.** CELL 201 with evaluator filling lowers the matched-TOV Im error by 4.49× and 10.10× relative to NODAL 3201. CELL 801 also passes on both stars using the stock receiver, making it the measured choice for that path.

GR, uniform rotation, MDIV 41 Legendre, LMAX 10, $e_c=8.6622797046284025\times10^{14}$ and $2.0\times10^{15}$ g cm⁻³, respectively. Base `c53d40b`, main parameter panel and authenticated SR tables. Displacement (5,3), eight rays, production Müller defaults. Equilibria used the strict $10^{-12}$ radius and active-field stop. CASE and BACKGROUND log SDIV, MDIV, rule, actual CELL target calls and final update. [MPA1 density](m0_fixed_point.md#full-iteration-from-tov) · [SLy density](qnm_survey_robustness_2.md#part-b-sly_sr-f-frequency) · [Stop and target call](../../src/theory/rotation_solver_mod.f90#L48) · [Rule dispatch](../../src/theory/spin_integration_mod.f90#L322) · [Root solver](../../src/qnm/quasiradial/displacement_qnm_mod.f90#L1442)

**R0.** NODAL 1601 → 801 gives $2.4385954677126938-6.096961291004757\times10^{-7}i$. The archived relaxed pole is $2.4385954676631787-6.097680071697542\times10^{-7}i$. Signed gaps are $+4.95\times10^{-11}$ in Re and $+7.19\times10^{-11}$ in Im. Final equilibrium update $6.44\times10^{-13}$. The Re gap passes the $10^{-8}$ bar. [Recorded pole, line 129](m0_fixed_point.md#L129) · [R0 log](../../build-test/green_im/cases/mpa1-n1601-r801/run.log)

**Receiver.** Nested takes every `background_refinement`-th radial donor node and uses the stock angular interpolation. Evaluator fills the receiver with `green_evaluate_matter`, which invokes `green_evaluate` for the metric and returns first-integral matter. All fills use the receiver grids' native stencils, field jets and surface products. Quadratic applies `regrid_fields` off the donor nodes. The evaluator and quadratic receiver adapters live in the scratch build. [Donor grid](../../src/main.f90#L24) · [Receiver and jets](../../src/perturbation/perturbation_grid_mod.f90#L479) · [Evaluator](../../src/theory/green_matter_mod.f90#L16) · [Quadratic map](../../src/core/regrid_mod.f90#L168)

**Reference and scale.** The archived mapper and rebuilt TOV profiles give the reference on each perturbation grid. Both MPA1 input hashes match the archive after linking the archived EOS/AD objects into its converter. The SLy profile uses the same integration and map with its own EOS. All Im values are raw complex-pole readings. The diagnostic $E=|\operatorname{Im}\omega-\operatorname{Im}\omega_{\rm TOV}|$ is scaled by the MPA1 physical span (−0.8 to +2.9 mHz for χ ≤ 0.2, 3.7 mHz wide), with $\omega=2\pi f\,t_0$ and $t_0=1.2241\times10^{-4}$ s. The TSV also gives $|\operatorname{Im}\omega|$ relative to the same span, the error against zero spherical width. [TOV replay](../../build-test/green_im/mpa1-tov-archive.log) · [Physical sequence](qnm_f_spin_mpa1.tsv) · [Unit conversion](../../src/qnm/qnm_survey_route_mod.f90#L6)

## R1 · Spherical ladders at QNM 801 × 8

| EOS | Rule | SDIV | Fill | Re ω | Im ω × 10⁶ | E × 10⁶ | E / span | Background s | QNM s | RSS GiB |
|---|---|---:|---|---:|---:|---:|---:|---:|---:|---:|
| MPA1 | NODAL | 801 | Nested | 2.4386311588 | −2.419821 | 2.449837 | 86.09% | 0.224 | 24.111 | 1.58 |
| MPA1 | NODAL | 1601 | Nested | 2.4385954677 | −0.609696 | 0.639712 | 22.48% | 0.293 | 23.982 | 1.25 |
| MPA1 | NODAL | 3201 | Nested | 2.4385868152 | −0.124481 | 0.154497 | 5.43% | 0.472 | 24.053 | 1.21 |
| MPA1 | CELL | 201 | Evaluator | 2.4385835951 | +0.064420 | 0.034404 | 1.21% | 0.331 | 24.048 | 1.69 |
| MPA1 | CELL | 401 | Evaluator | 2.4385839982 | +0.044647 | 0.014630 | 0.51% | 0.496 | 23.759 | 1.70 |
| MPA1 | CELL | 801 | Nested | 2.4385840254 | +0.043087 | 0.013071 | 0.46% | 0.915 | 24.099 | 1.73 |
| MPA1 | CELL | 1601 | Nested | 2.4385840271 | +0.042984 | 0.012968 | 0.46% | 1.508 | 24.161 | 1.75 |
| SLy | NODAL | 801 | Nested | 1.4052580649 | −0.875198 | 0.744578 | 26.16% | 0.244 | 29.711 | 1.70 |
| SLy | NODAL | 1601 | Nested | 1.4052166045 | −0.315895 | 0.185274 | 6.51% | 0.334 | 30.047 | 1.72 |
| SLy | NODAL | 3201 | Nested | 1.4052063748 | −0.176193 | 0.045573 | 1.60% | 0.550 | 29.753 | 1.72 |
| SLy | CELL | 201 | Evaluator | 1.4052027303 | −0.126110 | 0.004510 | 0.16% | 0.373 | 29.959 | 1.71 |
| SLy | CELL | 401 | Evaluator | 1.4052030080 | −0.129705 | 0.000915 | 0.03% | 0.594 | 29.988 | 1.71 |
| SLy | CELL | 801 | Nested | 1.4052030277 | −0.130012 | 0.000609 | 0.02% | 1.059 | 29.849 | 1.74 |
| SLy | CELL | 1601 | Nested | 1.4052030290 | −0.130032 | 0.000588 | 0.02% | 1.955 | 29.294 | 1.76 |

**Cost at the NODAL 3201 error threshold.** MPA1 total wall is 24.525 s at NODAL 3201, 24.379 s at CELL 201 and 25.014 s at CELL 801. SLy totals are 30.303, 30.332 and 30.908 s. CELL 201 saves 30% and 32% of the equilibrium wall, respectively. The QNM solve dominates total wall.

**Background orders.** With $h\propto1/(\mathrm{SDIV}-1)$, log₂ of successive Im-difference ratios gives NODAL 1.90 / 2.00 (MPA1 / SLy). CELL gives 3.66 → 3.92 / 3.55 → 3.91 across its two triples. Adjacent orders against mapped TOV are NODAL (1.94, 2.05) / (2.01, 2.02) and CELL (1.23, 0.16, 0.01) / (2.30, 0.59, 0.05). The remaining CELL 1601 offsets from TOV are $1.3\times10^{-8}$ and $5.9\times10^{-10}$.

## Receiver controls and production spherical closure

| Case | SDIV → QNM | Fill | Re ω | Im ω × 10⁶ | E × 10⁶ | E / span | Background s | QNM s | RSS GiB |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|
| TOV MPA1 | 1601 → 801 | TOV map + nested | 2.4385839653 | +0.030016 | 0 | 0% | 0.182 | 24.125 | 1.72 |
| TOV MPA1 | 1601 → 401 | TOV map + nested | 2.4385806283 | +1.361343 | 0 | 0% | 0.177 | 11.695 | 0.86 |
| TOV SLy | 1601 → 801 | TOV map + nested | 1.4052029992 | −0.130620 | 0 | 0% | 0.170 | 29.103 | 1.34 |
| C1 CELL | 801 → 801 | Evaluator | 2.4385840254 | +0.043087 | 0.013071 | 0.46% | 0.857 | 24.000 | 1.73 |
| C2 CELL | 201 → 801 | Quadratic | 2.4385465828 | +8.999837 | 8.969821 | 315.20% | 0.331 | 24.400 | 1.71 |
| R2 CELL | 201 → 401 | Evaluator | 2.4385802563 | +1.396669 | 0.035326 | 1.24% | 0.320 | 11.898 | 0.87 |
| R2 CELL | 401 → 401 | Nested | 2.4385806613 | +1.375909 | 0.014566 | 0.51% | 0.505 | 12.099 | 0.88 |
| R2 NODAL | 1601 → 401 | Nested | 2.4385920285 | +0.771118 | 0.590225 | 20.74% | 0.298 | 12.098 | 0.88 |
| Dirac NODAL | 1601 → 801 | Nested | 2.4385225533 | 0 | 0 | 0% | 0.310 | 0.848 | 0.13 |
| Dirac CELL | 401 → 801 | Evaluator | 2.4385115006 | 0 | 0 | 0% | 0.507 | 0.862 | 0.12 |

C1 passes with max field difference $7.67\times10^{-14}$ and Im gap $3.03\times10^{-13}$. C2 moves Im by $+8.94\times10^{-6}$ from CELL 201 with evaluator filling. At QNM 401 the CELL poles approach the receiver's $+1.36\times10^{-6}$ TOV Im, about 48% of the physical span. Production dispatches a sphere to Dirac, whose stable F pole is real on both backgrounds. [Dispatch](../../src/core/analysis_mod.f90#L379) · [C1 log](../../build-test/green_im/cases/mpa1-c801-r801-eval/run.log) · [C2 log](../../build-test/green_im/cases/mpa1-c201-r801-quad/run.log)

## R3 · Rotating MPA1 at QNM 801 × 8

Fixed baryon mass 2 M☉, targets χ = 0.05 and 0.10. Both rules cold-started from the spherical model with the archived axis ratios and Müller seeds. The scratch rotating link applies the $10^{-12}$ stop to the production `Mb_goal` / `chi_goal` shooting route. [Sequence settings and seeds](qnm_f_spin_mpa1.tsv#L3) · [Rotating adapter](../../build-test/green_im/link-rotating.sh)

| Rule | SDIV | χ achieved | Fill | Re ω | Im ω × 10⁶ | Im (mHz) | Total s |
|---|---:|---:|---|---:|---:|---:|---:|
| NODAL | 1601 | 0.050000016 | Nested | 2.4367807240 | −0.74455812 | −0.96806 | 25.035 |
| CELL | 401 | 0.050000017 | Evaluator | 2.4367703384 | +0.00829742 | +0.01079 | 26.765 |
| NODAL | 1601 | 0.100000520 | Nested | 2.4314128344 | −0.53276884 | −0.69269 | 25.436 |
| CELL | 401 | 0.100000523 | Evaluator | 2.4314027027 | +0.21457916 | +0.27899 | 27.121 |

CELL shifts Im by +0.979 and +0.972 mHz, respectively. These are pairwise comparisons at the specified targets. An independent rotating reference, wider spins and production integration of the evaluator fill remain unchecked.

## Reproduction

From the worktree, `build-test/green_im/` contains build and case scripts, input namelists, logs and `results.rb`. Scratch Fortran adds zero procedures. `rg -n 'green_evaluate|regrid_fields|prepare_displacement_qnm|solve_displacement_qnm' src` locates reused bodies. The closest resource helper, found with `rg -n 'vm\.swapusage' records`, uses host calls denied in this sandbox. Scratch `watchdog.cc:main` uses live 10 GiB RSS enforcement and `wait4` peak RSS. [Prior guard](../neutral/static_tide_evidence/run_guard.sh#L7)

Reviewed `test_green_rule`, `test_qnm_tensor_grid` and `test_displacement_qnm`. The measurement uses the existing entry points and receiver controls, with zero added suite runtime. Timings are single samples, with receiver setup included in QNM wall. All 28 rows passed the log checks. Largest final equilibrium update $9.85\times10^{-13}$, peak RSS 1.76 GiB, zero swapout growth. The mapped TOV references resolve the comparison at SDIV 3201. [Full precision, settings, logs and fractions](green_rule_im.tsv)
