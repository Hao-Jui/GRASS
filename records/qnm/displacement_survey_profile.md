# N1 displacement survey profile

`dense products = 13.51 % of wall; bar 10 %` — N1 CI, 201 × 41 background, 201 × 8 perturbation grid, nine trials (orders 8,0).

Stock `8b3eb4727e2c460e447d3262d2f1692879e265b0`, macOS ARM64, GNU Fortran Release (`-g -O3 -march=native`), one BLAS thread.
Run from the repository root with `test_qnm_band_survey tests/qnm/displacement_survey_loewner.nml`.
The production Loewner callback requests both pencil derivatives. Each run passed all eight assertions, including three certified roots and zero incomplete windows.

| Main-thread category | Samples | Wall share |
|---|---:|---:|
| Dense products and coefficient evaluation | 230 | 13.51% |
| Block LU and solves | 658 | 38.66% |
| Assembly and metric sources | 504 | 29.61% |
| Weak projection | 29 | 1.70% |
| Other or unresolved | 281 | 16.51% |

The count run took 10.38 s wall and the sampled repeat took 10.41 s. Peak RSS was 0.91 GiB in both, with zero swapouts.
`/usr/bin/sample <pid> 240 5 -mayDie -fullPaths -file a-repeat.sample` attached to the repeat and ended with the process.
As in `weak_rule_cost.md:33`, each of the 1,702 main-thread samples contributes one leaf count. `dsymutil` and `atos` supplied source locations after sampling.

The dense subtotal comprises 132 samples in the three full-band derivative products, 43 in the second-derivative surface product, and 55 in `quadratic_block_value`.
The three full-band derivative products account for 7.76% by themselves. The design bar applies to the combined named routines, including their BLAS descendants.
The other category includes 189 samples with unresolved stack ancestry. Shares are sampling estimates.

Logs and inputs for reproduction are under `build-test/lu_far/logs/` (`a-count.log`, `a-repeat.log`, `a-repeat.sample`, `a-reduction.txt`) and `tests/qnm/displacement_survey_loewner.nml`.
