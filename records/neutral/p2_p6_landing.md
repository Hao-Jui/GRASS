# Neutral and Dirac trial optimisations

_2026-11-28 · Base `6a14833` · Tested source `6b0645e`_

`1f0c622` uses separable discrete derivatives and samples only the needed neutral trial jets. `6b0645e` builds Dirac Cowling terms from four displacement jets and removes unused projection work. `c5af743` shares the final band factorisation and solved trial columns. Supplied continuation references start in the primary space.

```mermaid
flowchart LR
  accTitle: Fresh neutral shooting and enrichment
  accDescr: Fresh shooting starts in the coarse space, finishes in the primary space and checks the certified point in the enriched space.
  coarse["(3,1) coarse shooting"] --> primary["(5,2) root and certification"] --> enriched["(6,3) enrichment"]
```

- Neutral P2 adds `sample_point` and `trial_source` from the base loops at `stationary_f_mode_mod.f90:390` and `:802` (+42 lines).
- P6 adds `complete_mode` from `stationary_f_mode_mod.f90:198` in `1f0c622` and `promote_neutral_reference` from the base embedding at `neutral_constraint_mod.f90:89` (+120 lines).
- Dirac P2 adds `accumulate_displacement_cowling` from the base loop at `displacement_qnm_mod.f90:757` (+21 lines).

**K1 passed.** Neutral energy, Gram, surface, sigma and continuity gaps were at most `1.42e-13`. Neutral (5,2) evaluation wall went from 9.399 to 3.107 s, and (7,3) from 14.646 to 3.445 s.
Dirac stiffness and inertia gaps were `5.18e-17` and `5.05e-16`. The worst O(1)-scaled gap was `3.51e-13` in roots with `|omega| >= 1e-3` and `2.40e-13` in squared roots below that cutoff. Dirac spectrum wall went from 17.31 to 15.70 s.

**K2 passed.** Frozen `R` and `R_enriched` gaps were `2.64e-14` and `1.28e-13` against `1e-12`. Factorisations went from two to one.
Live pairs used 401 radial nodes, 40 perturbation rays and CELL. The approved baryon masses were `2.0084011230010215` (N1 K100) and `2` (MPA1_SR).

| Model | Axis gap | T/W gap | Continuity gap | Enrichment shifts | Process wall (s) | (5,2) evaluations |
| --- | ---: | ---: | ---: | --- | --- | --- |
| N1 | `9.87e-6` | `3.16e-6` | `5.34e-6` | `1.285e-4 → 1.200e-4` | 60.53 → 39.39 | 5 → 5 |
| MPA1 | `1.97e-9` | `7.10e-10` | `4.87e-12` | `1.748242e-6 → 1.748399e-6` | 61.85 → 25.53 | 5 → 3 |

The three live gaps use a `1e-5` bar. N1 axis parity is marginal. The live enrichment guard is `1e-3`. The existing 801-node CELL failure is recorded in the archive as `K2-cell-blocker.txt`. [Quadrature guard](../../src/core/eos_product_quadrature_mod.f90#L518)

**K3 passed.** The single `ctest --preset release -j 2` run passed 75/75 in 321.15 s. Dirac F, H1 and growth pin errors were `3.14e-14`, `7.77e-16` and `8.84e-13` relative, below `1e-10`. The displacement quadrupole root was `1.6617575063687 + 8.1919967833093e-4 i`, with relative real and imaginary pin gaps `1.87e-4` and `1.73e-4`. No pins were relaxed.

The 401-node live pairs ran alone with zero swapouts and peak RSS at most 831 MiB. The host logs also retain the interrupted Dirac timing.

The archive includes captured matrices, per-run timings and host logs, fixtures, the suite log and the recorded 801-node refusal. [Evidence](p2_p6_evidence.tar.zst) · [MD5](p2_p6_evidence.tar.zst.md5)
