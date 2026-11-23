# IL perturbation-grid ladder on a fixed background

2026-11-23 · dev `56f8416` · 1601 equilibrium radial nodes, eight perturbation rays

Only N1 f-mode Im passes the second-order test (1/72 root components). The 201 surveys recovered all 36 classes. The seeded 101+201 pair cost 1.08–1.15× a single 401 polish and improved both Re and Im for 1/35 comparable roots. This ladder gives no basis for a general factor-4 extrapolation or a change in survey resolution. [Per-root data](il_pert_ladder.tsv) · [Run ledger](il_pert_ladder_evidence/jobs.tsv)

## Measurement

- Release `56f8416`, GNU Fortran 15.2, Accelerate, one thread. GR and uniform rotation, Legendre MDIV 41, equilibrium tolerance $10^{-12}$. N1 and SLy_SRq are spheres at $e_c=2\times10^{15}$ g/cm³. MPA1_SR walks from the 2 $M_\odot$ baryon-mass sphere to axis ratio 0.88 at the same baryon mass, starting the sphere from $e_c=10^{15}$ g/cm³. [Archived fixture commands](il_survey_calls_evidence/resources.log#L31-L55)
- The test namelists set `background_refinement=16,8,4,2,1` at $n_p=101,201,401,801,1601$. The production mapping gives 1601 equilibrium radial nodes each time. The equilibrium is solved before setting the perturbation stride. Both grids, the restart header and ten equilibrium fields, plus mass and central/EOS scalars, were bytewise compared with `cmp` against the corresponding 401 survey. Eight perturbation rays, trial set (8,1), outgoing phase and the production surface package throughout. [Grid mapping](../../src/main.f90#L24-L26) · [Jet restriction](../../src/perturbation/perturbation_grid_mod.f90#L538-L585) · [Method and replay](il_pert_ladder_evidence/method.log)
- The unchanged own-201 gate gave $1.4149844063614+3.4172637827569\times10^{-4}i$, exactly matching the post-surface-package archive at printed precision. All 138,832 assertions passed. [Archived pin](il_survey_calls_evidence/turn3/landing/reach-ctest.log#L382) · [Replay](il_pert_ladder_evidence/own-201.log)
- The 401 survey supplies the root IDs and seeds for every polish, including 401 itself to give a common tolerance and timing baseline. The production outgoing Newton solver uses Muller on fallback, step tolerance $10^{-12}$, and the existing stagnation rule. A root match requires a finite frequency, status 0, reduced residual ≤ $10^{-8}$, the original wet Gauss polar/equatorial node counts, and the nearest 401 seed within 1% in the same signed branch. A class change between 401 and 801 stops that root before 1601. [Root solver](../../src/qnm/potential/potential_qnm_mod.f90#L2174-L2221) · [Node counts](../../src/qnm/potential/potential_qnm_mod.f90#L599-L624) · [Identity precedent](il_trial_jets.md#L68-L78)

## Errors and orders

The reference $R=X_{1601}$ uses the same equilibrium and applies only to matched roots. Signed errors are $(X_j-R)/R$ in Re and $(X_j-R)/|R|$ in Im, evaluated componentwise. Adjacent ratios are $D_{101}/D_{201}$, $D_{201}/D_{401}$, $D_{401}/D_{801}$, where $D_j=X_j-X_{2j-1}$. Adjacent orders are the base-2 logarithms of the ratio magnitudes. **Clean** requires the last two signed ratios in [2.8, 5.2] and all available adjacent differences to keep one nonzero sign. **Irregular** also covers smooth orders other than two. **Insufficient** indicates a missing fine-level match. The reference-order column contains $\log_2|E_j/E_{2j-1}|$ over the same three pairs. A pure $ch^2$ series gives adjacent ratios 4 and the last reference order $\log_2 5=2.322$. The Richardson column is the signed error of $(4X_b-X_a)/3$ for (101,201) and (201,401). IDs follow the order in each signed 401 survey. [Full-precision roots, diagnostics, errors and orders](il_pert_ladder.tsv)

### N1 sphere

| m/root (nodes) | Part | Signed errors 101 / 201 / 401 / 801 | Adjacent ratios | Adjacent orders | Reference orders | Richardson errors | Verdict |
|---|---|---|---|---|---|---|---|
| +2/01 (0,0) | Re | +1.06e-06 / +7.21e-07 / +2.50e-07 / +6.60e-08 | +0.709 / +2.57 / +2.78 | -0.50 / 1.36 / 1.48 | 0.55 / 1.53 / 1.92 | +6.10e-07 / +9.24e-08 | irregular |
| +2/01 (0,0) | Im | +2.47e-03 / +7.31e-04 / +2.01e-04 / +4.86e-05 | +3.28 / +3.47 / +3.14 | 1.72 / 1.79 / 1.65 | 1.76 / 1.86 / 2.05 | +1.51e-04 / +2.49e-05 | clean |
| +2/02 (0,0) | Re | -4.73e-06 / -5.06e-07 / -3.18e-08 / +3.92e-09 | +8.9 / +13.3 / -9.11 | 3.15 / 3.73 / 3.19 | 3.22 / 3.99 / 3.02 | +9.01e-07 / +1.26e-07 | irregular |
| +2/02 (0,0) | Im | -3.54e+00 / -2.37e-01 / -1.56e-02 / -8.79e-04 | +14.9 / +15.1 / +16.7 | 3.90 / 3.92 / 4.06 | 3.90 / 3.93 / 4.15 | +8.63e-01 / +5.84e-02 | irregular |
| +2/03 (1,1) | Re | -1.14e-05 / -1.45e-06 / -1.80e-07 / -2.00e-08 | +7.82 / +7.94 / +8.04 | 2.97 / 2.99 / 3.01 | 2.97 / 3.01 / 3.18 | +1.86e-06 / +2.44e-07 | irregular |
| +2/03 (1,1) | Im | +4.49e-03 / +7.23e-04 / +1.09e-04 / +1.54e-05 | +6.14 / +6.52 / +6.09 | 2.62 / 2.71 / 2.61 | 2.64 / 2.72 / 2.83 | -5.33e-04 / -9.50e-05 | irregular |
| +2/04 (1,1) | Re | -1.67e-05 / -2.15e-06 / -2.67e-07 / -2.96e-08 | +7.74 / +7.9 / +8.04 | 2.95 / 2.98 / 3.01 | 2.96 / 3.00 / 3.18 | +2.70e-06 / +3.59e-07 | irregular |
| +2/04 (1,1) | Im | -4.45e+00 / -2.62e-01 / -1.71e-02 / -1.01e-03 | +17.1 / +15.2 / +16 | 4.10 / 3.93 / 4.00 | 4.09 / 3.94 / 4.08 | +1.13e+00 / +6.45e-02 | irregular |
| +2/05 (2,2) | Re | -1.50e-05 / -1.94e-06 / -2.41e-07 / -2.70e-08 | +7.7 / +7.92 / +7.94 | 2.94 / 2.98 / 2.99 | 2.95 / 3.01 / 3.16 | +2.41e-06 / +3.24e-07 | irregular |
| +2/05 (2,2) | Im | -1.24e+00 / -1.04e-01 / -1.01e-02 / -9.45e-04 | +12.2 / +10.2 / +9.72 | 3.61 / 3.35 / 3.28 | 3.58 / 3.35 / 3.42 | +2.76e-01 / +2.10e-02 | irregular |
| +2/06 (2,2) | Re | -1.96e-05 / -2.54e-06 / -3.18e-07 / -3.54e-08 | +7.67 / +7.84 / +8 | 2.94 / 2.97 / 3.00 | 2.95 / 3.00 / 3.17 | +3.14e-06 / +4.22e-07 | irregular |
| +2/06 (2,2) | Im | -6.23e+01 / -4.44e+00 / -2.54e-01 / -1.62e-02 | +13.8 / +17.6 / +14.7 | 3.79 / 4.13 / 3.88 | 3.81 / 4.13 / 3.98 | +1.48e+01 / +1.14e+00 | irregular |
| +2/07 (3,3) | Re | -1.92e-05 / -2.49e-06 / -3.12e-07 / -3.43e-08 | +7.69 / +7.84 / +8.09 | 2.94 / 2.97 / 3.02 | 2.95 / 3.00 / 3.18 | +3.09e-06 / +4.14e-07 | irregular |
| +2/07 (3,3) | Im | -3.16e+01 / -3.07e-01 / +3.89e-01 / +6.27e-02 | +45 / -2.13 / +5.2 | 5.49 / 1.09 / 2.38 | 6.68 / -0.34 / 2.63 | +1.01e+01 / +6.21e-01 | irregular |
| +2/08 (3,3) | Re | -2.34e-05 / -3.08e-06 / -3.86e-07 / -4.34e-08 | +7.51 / +7.89 / +7.88 | 2.91 / 2.98 / 2.98 | 2.92 / 3.00 / 3.15 | +3.67e-06 / +5.14e-07 | irregular |
| +2/08 (3,3) | Im | -1.38e+05 / -2.26e+04 / -1.14e+03 / -5.94e+01 | +5.39 / +19.9 / +18.1 | 2.43 / 4.32 / 4.18 | 2.61 / 4.31 / 4.26 | +1.59e+04 / +6.02e+03 | irregular |
| +2/09 (4,4) | Re | -2.35e-05 / -3.13e-06 / -3.94e-07 / -4.43e-08 | +7.44 / +7.84 / +7.88 | 2.89 / 2.97 / 2.98 | 2.91 / 2.99 / 3.15 | +3.66e-06 / +5.19e-07 | irregular |
| +2/09 (4,4) | Im | -8.28e+02 / -1.23e+02 / -4.88e+00 / -1.06e-01 | +5.98 / +24.7 / +44.9 | 2.58 / 4.63 / 5.49 | 2.75 / 4.65 / 5.52 | +1.12e+02 / +3.44e+01 | irregular |
| +2/10 (4,4) | Re | -2.64e-05 / -3.63e-06 / -4.57e-07 / -5.14e-08 | +7.18 / +7.81 / +7.9 | 2.84 / 2.97 / 2.98 | 2.86 / 2.99 / 3.15 | +3.96e-06 / +6.00e-07 | irregular |
| +2/10 (4,4) | Im | -1.83e+03 / -6.88e+02 / -4.67e+01 / -2.36e+00 | +1.78 / +14.5 / +18.8 | 0.83 / 3.86 / 4.23 | 1.41 / 3.88 / 4.30 | -3.07e+02 / +1.67e+02 | irregular |
| +2/11 (5,5) | Re | -2.64e-05 / -3.54e-06 / -4.40e-07 / -4.89e-08 | +7.37 / +7.92 / +8 | 2.88 / 2.99 / 3.00 | 2.90 / 3.01 / 3.17 | +4.07e-06 / +5.93e-07 | irregular |
| +2/11 (5,5) | Im | -3.35e+01 / -9.77e+00 / -7.44e-01 / -5.23e-02 | +2.63 / +13.1 / +13.2 | 1.39 / 3.71 / 3.73 | 1.78 / 3.72 / 3.83 | -1.87e+00 / +2.26e+00 | irregular |

### MPA1_SR axis 0.88

| m/root (nodes) | Part | Signed errors 101 / 201 / 401 / 801 | Adjacent ratios | Adjacent orders | Reference orders | Richardson errors | Verdict |
|---|---|---|---|---|---|---|---|
| +2/01 (0,0) | Re | -3.46e-04 / +6.84e-05 / -2.54e-05 / -1.75e-06 | -4.42 / -3.96 / +13.5 | 2.14 / 1.99 / 3.76 | 2.34 / 1.43 / 3.86 | +2.06e-04 / -5.67e-05 | irregular |
| +2/01 (0,0) | Im | -1.34e-01 / +1.11e-02 / +1.02e-02 / +7.61e-04 | -176 / +0.0868 / +12.5 | 7.46 / -3.53 / 3.64 | 3.60 / 0.11 / 3.75 | +5.94e-02 / +9.96e-03 | irregular |
| +2/02 (0,1) | Re | -3.17e-04 / -7.60e-05 / -1.80e-05 / +3.68e-07 | +4.16 / +3.16 / -49.8 | 2.06 / 1.66 / 5.64 | 2.06 / 2.08 / 5.61 | +4.40e-06 / +1.36e-06 | irregular |
| +2/02 (0,1) | Im | -1.88e+02 / -4.92e+01 / +1.07e+01 / +7.55e-01 | +2.32 / -6.01 / +13.2 | 1.21 / 2.59 / 3.72 | 1.93 / 2.20 / 3.83 | -2.93e+00 / +3.07e+01 | irregular |
| +2/03 (1,1) | Re | -1.72e-04 / +1.32e-05 / -9.94e-06 / -6.94e-07 | -7.99 / -2.51 / +13.3 | 3.00 / 1.33 / 3.74 | 3.70 / 0.41 / 3.84 | +7.50e-05 / -1.77e-05 | irregular |
| +2/03 (1,1) | Im | -5.68e+00 / -1.32e-01 / +2.12e-01 / +1.41e-02 | +16.1 / -1.74 / +14 | 4.01 / 0.80 / 3.81 | 5.43 / -0.68 / 3.91 | +1.72e+00 / +3.27e-01 | irregular |
| +2/04 (0,2) | Re | -5.81e-04 / +3.88e-06 / -2.86e-05 / -2.04e-06 | -18 / -1.22 / +13 | 4.17 / 0.29 / 3.71 | 7.22 / -2.88 / 3.81 | +1.99e-04 / -3.95e-05 | irregular |
| +2/04 (0,2) | Im | -3.69e+02 / -7.50e+00 / +9.40e+00 / +6.56e-01 | +21.4 / -1.93 / +13.3 | 4.42 / 0.95 / 3.74 | 5.62 / -0.32 / 3.84 | +1.13e+02 / +1.50e+01 | irregular |
| +2/05 (1,1) | Re | -7.21e-04 / -5.49e-05 / -1.34e-05 / -2.00e-06 | +16 / +3.66 / +5.68 | 4.00 / 1.87 / 2.51 | 3.71 / 2.04 / 2.74 | +1.67e-04 / +4.93e-07 | irregular |
| +2/05 (1,1) | Im | -2.58e+01 / -1.79e+00 / +1.54e+00 / -1.97e-02 | +7.2 / -2.14 / -79.4 | 2.85 / 1.10 / 6.31 | 3.85 / 0.22 / 6.29 | +6.21e+00 / +2.65e+00 | irregular |
| +2/06 (2,2) | Re | -4.81e-04 / -6.06e-05 / -1.02e-05 / -3.18e-07 | +8.36 / +5.09 / +31.1 | 3.06 / 2.35 / 4.96 | 2.99 / 2.57 / 5.00 | +7.97e-05 / +6.57e-06 | irregular |
| +2/06 (2,2) | Im | -2.29e+02 / -1.94e+01 / +2.26e+00 / +3.19e-01 | +9.7 / -11.2 / +6.06 | 3.28 / 3.48 / 2.60 | 3.56 / 3.10 / 2.82 | +5.06e+01 / +9.47e+00 | irregular |
| +2/07 (1,4) | Re | -8.64e-04 / -1.06e-04 / -5.85e-06 / -1.18e-06 | +7.61 / +21.4 / +3.95 | 2.93 / 4.42 / 1.98 | 3.03 / 4.17 / 2.31 | +1.47e-04 / +2.74e-05 | irregular |
| +2/07 (1,4) | Im | -2.07e+01 / -1.33e+01 / +2.05e-01 / -1.68e-01 | +0.55 / -36.1 / -2.22 | -0.86 / 5.17 / 1.15 | 0.64 / 6.01 / 0.29 | -1.08e+01 / +4.70e+00 | irregular |
| +2/08 (2,3) | Re | -5.05e-04 / -1.28e-04 / -9.19e-07 / -1.25e-06 | +2.95 / -384 / -0.266 | 1.56 / 8.58 / -1.91 | 1.98 / 7.13 / -0.45 | -2.93e-06 / +4.16e-05 | irregular |
| +2/08 (2,3) | Im | -1.77e+01 / -1.04e+01 / +9.91e-01 / +9.14e-03 | +0.648 / -11.6 / +107 | -0.63 / 3.53 / 6.75 | 0.77 / 3.39 / 6.76 | -7.92e+00 / +4.78e+00 | irregular |
| +2/09 (2,5) | Re | — / -6.51e-05 / -2.06e-06 / -1.02e-06 | — / +60.9 / +1.01 | — / 5.93 / 0.02 | — / 4.98 / 1.01 | — / +1.90e-05 | irregular |
| +2/09 (2,5) | Im | — / -1.04e+01 / -1.13e+00 / -2.03e-01 | — / +9.93 / +4.57 | — / 3.31 / 2.19 | — / 3.19 / 2.48 | — / +1.94e+00 | irregular |
| +2/10 (3,4) | Re | -2.48e-04 / -1.60e-04 / +1.32e-05 / +2.43e-07 | +0.51 / -13.3 / +53.5 | -0.97 / 3.73 / 5.74 | 0.63 / 3.59 / 5.77 | -1.30e-04 / +7.08e-05 | irregular |
| +2/10 (3,4) | Im | +8.20e+02 / -1.88e+02 / -8.37e+00 / -1.07e+00 | -5.61 / +24.7 / +6.82 | 2.49 / 4.62 / 2.77 | 2.12 / 4.49 / 2.97 | -5.25e+02 / +5.16e+01 | irregular |
| -2/01 (0,0) | Re | -6.89e-05 / +1.81e-05 / -6.15e-06 / -4.05e-07 | -3.59 / -4.21 / +14.2 | 1.84 / 2.07 / 3.83 | 1.93 / 1.55 / 3.92 | +4.71e-05 / -1.42e-05 | irregular |
| -2/01 (0,0) | Im | +1.77e-04 / +1.25e-04 / +5.21e-05 / -8.64e-07 | +0.708 / +1.38 / -61.3 | -0.50 / 0.47 / 5.94 | 0.50 / 1.27 / 5.91 | +1.08e-04 / +2.77e-05 | irregular |
| -2/02 (0,1) | Re | -1.24e-04 / -2.88e-05 / -6.95e-06 / +1.39e-07 | +4.34 / +3.09 / -51.1 | 2.12 / 1.63 / 5.68 | 2.10 / 2.05 / 5.65 | +2.83e-06 / +3.44e-07 | irregular |
| -2/02 (0,1) | Im | -5.14e-01 / -2.02e-01 / +3.06e-02 / +2.17e-03 | +1.34 / -8.19 / +13.1 | 0.42 / 3.03 / 3.72 | 1.34 / 2.72 / 3.82 | -9.86e-02 / +1.08e-01 | irregular |
| -2/03 (1,1) | Re | -8.73e-05 / +9.05e-06 / -6.00e-06 / -3.99e-07 | -6.4 / -2.69 / +14 | 2.68 / 1.43 / 3.81 | 3.27 / 0.59 / 3.91 | +4.12e-05 / -1.10e-05 | irregular |
| -2/03 (1,1) | Im | -1.01e+00 / -6.07e-02 / +1.19e-02 / +5.26e-04 | +13.1 / -6.4 / +21.6 | 3.71 / 2.68 / 4.43 | 4.05 / 2.35 / 4.50 | +2.55e-01 / +3.61e-02 | irregular |
| -2/04 (0,2) | Re | -3.61e-04 / +4.85e-06 / -1.85e-05 / -1.18e-06 | -15.7 / -1.35 / +14.7 | 3.97 / 0.43 / 3.88 | 6.22 / -1.93 / 3.97 | +1.27e-04 / -2.63e-05 | irregular |
| -2/04 (0,2) | Im | -1.00e+03 / -1.59e+01 / +2.75e+01 / +1.97e+00 | +22.7 / -1.7 / +12.9 | 4.51 / 0.77 / 3.69 | 5.98 / -0.79 / 3.80 | +3.13e+02 / +4.20e+01 | irregular |
| -2/05 (1,2) | Re | -4.56e-04 / -3.01e-05 / -9.90e-06 / -1.56e-06 | +21.1 / +2.42 / +5.34 | 4.40 / 1.28 / 2.42 | 3.92 / 1.60 / 2.66 | +1.12e-04 / -3.16e-06 | irregular |
| -2/05 (1,2) | Im | -2.14e+01 / -1.17e+00 / +1.12e+00 / -6.28e-02 | +8.8 / -1.94 / -18.9 | 3.14 / 0.95 / 4.24 | 4.19 / 0.06 / 4.16 | +5.56e+00 / +1.89e+00 | irregular |
| -2/06 (2,2) | Re | -3.74e-04 / -4.63e-05 / -7.80e-06 / -2.56e-07 | +8.51 / +5.1 / +29.5 | 3.09 / 2.35 / 4.88 | 3.01 / 2.57 / 4.93 | +6.29e-05 / +5.02e-06 | irregular |
| -2/06 (2,2) | Im | -7.48e+01 / -5.89e+00 / +7.85e-01 / +1.15e-01 | +10.3 / -9.97 / +5.83 | 3.37 / 3.32 / 2.54 | 3.67 / 2.91 / 2.77 | +1.71e+01 / +3.01e+00 | irregular |
| -2/07 (1,4) | Re | -6.72e-04 / -7.62e-05 / -4.73e-06 / -8.13e-07 | +8.34 / +18.3 / +4.82 | 3.06 / 4.19 / 2.27 | 3.14 / 4.01 / 2.54 | +1.23e-04 / +1.91e-05 | irregular |
| -2/07 (1,4) | Im | -2.18e+00 / -1.01e+00 / +8.56e-02 / -7.35e-03 | +1.07 / -11.7 / -12.7 | 0.10 / 3.55 / 3.66 | 1.11 / 3.55 / 3.54 | -6.16e-01 / +4.50e-01 | irregular |
| -2/08 (2,3) | Re | -4.06e-04 / -9.75e-05 / -2.01e-06 / -1.03e-06 | +3.23 / +96.9 / +0.96 | 1.69 / 6.60 / -0.06 | 2.06 / 5.60 / 0.97 | +5.41e-06 / +2.98e-05 | irregular |
| -2/08 (2,3) | Im | -5.57e+00 / -2.17e+00 / +1.57e-01 / -8.96e-04 | +1.46 / -14.7 / -177 | 0.55 / 3.88 / 7.47 | 1.36 / 3.78 / 7.46 | -1.04e+00 / +9.33e-01 | irregular |

### SLy_SRq sphere

| m/root (nodes) | Part | Signed errors 101 / 201 / 401 / 801 | Adjacent ratios | Adjacent orders | Reference orders | Richardson errors | Verdict |
|---|---|---|---|---|---|---|---|
| +2/01 (0,0) | Re | +1.52e-04 / -2.63e-06 / -2.31e-06 / -1.53e-07 | -494 / +0.145 / +14.2 | 8.95 / -2.79 / 3.82 | 5.85 / 0.18 / 3.92 | -5.41e-05 / -2.21e-06 | irregular |
| +2/01 (0,0) | Im | +9.91e-03 / +7.04e-04 / -7.72e-05 / -2.48e-05 | +11.8 / -14.9 / +2.11 | 3.56 / 3.90 / 1.08 | 3.81 / 3.19 / 1.64 | -2.36e-03 / -3.38e-04 | irregular |
| +2/02 (0,0) | Re | +1.08e-04 / -9.99e-06 / -2.46e-06 / -1.11e-07 | -15.7 / +3.2 / +21.1 | 3.97 / 1.68 / 4.40 | 3.44 / 2.02 / 4.47 | -4.94e-05 / +4.59e-08 | irregular |
| +2/02 (0,0) | Im | +4.00e+01 / +1.73e+00 / -9.55e-02 / -4.82e-03 | +21 / -20.1 / +18.8 | 4.39 / 4.33 / 4.23 | 4.53 / 4.18 / 4.31 | -1.10e+01 / -7.04e-01 | irregular |
| +2/03 (1,1) | Re | +5.82e-05 / -2.35e-06 / -7.40e-07 / -1.71e-08 | -37.7 / +2.22 / +42.2 | 5.24 / 1.15 / 5.40 | 4.63 / 1.66 / 5.43 | -2.25e-05 / -2.04e-07 | irregular |
| +2/03 (1,1) | Im | -1.41e+00 / -1.38e-01 / -1.01e-02 / -2.64e-03 | +9.94 / +17.3 / +2.81 | 3.31 / 4.11 / 1.49 | 3.35 / 3.78 / 1.93 | +2.86e-01 / +3.26e-02 | irregular |
| +2/04 (1,1) | Re | +7.52e-05 / -2.18e-06 / -1.30e-06 / -5.55e-08 | -87.9 / +0.705 / +22.5 | 6.46 / -0.50 / 4.49 | 5.11 / 0.74 / 4.55 | -2.80e-05 / -1.01e-06 | irregular |
| +2/04 (1,1) | Im | +3.14e+01 / +2.03e+00 / -9.99e-02 / -4.11e-03 | +13.8 / -22.2 / +23.3 | 3.79 / 4.47 / 4.54 | 3.95 / 4.34 / 4.60 | -7.76e+00 / -8.08e-01 | irregular |
| +2/05 (2,2) | Re | +8.95e-05 / +9.53e-07 / -1.16e-06 / -6.09e-08 | +41.9 / -1.93 / +18 | 5.39 / 0.94 / 4.17 | 6.55 / -0.28 / 4.25 | -2.85e-05 / -1.86e-06 | irregular |
| +2/05 (2,2) | Im | +3.17e+00 / +2.26e-01 / +1.07e-01 / +1.16e-02 | +24.7 / +1.24 / +8.26 | 4.63 / 0.31 / 3.05 | 3.81 / 1.07 / 3.21 | -7.54e-01 / +6.78e-02 | irregular |
| +2/06 (2,2) | Re | +6.68e-05 / -4.40e-07 / -1.62e-06 / -7.64e-08 | +57.1 / -0.764 / +20.2 | 5.83 / -0.39 / 4.33 | 7.25 / -1.88 / 4.40 | -2.29e-05 / -2.01e-06 | irregular |
| +2/06 (2,2) | Im | +4.96e+01 / +5.71e+00 / -4.10e-02 / -1.26e-02 | +7.64 / -202 / +2.26 | 2.93 / 7.66 / 1.18 | 3.12 / 7.12 / 1.71 | -8.93e+00 / -1.96e+00 | irregular |
| +2/07 (3,3) | Re | +8.87e-05 / +3.38e-06 / -1.37e-06 / -7.48e-08 | +18 / -3.66 / +17.3 | 4.17 / 1.87 / 4.11 | 4.72 / 1.30 / 4.20 | -2.51e-05 / -2.95e-06 | irregular |
| +2/07 (3,3) | Im | +1.19e+01 / +1.34e+00 / +9.00e-02 / +7.34e-03 | +8.45 / +15.1 / +11.3 | 3.08 / 3.92 / 3.49 | 3.15 / 3.90 / 3.62 | -2.18e+00 / -3.27e-01 | irregular |

## Root recovery at 201

| Background | m | 401 survey | 201 survey | Same class | Incomplete 401 / 201 | Max 201 survey–polish complex gap |
|---|---:|---:|---:|---:|---:|---:|
| N1 sphere | +2 | 11 | 11 | 11 | 0 / 0 | 9.42e-14 |
| MPA1_SR axis 0.88 | +2 | 10 | 10 | 10 | 0 / 0 | 1.33e-12 |
| MPA1_SR axis 0.88 | −2 | 8 | 8 | 8 | 0 / 0 | 4.74e-14 |
| SLy_SRq sphere | +2 | 7 | 7 | 7 | 0 / 0 | 9.78e-14 |

The 1% candidate match is unique for all 36 roots. The upper band edge is 11.5 throughout. MPA1_SR $m=-2$ uses the production inertial-pole clearance for its lower edge, 1.954905 at 401 and 1.954882 at 201. Its lowest matched Re lies above 1.96410 on both. All 36 seeds also matched at 801 and 1601, so the 801 class stop was never triggered. [Survey and band check](il_pert_ladder_evidence/record-check.log) · [Matched survey roots](il_pert_ladder_evidence/survey_matches.tsv)

## Where convergence changes

- **N1.** The (0,0) f-mode Im is clean, with fine ratios +3.47 and +3.14. Its Re ratios +2.57 and +2.78 miss the criterion. Re of roots 03–11 has stable fine ratios 7.81–8.09, consistent with third order. Im of 02 and 04 is nearer fourth order, with fine ratios 15.1–16.7. From 201 through 1601 the surface stays near the same native node and the tail join stays in that cell. The one-sided quadrature count rises from 30 to 84 on each ray over those levels. The fine ratios depart from two without a cut-cell crossing. [N1 roots](il_pert_ladder.tsv) · [Surface indices by ray](il_pert_ladder_evidence/surfaces.tsv)
- **MPA1_SR.** Neither component of any class passes. The (0,0) f-mode Re reverses its grid-to-grid correction on both signs of $m$, with fine ratios −3.96, +13.5 for $m=+2$ and −4.21, +14.2 for $m=-2$. Root 04 Im reverses on both signs while keeping its node counts. The ray nearest the equator ($\mu=0.095$) changes cut fraction 0.931→0.862→0.724→0.449 and tail span 1→2→5→10 cells over 201→1601. Its one-sided quadrature count rises 33→46→64→88. The 101 grid changes $m=+2$ root 09 from (2,5) to (2,4), so its 101 point and coarse Richardson estimate are excluded. [MPA1 roots](il_pert_ladder.tsv) · [Surface indices by ray](il_pert_ladder_evidence/surfaces.tsv)
- **SLy_SRq.** All channels fail the second-order test. The f-mode Im correction flips between 201→401 and 401→801, giving fine ratios −14.9 and +2.11. The other (0,0) root has Im ratios −20.1 and +18.8, a sign reversal concealed by magnitudes near fourth order. The tail join sits one native cell inside the cut at every level and the cut fraction is below $8\times10^{-7}$ on all rays. The one-sided count rises from 22 to 84. Earlier f-mode Im reference errors also reversed with a 3201 donor. [SLy_SRq roots](il_pert_ladder.tsv) · [Surface indices by ray](il_pert_ladder_evidence/surfaces.tsv) · [Prior donor check](il_surface_package_d1.md#L162-L165)

These measurements locate changes in cut geometry, one-sided quadrature and class counts as $n_p$ varies. The ladder varies those features together with the bulk radial error, so their individual contributions remain unresolved. The largest reduced residual among matched roots was $1.31\times10^{-14}$. The smallest nonzero adjacent difference was 341 times the larger reported last-step scale of its endpoints. This compares against solver stopping corrections. Weakly damped roots still have large fractional Im errors. For N1 root 08, Im of the reference is $2.95\times10^{-11}$ and the 401 absolute Im error is $3.35\times10^{-8}$. [Surface support code](../../src/perturbation/perturbation_grid_mod.f90#L211-L237) · [One-sided projection](../../src/qnm/potential/potential_qnm_mod.f90#L822-L844) · [Cross-checks](il_pert_ladder_evidence/interpretation.log)

## Richardson check

For N1 f-mode Im, the signed plain 401 error is $+2.015\times10^{-4}$. Factor 4 gives $+1.514\times10^{-4}$ for (101,201) and $+2.491\times10^{-5}$ for (201,401). The wrong factor 2 gives $-1.008\times10^{-3}$ and $-3.282\times10^{-4}$, respectively, 6.66× and 13.2× larger in magnitude. The disposable reducer also checks both factors on an exact second-order sequence. [Full-precision data](il_pert_ladder.tsv) · [Reducer checks](il_pert_ladder_evidence/reducer-checks.log)

## Wall time and accuracy

$P$ is setup plus seeded polish and $S$ is the full survey including its setup. These perturbation timers exclude the equilibrium and the test-only rotating reflection check. Whole-process wall, CPU, and separate setup times are in the job ledger. $S_{201}+P_{101}$ is a timing estimate for starting from a 201 survey. The measured polish jobs use the 401 seeds as specified, and the 201 survey is timed independently. $S_{201}+P_{201}+P_{101}$ prices the extra repolish if needed. [Job ledger](il_pert_ladder_evidence/jobs.tsv)

| Background | P101 (s) | P201 (s) | P401 (s) | P801 (s) | P1601 (s) | S201 (s) | S401 (s) |
|---|---:|---:|---:|---:|---:|---:|---:|
| N1 | 12.78 | 24.27 | 33.82 | 85.61 | 176.60 | 13.58 | 25.95 |
| MPA1_SR | 20.61 | 41.36 | 54.00 | 161.05 | 341.68 | 23.83 | 47.76 |
| SLy_SRq | 8.87 | 15.81 | 22.79 | 60.84 | 130.32 | 11.17 | 21.06 |

| Background | (P101+P201)/P401 | (P201+P401)/P401 | (S201+P101)/S401 | (S201+P101+P201)/S401 | S201/S401 |
|---|---:|---:|---:|---:|---:|
| N1 | 1.095 | 1.718 | 1.016 | 1.951 | 0.523 |
| MPA1_SR | 1.148 | 1.766 | 0.930 | 1.796 | 0.499 |
| SLy_SRq | 1.083 | 1.694 | 0.952 | 1.702 | 0.531 |

Counts below require strictly smaller absolute error than plain 401. The Im denominator is common to all levels within a root. “Both” requires simultaneous improvement for the same root.

| Background | R2(101,201) Re | Im | Both | R2(201,401) Re | Im | Both |
|---|---:|---:|---:|---:|---:|---:|
| N1 | 0/11 | 1/11 | 0/11 | 1/11 | 2/11 | 1/11 |
| MPA1_SR | 2/17 | 1/17 | 1/17 | 6/18 | 2/18 | 0/18 |
| SLy_SRq | 0/7 | 0/7 | 0/7 | 4/7 | 1/7 | 0/7 |

## What would decide the next step

- **Richardson default.** Both components would need to beat plain 401 at lower total cost across the intended root set. The measured coarse pair did so in accuracy for one root and exceeded the 401 seeded-polish cost on all three backgrounds.
- **Refinement default.** Use of 201 would depend on meeting the existing component accuracy requirements at the lower survey cost. The surveys recovered all classes in about half the 401 perturbation time, while MPA1_SR $m=+2$ f-mode Im had 1.11% error at 201 and 1.02% at 401, and SLy_SRq f-mode Im had 0.0704% at 201 and 0.00772% at 401.
- **Higher-order stencil study.** Attribution would start with the Re reversals of the rotating MPA1_SR f-mode and the Im reversal of the SLy_SRq f-mode. The MPA1_SR cut fraction and tail span move together, while SLy_SRq stays near a native node. Discriminating those surface effects from the one-sided and bulk terms would determine the scope of a stencil study.

## Peak memory and reproducibility

| Job class | Estimate (GiB) | Largest measured peak (GiB) |
|---|---:|---:|
| Release configure / build / scratch link | 0.30 / 1.20 / 0.50 | 0.063 / 0.655 / 0.183 |
| Own-201 gate | 0.85 | 0.455 |
| 201 / 401 survey | 1.10 / 1.60 | 0.815 / 1.457 |
| 101 / 201 / 401 polish | 0.80 / 1.10 / 1.60 | 0.453 / 0.828 / 1.609 |
| 801 / 1601 polish | 3.20 / 6.40 | 2.992 / 5.733 |

The 1601 estimate scales the 401 estimate by four. Peak RSS was measured for every completed job and the missing-EOS attempt. The first configure attempt stopped before its first sample because the sandbox blocks process inspection through `/bin/ps`. The completed jobs recorded zero process swaps and zero new system swapouts. The sandbox blocked the system-wide swap-allocation query. The shared lock covered each build and run. The panel kept `sacra_export = .false.`. [All job peaks, CPU and wall times](il_pert_ladder_evidence/jobs.tsv) · [Commands and telemetry details](il_pert_ladder_evidence/method.log)

Production and tracked test sources were used unchanged. The scratch driver adds only `ladder_background` and `ladder_polish`. The reuse search for `survey_potential|root_at|node_counts|write_restart_file|last_fluid` found the production restart writer, the existing test setup and root helper, and the production node counter. The copied driver calls those bodies directly and adds measurement output. [Scratch driver patch](il_pert_ladder_evidence/driver.patch) · [Production restart writer](../../src/theory/spin_integration_mod.f90#L704) · [Existing test setup and root helper](../../tests/qnm/test_potential_qnm.f90#L197) · [Root helper entry](../../tests/qnm/test_potential_qnm.f90#L421)
