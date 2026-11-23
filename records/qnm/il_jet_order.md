# Higher-order IL pencil jets

2026-11-23 · `72a90208d809dcd711bb9a3a84f8b839341494df` · N1 sphere and MPA1 axis 0.88, $m=+2$, SDIV 401, MDIV 41, eight angular nodes, trial orders (8,1).

**F4 passes. Survey funding is deferred.** Order four recovers both freshly evaluated roots from 0.001 away with relative root errors below $2.6\times10^{-14}$. Even order six exceeds the $10^{-9}$ pencil bar before a distance of 0.3 in every tested direction. The projected Taylor sample counts exceed the landing counts. A higher-multiplicity global Hermite fit remains untested.

## Coefficient recurrence

Write $F_k=[z^k]F(\lambda_0+z)$ with $z=i(\omega-\omega_0)$. One LU of $A_0$ gives $U_0=A_0^{-1}b_0$ and

$$
A_0 U_k=b_k-\sum_{j=1}^{k} A_j U_{k-j}.
$$

For the vacuum node block $V_0+\lambda V_1+\lambda^2 V_2$, the positive-order coefficients are $V_1+2\lambda_0V_2$ and $V_2$. Centre rows add the affine slope from `outgoing_phase`, and the outer sixth-difference rows have zero derivative. The node residues use $s=-iu^t(\lambda+im\Omega)$ and $f_{p,k}=f_{p,0}(-s'f_{p,0})^k$, where $f_{p,0}=(s_0-p)^{-1}$. Apply the coefficients to the stored matter blocks and unphased right-hand sides. Add the density source at order zero and convolve the source with $(\chi^{-1})_k=\chi_0^{-1}\phi^k/k!$. [Vacuum and boundaries](../../src/qnm/qnm_tensor_grid_mod.f90#L448) · [Admission](../../src/qnm/potential/potential_qnm_mod.f90#L928) · [Grid coefficients](../../src/qnm/potential/potential_qnm_mod.f90#L1752)

Surface product points use the same residue recurrence. The source carries $1/\chi(x)$ at the target node. The matter moments carry $\chi(y)/\chi(x)$, with exponential rate $\phi(x)-\phi(y)$, at both product and nodal subtraction points. The zeroth and first moments populate jets 1–5. The weak projection uses $S_k=D_k+\sum_{a+b+c=k}\chi_a C_b U_c$ with $\chi_k=\chi_0(-\phi)^k/k!$, the original one-sided interpolation and the original quadrature. [Surface rows](../../src/qnm/potential/potential_qnm_mod.f90#L2005) · [Outgoing phase](../../src/qnm/qnm_tensor_grid_mod.f90#L136) · [Weak projection](../../src/qnm/potential/potential_qnm_mod.f90#L1887)

## Known answer and F4

The known-answer check compares each coefficient with production $S$, $S'$ and $S''/2$ at the logged seed plus 0.001. F4 polishes the first logged +2 root on each background by production Newton, evaluates the fresh pencil there, and solves the order-four Taylor pencil with the production small-pencil QZ and Muller routines. The predictor is the polished root plus a real 0.001. The pencil error is $\max_{ij}|S^{\mathrm{Taylor}}_{ij}-S^{\mathrm{fresh}}_{ij}|/\max_{ij}|S^{\mathrm{fresh}}_{ij}|$. Both it and the relative complex root error must be at most $10^{-10}$. [Landing roots and surveys](il_setup_guards_evidence/landing-surveys.log) · [F4 registration](qnm_algorithm_research.md#L376)

| Background | Order 0 gap | Order 1 gap | Order 2 gap | F4 order 2 pencil | F4 order 4 pencil | F4 root gap |
|---|---:|---:|---:|---:|---:|---:|
| N1 sphere | 2.77e-17 | 1.80e-16 | 1.51e-16 | 2.20e-10 | 3.76e-15 | 1.18e-14 |
| MPA1 0.88 +2 | 2.45e-17 | 1.26e-16 | 1.49e-16 | 6.00e-10 | 1.47e-15 | 2.57e-14 |

Both order 0–2 checks passed the $5\times10^{-13}$ bar before F4. Standalone order zero reproduced the same gaps. Orders −1 and 7, NaN, Inf, zero frequency and MPA1's real corotation point were refused before LU. Both F4 predictors used one LU. The fresh pencil's normwise null residual was $1.11\times10^{-16}$ on N1 and $9.28\times10^{-17}$ on MPA1. [N1 parity](il_jet_order_evidence/parity-n1.log#L15) · [MPA1 parity](il_jet_order_evidence/parity-mpa1.log#L212) · [N1 F4](il_jet_order_evidence/f4-n1.log#L15) · [MPA1 F4](il_jet_order_evidence/f4-mpa1.log#L212)

The polished references are $1.661526191149401+8.192954215031918\times10^{-4}i$ and $0.5271692979515795+4.420376176184190\times10^{-6}i$. MPA1's staged equilibrium has $M_b=2.000000868359883\,M_\odot$, matching the Taylor-2 landing equilibrium. The setup-guard seed came from the nearby $M_b=2.000000351140659\,M_\odot$ equilibrium and moved $5.87\times10^{-8}$ in real frequency on polishing. [Taylor-2 equilibrium](il_taylor_cert_evidence/landing-surveys.log#L582) · [Setup-guard equilibrium and seed](il_setup_guards_evidence/landing-surveys.log#L707)

| Background | Nearest grid pole (distance) | Nearest quadrature pole (distance) | Nearest surface-product pole (distance) | Taylor-2 guard distance |
|---|---:|---:|---:|---:|
| N1 sphere | 0 (1.661526393146) | 0 (1.661526393146) | 0 (1.661526393146) | 1.661526393146 |
| MPA1 0.88 +2 | −0.230056531386 (0.757225829351) | −0.227974346890 (0.755143644854) | −0.228037100321 (0.755206398285) | 0.755143644854 |

The production guard scans quadrature residues in the direct fluid map. Its distance equalled the minimum over active grid, all quadrature and surface residues at both roots and both predictors. Frequencies and distances are in code angular units. Metric resonances of the eliminated solve can also constrain the radius of the full pencil. [Production scan](../../src/qnm/potential/potential_qnm_mod.f90#L535) · [N1 pole scan](il_jet_order_evidence/f4-n1.log#L17) · [MPA1 pole scan](il_jet_order_evidence/f4-mpa1.log#L214) · [Metric response poles](il_algorithm_research.md#L121)

## Accuracy map

The real anchors are the low edge (0.3), middle (5.9), and high edge (11.5) of both landing bands. Offsets point into the band at the edges and both ways at the middle. Each anchor supplies one order-six jet from one LU. Each of the 40 targets supplies a fresh production pencil from one LU. The map applies the survey's numerical $10^{-9}$ bar to the raw relative max-entry error defined above. [N1 full-precision map](il_jet_order_evidence/map-n1.log#L15) · [MPA1 full-precision map](il_jet_order_evidence/map-mpa1.log#L212) · [Survey tolerances](../../src/qnm/qnm_mode_mod.f90#L40)

| Background | Anchor | Signed offset | K=2 | K=3 | K=4 | K=5 | K=6 |
|---|---:|---:|---:|---:|---:|---:|---:|
| N1 sphere | 0.3 | +0.001 | 3.70e-8 | 1.23e-10 | 4.11e-13 | 2.06e-15 | 1.83e-15 |
| N1 sphere | 0.3 | +0.01 | 3.71e-5 | 1.24e-6 | 4.12e-8 | 1.37e-9 | 4.57e-11 |
| N1 sphere | 0.3 | +0.1 | 3.71e-2 | 1.24e-2 | 4.12e-3 | 1.37e-3 | 4.58e-4 |
| N1 sphere | 0.3 | +0.3 | 1.00e+0 | 1.00e+0 | 1.00e+0 | 1.00e+0 | 1.00e+0 |
| N1 sphere | 0.3 | +1 | 3.73e+1 | 1.24e+2 | 4.14e+2 | 1.38e+3 | 4.60e+3 |
| N1 sphere | 5.9 | -0.001 | 5.59e-12 | 5.46e-15 | 4.46e-15 | 4.46e-15 | 4.46e-15 |
| N1 sphere | 5.9 | -0.01 | 5.58e-9 | 9.46e-12 | 2.80e-14 | 2.67e-15 | 2.67e-15 |
| N1 sphere | 5.9 | -0.1 | 5.56e-6 | 9.42e-8 | 2.71e-9 | 1.76e-10 | 1.14e-11 |
| N1 sphere | 5.9 | -0.3 | 1.49e-4 | 7.56e-6 | 6.22e-7 | 1.21e-7 | 2.32e-8 |
| N1 sphere | 5.9 | -1 | 5.34e-3 | 9.05e-4 | 1.88e-4 | 1.23e-4 | 7.79e-5 |
| N1 sphere | 5.9 | +0.001 | 5.58e-12 | 2.56e-15 | 2.01e-15 | 2.01e-15 | 2.01e-15 |
| N1 sphere | 5.9 | +0.01 | 5.59e-9 | 9.47e-12 | 3.20e-14 | 6.06e-15 | 5.93e-15 |
| N1 sphere | 5.9 | +0.1 | 5.61e-6 | 9.51e-8 | 2.82e-9 | 1.84e-10 | 1.19e-11 |
| N1 sphere | 5.9 | +0.3 | 1.53e-4 | 7.78e-6 | 7.01e-7 | 1.37e-7 | 2.69e-8 |
| N1 sphere | 5.9 | +1 | 5.90e-3 | 1.00e-3 | 2.84e-4 | 1.84e-4 | 1.19e-4 |
| N1 sphere | 11.5 | -0.001 | 4.15e-12 | 3.03e-13 | 3.03e-13 | 3.03e-13 | 3.03e-13 |
| N1 sphere | 11.5 | -0.01 | 4.17e-9 | 1.34e-11 | 9.61e-14 | 7.09e-14 | 7.11e-14 |
| N1 sphere | 11.5 | -0.1 | 4.05e-6 | 1.29e-7 | 4.16e-9 | 1.52e-10 | 6.99e-12 |
| N1 sphere | 11.5 | -0.3 | 1.02e-4 | 9.84e-6 | 9.50e-7 | 1.03e-7 | 1.37e-8 |
| N1 sphere | 11.5 | -1 | 2.90e-3 | 9.55e-4 | 3.08e-4 | 1.06e-4 | 4.29e-5 |
| MPA1 0.88 +2 | 0.3 | +0.001 | 1.35e-9 | 1.75e-12 | 4.18e-15 | 6.10e-15 | 6.10e-15 |
| MPA1 0.88 +2 | 0.3 | +0.01 | 1.35e-6 | 1.74e-8 | 2.33e-10 | 3.19e-12 | 4.51e-14 |
| MPA1 0.88 +2 | 0.3 | +0.1 | 1.32e-3 | 1.70e-4 | 2.26e-5 | 3.09e-6 | 4.29e-7 |
| MPA1 0.88 +2 | 0.3 | +0.3 | 3.40e-2 | 1.31e-2 | 5.21e-3 | 2.13e-3 | 8.84e-4 |
| MPA1 0.88 +2 | 0.3 | +1 | 1.16e+0 | 1.46e+0 | 1.93e+0 | 2.61e+0 | 3.60e+0 |
| MPA1 0.88 +2 | 5.9 | -0.001 | 3.55e-12 | 9.41e-14 | 9.42e-14 | 9.42e-14 | 9.42e-14 |
| MPA1 0.88 +2 | 5.9 | -0.01 | 3.55e-9 | 2.25e-11 | 1.11e-13 | 2.59e-14 | 2.60e-14 |
| MPA1 0.88 +2 | 5.9 | -0.1 | 3.53e-6 | 2.22e-7 | 1.16e-8 | 5.45e-10 | 3.30e-11 |
| MPA1 0.88 +2 | 5.9 | -0.3 | 9.46e-5 | 1.75e-5 | 2.69e-6 | 3.66e-7 | 6.51e-8 |
| MPA1 0.88 +2 | 5.9 | -1 | 3.41e-3 | 1.94e-3 | 1.05e-3 | 3.78e-4 | 1.98e-4 |
| MPA1 0.88 +2 | 5.9 | +0.001 | 3.55e-12 | 2.06e-14 | 2.06e-14 | 2.06e-14 | 2.06e-14 |
| MPA1 0.88 +2 | 5.9 | +0.01 | 3.55e-9 | 2.25e-11 | 1.42e-13 | 2.61e-14 | 2.62e-14 |
| MPA1 0.88 +2 | 5.9 | +0.1 | 3.56e-6 | 2.27e-7 | 1.21e-8 | 5.82e-10 | 3.57e-11 |
| MPA1 0.88 +2 | 5.9 | +0.3 | 9.71e-5 | 1.88e-5 | 3.06e-6 | 4.45e-7 | 8.17e-8 |
| MPA1 0.88 +2 | 5.9 | +1 | 3.72e-3 | 2.32e-3 | 1.36e-3 | 6.41e-4 | 3.85e-4 |
| MPA1 0.88 +2 | 11.5 | -0.001 | 1.33e-11 | 9.91e-13 | 9.91e-13 | 9.91e-13 | 9.91e-13 |
| MPA1 0.88 +2 | 11.5 | -0.01 | 1.34e-8 | 3.89e-11 | 1.00e-12 | 1.00e-12 | 1.00e-12 |
| MPA1 0.88 +2 | 11.5 | -0.1 | 1.33e-5 | 3.87e-7 | 1.26e-8 | 7.85e-10 | 4.28e-11 |
| MPA1 0.88 +2 | 11.5 | -0.3 | 3.54e-4 | 3.15e-5 | 2.90e-6 | 5.64e-7 | 8.76e-8 |
| MPA1 0.88 +2 | 11.5 | -1 | 1.10e-2 | 3.39e-3 | 8.47e-4 | 6.48e-4 | 3.17e-4 |


The following $10^{-9}$ crossing distances interpolate linearly in $\log|\Delta\omega|$ and $\log(\mathrm{error})$ between the first adjacent pass and fail. The two marked values extrapolate from 0.001 and 0.01. Their measured upper bound is 0.001. The other crossings lie between tested offsets. The closure-pole column gives the closest active residue in any of the three node classes.

| Background | Anchor / direction | Closure pole distance | K=2 | K=3 | K=4 | K=5 | K=6 |
|---|---:|---:|---:|---:|---:|---:|---:|
| N1 sphere | 0.3 / + | 0.300000 | 0.0003 (extrap.) | 0.001687 | 0.004755 | 0.009471 | 0.01554 |
| N1 sphere | 5.9 / − | 5.900000 | 0.005637 | 0.03208 | 0.08189 | 0.1339 | 0.1906 |
| N1 sphere | 5.9 / + | 5.900000 | 0.005636 | 0.03204 | 0.08109 | 0.1325 | 0.1878 |
| N1 sphere | 11.5 / − | 11.500000 | 0.006213 | 0.02952 | 0.07352 | 0.1374 | 0.2052 |
| MPA1 0.88 +2 | 0.3 / + | 0.527974 | 0.0009041 (extrap.) | 0.004892 | 0.01339 | 0.02612 | 0.04196 |
| MPA1 0.88 +2 | 5.9 / − | 6.127974 | 0.006558 | 0.02586 | 0.0614 | 0.1108 | 0.1639 |
| MPA1 0.88 +2 | 5.9 / + | 6.127974 | 0.006556 | 0.02579 | 0.0603 | 0.1094 | 0.1605 |
| MPA1 0.88 +2 | 11.5 / − | 11.727974 | 0.004212 | 0.02252 | 0.05389 | 0.1041 | 0.1575 |


## Sample and cost projection [P]

The landing sample counts are 9 for N1 and 17 for MPA1 +2 within 20 and 27 factorizations respectively. On [0.3, 11.5], their Chebyshev–Lobatto sample spacings are 0.426/1.400/2.143 (min/mean/max) and 0.108/0.700/1.093. [N1 landing](il_setup_guards_evidence/landing-surveys.log#L757) · [MPA1 landing](il_setup_guards_evidence/landing-surveys.log#L708) · [Sampling nodes](../../src/qnm/qnm_mode_mod.f90#L1349)

For a local Taylor cover, a symmetric validity distance $r$ gives spacing $2r$. Take the smaller measured direction at the middle, interpolate $r(\omega)$ linearly among the three anchors, and estimate $1+\lceil\int_{0.3}^{11.5}d\omega/(2r(\omega))\rceil$ samples with both endpoints. The optimistic projection uses the largest of the three radii everywhere. The cost model uses the brief's 1.0 s for the factored value evaluation with its base solve and 0.09 s for each additional derivative solve set. The incumbent order-two sample stage costs 10.62 s for N1 and 20.06 s for MPA1 by that model. Assembly changes, higher-order RHS overhead, fit costs and certification are outside this cost model.

| K | Cost/sample (s) | N1 local / optimistic samples | N1 local cost (s) | N1 largest faster count | MPA1 local / optimistic samples | MPA1 local cost (s) | MPA1 largest faster count |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 1.18 | 2014 / 903 | 2376.52 | — | 1511 / 856 | 1782.98 | — |
| 3 | 1.27 | 364 / 176 | 462.28 | 8 | 340 / 219 | 431.80 | 15 |
| 4 | 1.36 | 142 / 71 | 193.12 | 7 | 140 / 94 | 190.40 | 14 |
| 5 | 1.45 | 82 / 42 | 118.90 | 7 | 76 / 53 | 110.20 | 13 |
| 6 | 1.54 | 56 / 29 | 86.24 | 6 | 51 / 36 | 78.54 | 13 |


The largest tested order-six distances below the bar were 0.1 at middle and high anchors and 0.01 at low anchors. Even giving every anchor a radius of 0.3 would require 20 endpoint-inclusive samples. The two order-two extrapolations have no bearing on that comparison. A global Hermite fit can draw on jets beyond their local Taylor range, as the current order-two surveys already do. The local measurements give no sample-count case for funding higher multiplicity. Reopen on independent evidence of a global fit that meets the current held-out and root-completeness checks at or below the faster sample counts above. In MPA1, 13 order-six samples would save only 0.04 s before higher-order overhead at the stated costs.

## Production lines for an in-place implementation

`il_jet_mod.f90` is scratch evidence. An implementation would generalize the existing `evaluate_potential_form` body in place and expose the public orders 0–2 interfaces as views of that body. Source line numbers are at `72a9020`.

| Existing production lines | In-place change |
|---|---|
| `potential_qnm_mod.f90:857–882,909–926,960–976` | Accept a requested pencil order and return a factorial-normalized jet. Preserve the first and second derivative outputs via conversion. |
| `potential_qnm_mod.f90:1714–1749,1756–1803` | Replace fixed derivative storage and grid pole/source formulas with order-indexed coefficients. |
| `potential_qnm_mod.f90:1816–1822,1827–1885,1966–2003` | Reuse the factor and row scaling at each order. Apply the recurrence to the interior rows and the affine centre contribution. |
| `potential_qnm_mod.f90:1887–1959` | Generalize the weak map, interpolated metric jets, phase product and projection to the requested order. |
| `potential_qnm_mod.f90:2008–2145` | Generalize surface pole, source, ratio and moment coefficients in the existing helpers. |
| `potential_qnm_mod.f90:508–524,550–580`; `displacement_qnm_mod.f90:1362–1375`; `qnm_mode_mod.f90:41,123–132,153–155,726–732,772–795,822–842,1484–1568,1930–1932` | Carry the requested IL training order and full/Cowling jets through the shared callback, cache and normalized-frequency training arrays. Accept the extended interface in displacement with its existing order-two request. |
| `qnm_mode_mod.f90:1264–1267,2123–2129` | Select the first three planes where Taylor-2 certification or truncation reads a cached jet. |
| `qnm_mode_mod.f90:2247–2270,2332–2398,2493–2502,2594–2646` | Generalize repeated-pole evaluation, spectral numerator, multiplicity limit and Loewner rows within the existing Hermite bodies. |

Reuse searches ran `rg -n 'subtract_metric_derivative|surface_rows_form|solve_block_system|polynomial_matrix_value|pole_distance' src` and `rg -n 'subroutine (newton_qnm_root|muller_qnm_root|equilibrium|fix_baryon_mass)|factorial' src records/qnm/il_math_study_evidence/il_study.f90`. The scratch procedures `evaluate_il_jet`, `subtract_metric_derivative`, `surface_rows_form`, `phase_ratio` and `add_phased` adapt the corresponding bodies at `potential_qnm_mod.f90:1714,1966,2008,2121,2136`. `pole_series` and `phase_series` extend the fixed formulas at `:1773–1802,2034–2038,2129–2132`. `nearest_il_pole` and its reduction `consider` extend the scan at `:535–548` to the three residue classes. The driver adds `max_gap`, `check_production_jet`, `reject_before_lu`, `falsifier`, `production_mu`, `model_mu`, `accuracy_map` and `report_poles`. The earlier [IL study driver](il_math_study_evidence/il_study.f90#L106) measures Taylor orders 1–2 with a Frobenius norm. This driver calls the library Horner, QZ, Newton and Muller routines and includes the earlier equilibrium helpers directly.

## Reproduction and resources

The seeded `tests/CI/para_panel.f90` has `sacra_export = .false.` and the run checks it. The build copies the two EOS inputs from the main tree, MD5 `672a8a1fbbd060f0ac746c7d63fa1c2d` (N1) and `3f4045ae10275f3d3e6e3c17954d6672` (MPA1). GNU Fortran 15.2.0, Release, Ninja `-j 2`, one runtime thread. The shared lock is acquired for each build and each background run independently.

```zsh
set -e
repo=$PWD
stage=$(mktemp -d /tmp/grass-il-jets.XXXXXXXX)
evidence=$repo/records/qnm/il_jet_order_evidence
lock=$repo/records/qnm/il_block_lu_impl_evidence/locked.zsh
zsh "$lock" il-jet-production-build 2.0 "$evidence/build-production.log" \
  zsh "$evidence/build.zsh" "$repo" "$stage" production
zsh "$lock" il-jet-scratch-build 1.0 "$evidence/build-scratch.log" \
  zsh "$evidence/build.zsh" "$repo" "$stage" scratch
zsh "$evidence/run.zsh" "$repo" "$stage" parity
zsh "$evidence/run.zsh" "$repo" "$stage" f4
zsh "$evidence/run.zsh" "$repo" "$stage" map
```

| Job | Wall (s) | Peak RSS (MiB) |
|---|---:|---:|
| Production compile, measured | 37.86 | 511.2 |
| Production archive recheck | 0.02 | 10.4 |
| Scratch compile and link | 10.00 | 232.9 |
| N1 parity / F4 / map | 6.02 / 6.28 / 23.86 | 724.4 / 846.9 / 971.8 |
| MPA1 parity / F4 / map | 7.77 / 8.96 / 27.94 | 727.1 / 855.9 / 980.9 |

macOS blocked the RSS counter on the first sandboxed production compile. The measured rebuild linked all 126 steps before a concurrent edit of the build wrapper caused its trailing shell command to exit 127. The separate archive recheck exited 0 with `ninja: no work to do.`, then the scratch linked successfully. Available swap was checked before the measured jobs and host swap-in/out counters stayed at 44102/233160 through the solver jobs. The sampled production-build process-tree peak was 542.1 MiB. [Build log](il_jet_order_evidence/build-production.log) · [Build time](il_jet_order_evidence/build-production.log.time) · [Archive recheck](il_jet_order_evidence/build-production-check.log) · [Scratch build time](il_jet_order_evidence/build-scratch.log.time)
