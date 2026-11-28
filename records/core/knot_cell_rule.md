# Fixed EOS-knot cell quadrature

2026-11-27 · rule `cb8df46` (was `0bcfd5c` on `eda7247`) · landing on dev `98c8e8d`: `32e5471` move, `ddcbab5` removals, `3aa5529` optimisations.

## Rule
The GREEN_CELL callers (cell targets with route 5, mass integrals, the Green point evaluator, the surface product
quadrature) share fixed-knot EOS moments, degree-seven geometry on four radial subdivisions, cached row polynomials for end
clips and precomputed radial weights, all in `src/core/eos_product_quadrature_mod.f90`. A degree-11 row polynomial
interpolates the 12 EOS samples of each row; its degree-six weighted moments are exact under both the 12-point row rule and
the nine-point clip rule. Closed-cell cubic derivative roots, including endpoint and double roots, select the all-knot radial
fallback (`eos_product_quadrature_mod.f90:446-451`); the analytic tail is unchanged. Route 5 takes the same matter weights.

## Landing
- Module: `eos_product_rule`, `prepare_eos_product_rule`, `eos_cell_products`, `surface_power_moments` and their helpers
  leave `toolkit_mod` (generic `lagrange_monomials`, `cubic_turning_points`, `cell_cubic_maximum`, `expm1_safe` stay);
  `para_mod`/`eos_mod` imports in the header. Re-entered procedures (`eos_cell_products` and its internal procedures, the knot
  residual, `brent_core`) are `recursive`. The Makefile lists the module after `eos_mod`.
- Removed: the two table-signature blocks (`spin_integration_mod`, `cell_green_mod`), now one early return in
  `prepare_eos_product_rule` (`:128`) for a rule already built for the loaded table and kinds; the `serial /= 0` guards of the
  identical-input cache (every prepared rule has a serial); the `ctx_*` module state of the knot residual (host association);
  the duplicated join constants (`eos_product_values`); the second sampled-moment body (rows beyond the table and table rows
  share `gauss_enthalpy_moments`); two Horner loops (`cardinal_values`); the unread `unit_weights`; optional `structural`.
- Optimisations: (A) `green_evaluate` keeps radial modes, slopes and (once a jets request needs them) curvatures of the
  kept state by exact s in 8192 direct-mapped slots, cleared by `green_state_save`/`green_state_reset`
  (`green_evaluation_mod.f90:42,374`). (B) `condense_enthalpy_products` contracts six cardinals and Q = prod(t-x_n) per panel
  and lifts the native hats once per call (t L_n = x_n L_n + c_n Q); `eos_range_moments` passes the previous lower end's row
  to `find_cell` as a hint (`:287-291`), the existing bracket walk, not a keyed memo.
- Production lines 744 added, 748 deleted against `cb8df46` (net -4; the module 679 lines, `toolkit_mod` 1765 -> 1070).

## Checks (final commit, one thread)
- Byte identity: `test_green_rule` stdout and artefacts identical step 1 -> 2 -> 3 and for the simplifications folded into
  step 4; the GREEN_NODAL rows identical to dev (K4), so steps 2-3 moved no GREEN_NODAL byte.
- K0 assembled targets against the six-point all-knot rule (injected as `cell_matter_rule`, frozen stored enthalpy),
  max |T'-T| over the route's max |T|: MPA1 401x41 axis 0.7 rho 8.31e-15, gama 9.68e-15, omega 9.34e-15, psi 3.72e-15;
  MPA1_SR 801x41 sphere rho 9.36e-15, gama 9.72e-15; ST sphere (MPA1 401x41, B 500, m 0.2) rho 9.22e-15, gama 1.24e-14,
  sphi 9.72e-15. Repeat of the production rule 0. Bar 1e-13.
- K1 `test_m0_tangent` at GREEN_CELL, axis 0.69/0.70/0.71: 19/19 each; axis defects 3.4245e-7/3.1060e-7/2.0438e-7
  (rule alone 3.4189e-7/3.1218e-7/2.0404e-7); sphere enthalpy defect 7.0636e-8.
- K2 medians of three interleaved runs, dev HEAD (structural rule) -> landing:

| Model | Equilibrium s | Targets s per iteration | Setup s |
|---|---:|---:|---:|
| MPA1 401x41 axis 0.7 | .6872 -> .9930 (1.44x) | .008441 -> .013136 (1.56x) | |
| MPA1_SR 801x41 | .7601 -> .4882 (.64x) | .016156 -> .008501 (.53x) | 801x8 .6546 -> .4262 (.65x) |
| Dense N1 401x41 | .4590 -> .3166 (.69x) | .008133 -> .004269 (.52x) | 401x8 .3724 -> .3140 (.84x) |

  The rule alone (`0bcfd5c`) gave MPA1 targets .015438 and setups .7834/.6201. A hits per table lookup (consecutive equal s
  excluded): MPA1 oblate 401x8 3927/12507, MPA1_SR 8011/16950, N1 6381/11658. Peak RSS 233 MB, zero swapouts.
- K3 `test_st_spherical`, `test_st_uniform` at GREEN_CELL: pass, 8.29 s and 10.58 s; uniform donutization -9.97e-5 against
  tol 1e-4 (marginal pass; dev route 5 alone -9.78e-5), all other values within 5.4e-5.
- K4 `ctest --preset release -j 2`: 75/75 in 339.75 s (dev 75/75 in 369.92 s), peak 1.28 GB, zero swapouts. All
  GREEN_NODAL test outputs byte-identical to dev after masking timings; of 161 artefacts only the GREEN_CELL moment file of
  `test_green_rule` and the timing lines of `test_neutral_dispatch/output` differ.

## Measured and not adopted
- Curvatures on every miss (no curved flag): setups .4794 (801x8) and .3352 (401x8), 7-12 % slower, hits barely changed.
- Multiplicative slot hash: MPA1_SR hits 8011 -> 12115 and evictions 5679 -> 1468, setup .4607 -> .4756 s in single
  runs, no measured gain; misses are not the setup cost driver at this size.

## Not checked
The above-table branch of `gauss_enthalpy_moments` in any CI row; a stationary switch in K0/K1; the Debug build
(`-fcheck=all`) after the `recursive` attributes; the Makefile build (it already lacks `cell_green_mod`,
`green_evaluation_mod`, `green_matter_mod`, `constantJ_mod`). Evidence `knot_cell_rule_landing_evidence.tar.zst` (+ `.md5`);
the rule's own measurements, profile and per-cell K0 are in `knot_cell_rule_evidence.tar.zst` (956588 bytes).
