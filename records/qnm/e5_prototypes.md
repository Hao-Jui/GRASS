# E5 block factorisation, condition estimate and frequency jets

Three independent Release experiments. Displacement uses `02f1f04` and IL uses `de54d3b` after E4 (`0ccaf81`). MPA1_SR uses χ = 0.50, 801 × 8, the E0 weighted trial basis and strict equilibrium stop. Rotating CI uses the stock panel and namelists.

| Row (selected orders) | Roots | Base / P5a / P5b / P5c wall, s | Base / P5a / P5b / P5c peak, GiB |
|---|---:|---|---|
| MPA1 displacement (12,2) | 41 | 186.51 / 190.92 / 171.44 / 164.78 | 2.414 / 2.420 / 2.425 / 1.992 |
| Rotating displacement CI (12,2) | 35 | 49.09 / 46.34 / 43.29 / 45.05 | 0.422 / 0.429 / 0.426 / 0.422 |
| Rotating IL CI (12,3) | 20 + 19 | 78.53 / 78.50 / 77.17 / 73.86 | 0.748 / 0.751 / 0.750 / 0.748 |
| MPA1 IL (12,3), m = +2 | 20 | 160.25 / 159.95 / 157.00 / 147.53 | 2.574 / 2.581 / 2.584 / 2.129 |

All three match 135/135 roots one to one with identical pole and equator node counts. Worst Re or Im gap as a fraction of `max(certificate, 1e-12) × |ω_base|` is 0 / 0.1974 / 0.2400 for P5a/b/c. Every survey has zero incomplete windows. All eight rotating reference comparisons pass.

**P5a — PASS.** Two Higham–Tisseur probes use the real embedding and share the first normal solve with the physical RHS. Contiguous block rows use the full RHS leading dimension. Use DLACN2 for a nonfinite estimate. When the block estimate implies rcond ≤ 1024 ε, use the larger inverse-norm estimate.
- Inverse-norm ratio to DLACN2 over 197 checks (153 survey checks and 44 control-test checks), min/Q1/median/Q3/max 0.979784 / 1.000000 / 1.000000 / 1.000000 / 1.138125. Minimum raw block ratio 0.979784. Both DLACN2 refusals reproduce at 4.4408921e-16 and 8.5026730e-15. The floor is 0.5 and the refusal threshold is 64 ε.
- Wall change in table order +2.36% / −5.60% / −0.04% / −0.19%. The condition-plus-solves phase changed +10.8% / +1.6% / −1.8% / +0.5% in seconds. This grouping includes the first fused physical solve. Repeat pairs for MPA1 displacement, rotating IL and MPA1 IL are 175.55 → 179.80 s (+2.42%), 78.00 → 77.79 s (−0.27%) and 158.59 → 158.54 s (−0.03%).
- Add `block_inverse_norm` for joint probe ranking. The nearest body is the single-vector DLACN2 loop (`perturbation_grid_mod.f90:878–897`), which moves to `legacy_block_inverse_norm` for the guard. Parameterise `apply_block_inverse` (`:1001`) for strided sweeps.

**P5b — FAIL.** The first stored block three nodes below the diagonal has zero earlier Schur contributions. Pack its exact ray-diagonal blocks at ordinary nodes, with the dense update for mixed and off-pattern blocks.
- Scaled S / S′ / S″ gaps peak at 1.30e-14 / 1.24e-12 / 2.58e-11 (normalisation `max(1, ||S_base^(k)||_F)`). Six of 36 comparisons exceed 1e-12, on three rows. The largest is S″ at the MPA1 displacement midpoint.
- Modelled LU flops saved 21.22 / 20.80 / 19.63 / 19.67%. Inverse solve flops saved 12.43 / 12.17 / 11.48 / 11.53%, including condition sweeps. LU phase seconds fell 5.8 / 13.9 / 2.1 / 1.9% and inverse solve seconds fell 11.0 / 12.8 / 6.7 / 7.5%. Repeat pairs are 78.00 → 76.92 s (−1.39%) in rotating IL and 158.59 → 155.91 s (−1.70%) in MPA1 IL.
- Scratch body `far_block_update` shares the normal and adjoint updates in LU and solves. Nearest bodies are their dense ZGEMMs in `perturbation_grid_mod.f90:992,1020,1063`. The earlier per-ray BLAS result at `02f1f04:HANDOFF.md:1117–1121` used separate products.

**P5c — FAIL.** Vacuum A′ needs values and radial derivatives. The A″ product is scalar-diagonal on ordinary vacuum rows. Displacement retains two jets, while IL retains three globally and gathers orders 4 and 5 over the surface stencil. This uses Proposition 2 of [the vacuum derivation](fastest_qnm_neon.md).
- Relative S′ / S″ gaps peak at 2.13e-13 / 7.49e-12. Three of 24 comparisons exceed 1e-12, all in S″, on MPA1 displacement and rotating IL CI. The corresponding S values agree within 6.53e-15 across all 12 probes.
- Wall savings 11.65 / 8.22 / 5.94 / 7.94%. MPA1 peak savings 0.422 GiB displacement and 0.446 GiB IL. Jets-plus-weak seconds fell 50.4 / 8.4 / 26.9 / 30.8%. Rotating displacement CI spends under 0.003% of wall in jets.
- The scratch change extends `field_jets` (`perturbation_grid_mod.f90:1075`), `helicity_field_jets` and `subtract_metric_derivative` (`qnm_tensor_grid_mod.f90:805,841`) and reuses existing pencil assemblers.

The E0 baseline LU / condition / physical solve / jets plus weak shares in table order are 23.3/14.4/16.9/13.7%, 39.8/15.1/16.8/4.1%, 14.7/7.4/16.8/23.2% and 14.6/8.9/16.9/24.2%. The TSV carries each prototype's shares. The E4 compressed Cowling call is inside `sample`. `cowling` tracks the original quadrature hook.

Probes are at the 1/8, 1/2 and 7/8 points of the first sign's active real band plus 0.0125i. Both IL CI signs enter root parity. Timing uses one solver at a time. Overlap attempts are archived separately. Accepted timings had a peak of 2.584 GiB and zero swapouts. One launched repeat was excluded after an overlap.

The archive's `log/reuse.log` records the `rg` searches for existing bodies.

[Results TSV](e5_prototypes.tsv) · [Evidence](e5_prototypes_evidence.tar.zst) · [MD5](e5_prototypes_evidence.tar.zst.md5)
