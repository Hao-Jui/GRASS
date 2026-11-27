# GREEN_CELL MPA1 axis-ratio tangent defect

2026-11-27 · `8784185` · MPA1, central energy 0.8e15 g/cm³, 401 × 41,
axis ratio 0.7, equilibrium tolerance 1e-12, central FD 1e-6, family fraction 1e-5.

**Cause.** `src/theory/spin_integration_mod.f90:464–465` selects six-point Gauss
quadrature with structural breaks. `src/tool/toolkit_mod.f90:987–995` retains
only the tail join for MPA1. Fully wet cells sample the sharp curvature of
the log-space Hermite EOS at fixed Gauss points
(`src/tool/toolkit_mod.f90:1084–1095`, `src/core/eos_mod.f90:434–444`).
Ray 28, cell 171, Gauss point 4 crosses MPA1 knot 4350
(`eos/MPA1.dat:4351`) at axis ratio ≈0.7000037595, bracket [0.700003, 0.700004].
The family endpoints sample H−H_floor = [0.01169767462, 0.01170168712].
Both frozen probes stay below the knot (0.01169941672 to 0.01169994522
vs 0.01170075844). The short probe and family chord thus sample different
curvature of the cell-integrated matter source. The adjacent table
secants of d ln(e)/d ln(H) change from 17.55 to 9.86.

**D1.** `zsh evidence/run_test.zsh "$scratch/tree" "$scratch/evidence/d1.nml" "$scratch/d1.log"`
gave 18 pass / 1 fail, matching the prior printed tangent and refusal metrics.
Peak |Jv|/|v| by field (rho, gama, alpha, ww) was
1.6625e-5 / 2.4176e-8 / 8.0908e-6 / 1.2627e-5.
Rho, alpha and ww peak at ray 28, node 172. The residual chord is 2.7173e-7.
In the probe-minus-chord Green columns the rho matter and non-matter maxima
were 9.8637e-6 and 5.2330e-11. The leading matter cell is (ray 28, cell 171).

**D2.** Same command with `d2.nml`, followed by `awk -f evidence/d2_events.awk scan.tsv`.
Of 35 equilibria, ray 22 alone changed surface cell (185→186 near 0.7000076086)
and tail-join cell (near 0.7000136625). Both lie beyond the failing endpoint
0.700007. Ray 28 stays in surface cell 176. The polar stencil stays at nearest
node 166, with polar correction 3.425e-8 to 3.517e-8 across the failing chord.
The evidence lists 3036 ordinary knot cell changes and the surface events.

**Discriminator.** `measure gauss_replay evidence/replay.nml evidence/replay_scan.tsv`
replayed the three leading cells on the stored equilibria and reconstructed
probe enthalpies. The scalar cell integral of e+p has a probe-minus-chord
slope discrepancy of 4.37248e-5 in (28,171), with 4.37253e-5 from Gauss point 4.
Changing only the panel breaks on the same EOS and geometry reduces it to
7.05773e-11. Cells (29,165) and (30,163) drop from −1.02142e-5 and −1.01049e-5
to 5.28110e-10 and 5.14907e-10. This isolates the quadrature sampling from
the surface-form switch, polar correction and frozen-state adapter.

**D3.** Same test command with `d3.nml`. At 0.69 the defect is 3.4436e-6
(in the marginal band). At 0.71 it is 1.3279e-5 (fails). The mechanism was
localized at 0.7. The source cells at 0.71 were outside the localisation check.
D4 was unnecessary after the same-EOS panel replay.

**Fix criterion.** Resolve the moving sharp EOS features in the shared
cell matter integral used by equilibrium and the frozen residual. The
all-knot replay covered three cells. A production rule remains untested.

Evidence `tangent_cell_defect_evidence.tar.zst`, 144443 bytes,
MD5 `7a87273541b22e391726c66c23c0e3cd`. The archived README gives runnable
commands. Peak numerical RSS 112771072 bytes and zero swapouts. The build
profiler’s RSS query was blocked after the target linked.
