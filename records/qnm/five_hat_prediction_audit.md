# Why the five-hat prediction missed by 138×

MPA1_SR sphere, 1601 × 41 donor, displacement F pole, eight rays, trials (5,3). All Im values are in code units.

**1. Origin of +0.19e−6.** [M] Yes, the control used injected fine background jets, before P0, on the instrumented
`9c2f282` tree. Both endpoints used seven-point background jets on 1601, injected at stride two, and nine stress hats.
Only the **left-hand vacuum second derivative of the unknown metric** on the surface rows changed, from seven nodes
to nine. The first derivative, both stress terms and weak readout stayed fixed. The polished shifts were +1.86387717e−7
for displacement and +1.90260340e−7 for IL (`qnm_m0_im_residual.tsv:74–75`, `qnm_m0_im_residual.md:9,74`,
archived `surface-stencil.patch:51–58,74–77,84–92`, `9c2f282:src/perturbation/perturbation_grid_mod.f90:471,764–770`).
[C] The design transferred that shift to changing the **right-hand stress kernel** at fixed seven-node vacuum stencil,
after P0 (`surface_rows_design.md:65–68,168–169`). [D] Its rounded prediction divided by the measured shift is 137.66.

**2. Dependence on background jets at 801.** [M] Each row holds the donor and seven-node vacuum stencil fixed.

| Background jets | Nine hats, Im | Five hats, Im | Five minus nine |
|---|---:|---:|---:|
| Injected from 1601 | +1.762503558e−6 | +1.763887215e−6 | +1.383657e−9 |
| Formed on 801 (P0) | −6.300870881e−7 | −6.287068325e−7 | +1.380256e−9 |

The injected/nine baseline is `coarse_jets_evidence.tar.zst::logs/G0-check.txt:1` on `18fd6fd`.
One new root supplied injected/five (`build-test/five_hat/audit/injected-five.log:55–63`, zero radial nodes,
reduced residual 7.91e−16). The receiver pair is `build-test/five_hat/logs/G2a.tsv:2`.
[D] Changing jets changes the kernel shift by −3.40e−12 (−0.246%). Jet dependence cannot account for the miss here.

**3. The term P1 removes.** [D] T1 is the constant-coefficient principal-row mismatch. With δ² the unscaled three-point
second difference and unit principal coefficient, nine-hat RHS minus seven-point LHS on the same field is `(−δ⁸/560 + δ¹⁰/3150)u/h²`.
Five hats give zero identically for either choice of jets (`wolfram/egal_surface_rows.wl:24–32`). The historical control
applied just `−δ⁸/(560h²)` to the solved metric on the left. On smooth fields the old gap leads with `−h⁶ u⁽⁸⁾/560`,
whose prefactor is −6.812e−21 at `h=(1−1e−9)/800` (`tests/CI/para_panel.f90:32,102,229`). Only the smooth,
undivided numerator is O(h⁸). At a fixed offset from the cut, both differences on `u∼d^(q+1)` have row scale
O(h^(q−1)), q=1.25. The gap annihilates polynomials through degree seven, so its pointwise magnitude alone cannot
predict its projection onto a mode (`surface_rows_design.md:55–66,100–106`). Term-by-term cancellation is **true for the constant
principal part**. Extending it to the two full GR loads is false in general because the coefficients vary and lower-order
terms enter (`surface_rows_design.md:34–50,69–75`). [M] With P0, +1.380256e−9 is the net pole response to P1, including
both matter moments and the shorter support. The isolated T1 pole prefactor remains unmeasured
(`src/perturbation/perturbation_grid_mod.f90:336–340,632–644`, unit gaps 4.05e−13 and 4.04e−3 in `logs/G1-check.txt:1`).

**4. Remaining width.** [M] Five hats leave +0.752114e−6 at 401 and −0.628707e−6 at 801. Nine hats already gave
+0.769099e−6 and −0.630087e−6 on the same donor (`logs/G2a.tsv:2–3`). The physical spherical width is zero.
At 1601 with consistent jets, changing only the equilibrium from GRASS to matched TOV moved Im from −0.723125e−6
to −0.069504e−6 (+0.653621e−6). The historical 801 comparison with injected jets moved it by −0.967997e−6
(`qnm_m0_im_residual.md:3,22,30–38,52`). [D] An equilibrium contribution of the size of the 801 residual is supported.
The post-P0 split between equilibrium and receiver errors, the cause of the sign change and a convergence order remain undetermined.

**5. Land P1 for accuracy?** [D] No, given the measured reductions in |Im| of 0.22% at 801 and 2.21% at 401 while three independent
potential-mode reference errors grow by factors of 1.00049–1.00147 (`logs/G2a.tsv:2–3`, `logs/G3-decision.txt:2–4`).

**Commands run.** From the repository root, with short `logs/` paths above relative to `build-test/five_hat/`.

```sh
git rev-parse HEAD && git status --short
git show 9c2f282:src/perturbation/perturbation_grid_mod.f90 | nl -ba | sed -n '754,774p'
nl -ba records/qnm/qnm_m0_im_residual.tsv | sed -n '74,75p'
tar -xOf records/qnm/coarse_jets_evidence.tar.zst logs/G0-check.txt
bash -x build-test/five_hat/audit/measure.sh > build-test/five_hat/audit/injected-five.log 2>&1
```

HEAD `50c10922bbf8b4c012af0ad602485c3e9fd98012`. The scratch build applied the working five-hat diff to the
`18fd6fd` grid module, checked the injected jet routine and five-hat source against their originals with `cmp`,
and linked that object ahead of the existing five-hat library. Donor, sidecar and EOS hashes matched. The solve
exited 0 in 23.0 s, peak RSS 1.68 GiB. **Not checked** — a term-isolated pole shift, post-P0 TOV at 401/801, or a
continuum order. The existing symbolic certificate has a recorded PASS (`surface_rows_design.md:278`).
