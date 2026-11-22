# Evidence manifest (disposable tooling, IL surface package D1/D2)

Reproduction tooling copied from session scratch; the roots are in `../il_surface_package_roots.tsv`. The driver is
the trial-jet lane's `split_driver.f90` with two namelist additions (`parts`, used by the prototype `0694803` only, and
`trial_orders`), the frozen-jet hook `hook.pl`, and its snapshots (`/tmp/grass-il-trial-jets.1WcOLi/snapshots`,
3201 donor `/tmp/grass-error-split.rBvpNg/snapshots/n1-3201.bin`; not copied, about 0.1 GB).

| File | Role |
|---|---|
| `split_driver.f90`, `hook.pl`, `link-variant.sh` | driver and its link against a tree and build |
| `run-case.sh`, `locked-run.sh` | one root under the suite lock with the watchdog |
| `run-variant.sh`, `run-weak-modes.sh` | D1 rows and the l = 4 rows |
| `run-sentinels.sh` | seven outside-IL raw-stream sentinels, base vs tree, cmp |
| `run-il-rows.sh` | the IL CTest rows |
| `errors.sh`, `make-tsv.sh`, `reduce-d1.mjs` | reducers (disposable) |
| `probe-default.f90` | default-path probe of the shared moment body and interp_stencil |
| `revision_node_phase.patch` | the measured source-phase revision against `32c5095` (pointwise route only) |
| `run-revision.sh`, `bars-revision.sh` | revision rows and the base / D2 / revision bar table |
| `ot_l4_main.f90`, `ot_l4_seeds.patch` | OscillationTub l = 4 reference (scratch copy of the archived N1 run: main, L = 4, f seeds) |
| `surveys/` | spherical m = +-2 survey logs, base / D2 / revision at 201 and 401 |
