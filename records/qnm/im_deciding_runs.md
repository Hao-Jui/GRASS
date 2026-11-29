# Three runs on the spherical F-mode imaginary part

_2026-11-28 · GRASS scratch measurements_

[M] Nonrotating GR, MPA1_SR, central energy density `8.6622797046284025e14 g/cm³`, `GREEN_CELL`, `MDIV=41`, equilibrium stop `1e-12`, 8 rays and `(8,3)` displacement trials. All polished poles were nodeless. Im and signed shifts below are in units of `1e-9`.
[C] H1 attributes the round-3 remainder to retained baryon elimination or a constraint defect. H2 attributes it to omitted higher tail/join powers or lower metric geometry. Windows are from [Neon §4](neon_im_source_verification.md#4-the-401--801-test-weakest-step-and-three-deciding-runs).

## F2 · Round-3 moment amplitudes at 801 × 8

[M] On `b12811f`, the archived native and EOS-moment-amplitude drivers reproduced native 801 `−2.175203338` and round-3 401 `+7.429986370`. The round-3 801 polish seeded at the native 801 complex pole gave **`+0.977352207`**, a 7.60-fold drop from round-3 401.
[M] The native-to-round-3 secant apportioned `+14.012439` to normalisation, `−6.604317` to deposition, `−2.925042` to other metric terms and `−1.330640` to weak return. The adjoint gave `+3.152439914` and the polish `+3.152555545`. Their difference was `−0.000115631`.
[C] Neon favours H2 at `|Im| ≤ 0.8` and H1 at `Im ≥ +1.5`. The result lies between the thresholds. The four-way cancellation persists through the round-3 exchange at 801.

## F1 · Native 401 → 801 exchange on the fixed 401 equilibrium

[M] On `639defd`, `pole_probe` reproduced native 801 `−2.175245734` and the archived 801 → 1601 normalisation shift `+12.331155964`. The 401 equilibrium was held fixed while the receiver and its weak quadrature were exchanged. The coarse and fine poles had Im `−6.953394256` and `−0.649952570`.

| Signed shift | [M] Adjoint | [C] Neon window |
| --- | ---: | ---: |
| Normalisation | +96.914100 | +100 to +145 |
| Deposition | −24.312931 | −35 to −18 |
| Other metric terms | −22.797418 | −40 to −15 |
| Weak return | −43.500420 | −55 to −20 |
| Total | +6.303330 | +3.5 to +6.0 |

[M] The polished shift was `+6.303441686`, with adjoint minus polish `−0.000111376`. The imaginary metric-partition closure was `−1.43e-20` in unscaled code units.
[M] At `639defd`, `qnm_tensor_grid_mod.f90:45` requests a static boundary. `perturbation_grid_mod.f90:581–588` takes the maximum stencil reach. `ope_eq_mod.f90:254,268–276` gives reach 6 at the one-sided end and 3 in the interior. Archived `trace_procedures.inc:279–282` applies reach 6 and assigns join after surface.
[M] Per ray, offsets from the 401 node just below the surface were `−8…+3` for legacy join, including all nine shared rows `−5…+3`, and `+4…+6` for legacy surface. Reach 3 gave join-only `−5…−3`, surface-only `+1…+3`, and shared `−2…0`.
[M] Metric work by those classes was `+102.508` and `−1.699` at reach 6, and `−2454.673`, `−50657.432`, and `+53301.371` at reach 3. Both partitions gave the same all-row metric work `+49.803750` to within `1e-19` unscaled.
[C] The three negative terms cancelled 93.5% of normalisation. Normalisation missed its window by 3.086 and the total by 0.303. None of Neon's three four-way refuters fired. This supports four-way cancellation on the fixed background and leaves H1/H2 open.

## F3 · Differentiated baryon flux at 401 × 8

[M] On `b12811f`, the round-3 401 replay gave `+7.429986370`. On its moment rows, the flux test replaced only the monopole radial density stress using the projected radial displacement and angular trace for the areal-radius variation. The polish gave **`+29.259543145`**, a shift of **`+21.829556775`**. [Flux formula](im_remedy_design.md#discrete-identity-and-spherical-condition)
[M] The finite adjoint secant gave `+25.245020695`, exceeding the polished shift by `+3.415463921` (15.6%). The relative metric-row closure was `5.53e-11`. The baryon diagnostic changed from `6.476892835e-10` to `6.476890412e-10`.
[C] Neon expected a shift of `−10.5…−4.5` and `|Im| < 3` for H1, or `|shift| < 1.5` and `Im > +6` to favour H2. The large positive shift contradicts the predicted H1 correction and misses the small-sensitivity criterion for H2. F3 measures the sensitivity to this density-stress change and leaves the four-way allocation to F1 and F2.
[M] The evidence-only `radial_density_flux_moments` extends `surface_moment_rows` (`perturbation_grid_mod.f90:474`, round-3 scratch) with the product derivative and monopole projection. `measure_radial_flux_budget` adapts `measure_shared_budget` (`displacement_qnm_mod.f90:134`, round-3 scratch) to an exchange between two round-3 pencils. The archive includes the reuse search and replay commands.

[C] The source and asymptotic order of the residual round-3 Im remain undecided, including the relative sizes of the unmatched constraint and omitted tail/join or geometry terms.

[TSV](im_deciding_runs.tsv) · [Evidence and replay](im_deciding_runs_evidence.tar.zst) · [MD5](im_deciding_runs_evidence.md5)
