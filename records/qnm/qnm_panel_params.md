# QNM survey panel parameters

2026-11-23. Base `9e0b8ce04184b83678679cec19fa8589ee8eb762`.

The CI panel declares the following beside `surrogate`. The ignored lane panel was seeded from CI.
The owner’s local panel needs the same declarations at landing.

```fortran
  integer :: qnm_n_mu = 8
  real(wp) :: qnm_lower_edge = 0.3_wp
  real(wp) :: qnm_upper_edge_hz = 15000._wp
```

The angular count is an integer, the lower edge is in code angular frequency, and the upper edge
stores the exact original Hz literal. Each upper-edge caller still multiplies once by the same
`quasiradial_omega_per_hz` factor (`miscellaneous_mod.f90:12`). Startup prints all three values
with their units alongside the surrogate (`main.f90:35–44`).

| Setting | Production sites |
| --- | --- |
| Angular nodes | The IL background default is in `potential_qnm_mod.f90:184–186`. Optional grid arguments override it. Displacement and Dirac share `quasiradial_grid_nodes` at `displacement_qnm_mod.f90:118–122,139` and `dirac_qnm_mod.f90:69–77`. |
| Lower edge | IL initializes the band and each signed branch at `potential_qnm_mod.f90:179,193`, then uses the panel value for the spherical edge and rotating fallback at lines 320–338. Positive rotating pole-clearance edges still take precedence. Displacement uses the panel value for its band, near-axis classification and filtering at `displacement_qnm_mod.f90:127,152–164`. |
| Upper edge | IL at `miscellaneous_mod.f90:129`. Spherical Dirac and rotating displacement at `analysis_mod.f90:363,367`. Dirac applies only an upper cut on the real spectrum (`dirac_qnm_mod.f90:94`). |

The IL background initializes the state’s lower edge before each branch and reads it after
the survey. The explicit-band entry takes both edges from its input band
(`potential_qnm_mod.f90:132–150,191–218`).

`rg` searched the grid selector, lower-edge resolver, frequency conversion, entry points,
and test overrides. Zero procedures added or removed. Existing bodies reused are
`quasiradial_grid_nodes`, `resolve_potential_survey_lower` and the Hz-to-code conversion.
[Call sites](qnm_panel_params_evidence/call-sites.log).

Test constants retained:

- `test_potential_qnm.f90:35,47,497,528,534` and the `potential_qnm*.nml` overrides supply their
  own grid and band inputs. The background entry still resolves its production lower edge.
- `test_qnm_band_survey.f90:35–37,364–367` and its two namelists retain their inputs, including
  the 5.0 code-unit upper edge passed by the displacement production-survey fixture. Its
  `[SDIV,8]` grid assertion pins the production default.
- `test_dirac_qnm.f90:29,111–125,148,248` and `dirac_qnm*.nml` retain the direct-solve
  grids, the default-grid assertion, the unfiltered adapter calls and the independent
  spectrum measurement cuts. Archived block-LU, surface-package and IL study drivers keep their pins.

## Validation

Release builds used gfortran 15.2.0. Builds and runs used the suite lock, one thread, and
`-j 1`. Both trees used the same N1 EOS bytes and unchanged regression references.
The scratch CTest overlay set the output directory and copied properties just after each
successful fixture. [Commands](qnm_panel_params_evidence/commands.log).

Baseline **7/7** in 149.98 s, including the output-directory fixture.
Candidate **23/23** in 380.26 s on the [registered selector](il_taylor_cert_evidence/landing-resources.log#L295).
The read sites lead to rows already in that selector. No namelist changed. The candidate's
largest sampled process-tree RSS was 1,370,080 KiB. Host swapouts stayed at 213,752.
[Baseline CTest](qnm_panel_params_evidence/base-ctest.log) ·
[Candidate CTest](qnm_panel_params_evidence/candidate-ctest.log) ·
[Resources](qnm_panel_params_evidence/resources.log).

All ten `cmp` comparisons matched. The sentinel hashes also match the
[earlier lane](il_taylor_cert_evidence/sentinels.log). Properties blocks preserve their contents
from the heading through the last property line. The rotating sentinel retains the
`ROTATING_*` rows with CTest prefixes and CPU-time suffixes excluded by the earlier recipe.
[Byte counts and SHA-256](qnm_panel_params_evidence/byte-comparison.log).

| Output | Matching bytes |
| --- | ---: |
| Uniform GR full properties sentinel | 1,400 |
| Rotating m = 0 sentinel | 7,767 |
| Non-radial properties, spherical and rotating | 2,890 each |
| Quasi-radial switched-off blocks in those two fixtures | 79 each |
| Quasi-radial enabled properties, spherical and rotating | 706 and 1,941 |
| Non-radial switched-off blocks in those two fixtures | 75 each |

One N1 sphere run (201 × 41) echoed 8 angular nodes, a lower edge of 0.3 in code angular
frequency and an upper edge of 2,500 Hz. It printed one 2,160.654123 Hz root for each of
`m = +2` and `m = −2`, with zero incomplete windows in either branch.
[Echo and root counts](qnm_panel_params_evidence/smoke-summary.log) ·
[Run output](qnm_panel_params_evidence/smoke-run.log).

The test scope was the reach selector. Full-suite CTest and Wolfram were unrun. Dirac stage II
remains paused.
