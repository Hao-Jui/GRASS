# Gama projection regression references

2026-11-21. Rebased `5dfde0f` and `e5c8fc4` on dev `607776c`.
Release gfortran, Accelerate, frozen CI panel, serialized on `/tmp/GRASS-suite.lock.d`.
Measurements and commands are under `/tmp/grass-gamma-g4.oVITZ81M` in `preflight.sh`, `optin.sh`, and `logs/`.

The static tides, fixed-mass neutral shoot and both rejection fixtures, dispatch shoot,
and restart now run at MDIV 41. Both tides use 40 positive perturbation rays and SDIV
201/401 by default. `test_static_tide 801` and `test_static_tide low-compactness 801`
extend the corresponding ladder. The analytic/Wolfram tide references and the
independent 1-D radial shooting references still apply.

| Tide SDIV ladder | Default compactness wall s / peak GiB | Low compactness wall s / peak GiB |
|---|---:|---:|
| 201 | 3.62 / 0.334 | 3.62 / 0.334 |
| 201, 401 | 8.36 / 0.927 | 7.91 / 0.922 |
| 201, 401, 801 | 14.84 / 1.974 | 14.89 / 1.972 |

The 201-only timings use both solves without the finest-grid assertions. The default
and opt-in rows pass all applicable checks. The fixed-mass neutral shoot reaches
continuity residual `1.901654e-2` and enrichment axis shift `1.149292e-5`, supporting
the intentional refusal thresholds `9.3e-3` and `3.6e-6`.

The four IL and three displacement survey references were polished pointwise.
All seven solves returned status 0. The largest relative IL survey-to-pointwise
gap was `5.680e-13`. The largest displacement gap was `1.263e-13` absolute,
with node counts 0, 1, 2. The rotating pointwise anchor used 401×8, axis 0.99,
and seven pointwise factorizations. Its 201×6 Re and Im gaps were
`3.258772e-4` and `8.134018e-4`. Doubling and rounding up to two significant
digits gives the existing `6.6e-4` and `1.7e-3` bars.

The radial F gap `1.1496e-3` gives the existing `sigma_ci_bar=limit_bar=2.3e-3`
by the same rounding rule. The measured `|Im ω|/Re ω=4.8951e-6` gives
`im_floor=4.9e-6` to two significant digits. No assertion bar widened.
The integration references tabulate the first value selected by
`tests/check_regression.sh` for each label. Relative change is new/old minus one.

| File | Pin | Old | New | Relative change |
|---|---|---:|---:|---:|
| `tests/reference/test_gr_uniform.ref` | `6 Central Omega` | `1020.872226104` | `1020.888609342` | `+1.604827e-05` |
| `tests/reference/test_gr_uniform.ref` | `7 Equator Omega` | `1020.872226104` | `1020.888609342` | `+1.604827e-05` |
| `tests/reference/test_gr_uniform.ref` | `8 Kepler Omega` | `1403.098621402` | `1403.084831994` | `-9.827825e-06` |
| `tests/reference/test_gr_uniform.ref` | `9 ADM Mass` | `1.886114938` | `1.886071190` | `-2.319477e-05` |
| `tests/reference/test_gr_uniform.ref` | `10 Baryonic Mass` | `2.111761032` | `2.111707069` | `-2.555355e-05` |
| `tests/reference/test_gr_uniform.ref` | `11 Ang. Momentum` | `2.143299023` | `2.143255567` | `-2.027529e-05` |
| `tests/reference/test_gr_uniform.ref` | `12 Slow rot. I` | `12.210861228` | `12.211214603` | `+2.893940e-05` |
| `tests/reference/test_gr_uniform.ref` | `13 GH M2/M^3` | `-1.177436987E+00` | `-1.177446716E+00` | `+8.262863e-06` |
| `tests/reference/test_gr_uniform.ref` | `14 GH S3/M^4` | `-1.324231775E+00` | `-1.324305050E+00` | `+5.533397e-05` |
| `tests/reference/test_gr_uniform.ref` | `15 GH M4/M^5` | `3.075626198E+00` | `3.076032269E+00` | `+1.320287e-04` |
| `tests/reference/test_gr_uniform.ref` | `16 T/W` | `0.093157470` | `0.093160629` | `+3.391032e-05` |
| `tests/reference/test_gr_uniform.ref` | `17 Coord R` | `11.747964420` | `11.748023573` | `+5.035170e-06` |
| `tests/reference/test_gr_uniform.ref` | `18 Areal R` | `14.827026433` | `14.827038743` | `+8.302406e-07` |
| `tests/reference/test_gr_constj.ref` | `6 Central Omega` | `4189.771112767` | `4189.849803111` | `+1.878154e-05` |
| `tests/reference/test_gr_constj.ref` | `7 Equator Omega` | `442.705936899` | `442.713955437` | `+1.811256e-05` |
| `tests/reference/test_gr_constj.ref` | `8 Kepler Omega` | `1701.544151800` | `1701.545809012` | `+9.739459e-07` |
| `tests/reference/test_gr_constj.ref` | `9 ADM Mass` | `1.993897364` | `1.993869450` | `-1.399972e-05` |
| `tests/reference/test_gr_constj.ref` | `10 Baryonic Mass` | `2.268958997` | `2.268923534` | `-1.562963e-05` |
| `tests/reference/test_gr_constj.ref` | `11 Ang. Momentum` | `1.715370127` | `1.715364292` | `-3.401598e-06` |
| `tests/reference/test_gr_constj.ref` | `12 Slow rot. I` | `8.811195966` | `8.811292154` | `+1.091657e-05` |
| `tests/reference/test_gr_constj.ref` | `13 GH M2/M^3` | `-5.702969005E-01` | `-5.702909367E-01` | `-1.045736e-05` |
| `tests/reference/test_gr_constj.ref` | `14 GH S3/M^4` | `-5.355276362E-02` | `-5.354328904E-02` | `-1.769205e-04` |
| `tests/reference/test_gr_constj.ref` | `15 GH M4/M^5` | `-3.170216660E-01` | `-3.170248955E-01` | `+1.018700e-05` |
| `tests/reference/test_gr_constj.ref` | `16 T/W` | `0.063059742` | `0.063062166` | `+3.843974e-05` |
| `tests/reference/test_gr_constj.ref` | `17 Coord R` | `9.946243670` | `9.946212823` | `-3.101372e-06` |
| `tests/reference/test_gr_constj.ref` | `18 Areal R` | `13.189920730` | `13.189865416` | `-4.193657e-06` |
| `tests/reference/test_gr_uryu.ref` | `6 Central Omega` | `1744.454501492` | `1744.486204869` | `+1.817381e-05` |
| `tests/reference/test_gr_uryu.ref` | `7 Equator Omega` | `523.336350448` | `523.345861461` | `+1.817381e-05` |
| `tests/reference/test_gr_uryu.ref` | `8 Kepler Omega` | `1656.973428775` | `1656.973552751` | `+7.482075e-08` |
| `tests/reference/test_gr_uryu.ref` | `9 ADM Mass` | `1.995830265` | `1.995801209` | `-1.455835e-05` |
| `tests/reference/test_gr_uryu.ref` | `10 Baryonic Mass` | `2.261800878` | `2.261763966` | `-1.631974e-05` |
| `tests/reference/test_gr_uryu.ref` | `11 Ang. Momentum` | `1.968631635` | `1.968625107` | `-3.316009e-06` |
| `tests/reference/test_gr_uryu.ref` | `12 Slow rot. I` | `9.372945848` | `9.373078859` | `+1.419095e-05` |
| `tests/reference/test_gr_uryu.ref` | `13 GH M2/M^3` | `-7.306689297E-01` | `-7.306707504E-01` | `+2.491826e-06` |
| `tests/reference/test_gr_uryu.ref` | `14 GH S3/M^4` | `-2.228507479E-01` | `-2.228486882E-01` | `-9.242509e-06` |
| `tests/reference/test_gr_uryu.ref` | `15 GH M4/M^5` | `-6.751071288E-02` | `-6.749306380E-02` | `-2.614264e-04` |
| `tests/reference/test_gr_uryu.ref` | `16 T/W` | `0.078452204` | `0.078455301` | `+3.947627e-05` |
| `tests/reference/test_gr_uryu.ref` | `17 Coord R` | `10.196653824` | `10.196630866` | `-2.251523e-06` |
| `tests/reference/test_gr_uryu.ref` | `18 Areal R` | `13.459907345` | `13.459859126` | `-3.582417e-06` |
| `tests/reference/test_st_uniform.ref` | `10 Central Omega` | `991.070018149` | `991.079333335` | `+9.399120e-06` |
| `tests/reference/test_st_uniform.ref` | `11 Equator Omega` | `991.070018149` | `991.079333335` | `+9.399120e-06` |
| `tests/reference/test_st_uniform.ref` | `12 ADM Mass` | `1.585920280` | `1.585900240` | `-1.263620e-05` |
| `tests/reference/test_st_uniform.ref` | `13 Baryonic Mass` | `1.738105380` | `1.738082087` | `-1.340137e-05` |
| `tests/reference/test_st_uniform.ref` | `14 Ang. Momentum` | `1.638166355` | `1.638144045` | `-1.361889e-05` |
| `tests/reference/test_st_uniform.ref` | `17 varphi(0)` | `5.232722432E-01` | `5.232612543E-01` | `-2.100035e-05` |
| `tests/reference/test_st_uniform.ref` | `18 varphi_max` | `5.232739937E-01` | `5.232630048E-01` | `-2.100028e-05` |
| `tests/reference/test_st_uniform.ref` | `19 donutization` | `6.119573637E-02` | `6.119474727E-02` | `-1.616289e-05` |
| `tests/reference/test_st_uniform.ref` | `20 T/W` | `0.085015348` | `0.085016956` | `+1.891423e-05` |
| `tests/reference/test_st_uniform.ref` | `21 Coord R` | `12.334645665` | `12.334645084` | `-4.710310e-08` |
| `tests/reference/test_st_uniform.ref` | `22 Areal R` | `14.855678505` | `14.855664556` | `-9.389675e-07` |
| `tests/reference/test_st_spherical.ref` | `9 ADM Mass` | `0.013183376` | `0.013183375` | `-7.585310e-08` |
| `tests/reference/test_st_spherical.ref` | `13 varphi(0)` | `1.150213642E+00` | `1.150213621E+00` | `-1.825748e-08` |
| `tests/reference/test_st_spherical.ref` | `14 varphi_max` | `1.150213864E+00` | `1.150213843E+00` | `-1.825747e-08` |
| `tests/reference/test_st_spherical.ref` | `15 donutization` | `4.098032301E-02` | `4.098032412E-02` | `+2.708617e-08` |
| `tests/reference/test_st_spherical.ref` | `16 Coord R` | `3.169365804` | `3.169365752` | `-1.640707e-08` |
| `tests/reference/test_st_spherical.ref` | `17 Areal R` | `2.909894815` | `2.909894789` | `-8.935031e-09` |
| `tests/qnm/potential_qnm_survey.nml` | `root 1 Re` | `1.6617245354789` | `1.6617263946849` | `+1.118841e-06` |
| `tests/qnm/potential_qnm_survey.nml` | `root 1 Im` | `8.2222264342492e-4` | `8.2221708029277e-4` | `-6.765968e-06` |
| `tests/qnm/potential_qnm_survey.nml` | `root 2 Re` | `2.4863238532981` | `2.4863255841022` | `+6.961298e-07` |
| `tests/qnm/potential_qnm_survey.nml` | `root 2 Im` | `1.0055760909963e-7` | `1.0055758855678e-7` | `-2.042894e-07` |
| `tests/qnm/potential_qnm_survey.nml` | `root 3 Re` | `3.5738174169553` | `3.5738218965131` | `+1.253438e-06` |
| `tests/qnm/potential_qnm_survey.nml` | `root 3 Im` | `1.9763234954894e-4` | `1.9762945829215e-4` | `-1.462947e-05` |
| `tests/qnm/potential_qnm_survey.nml` | `root 4 Re` | `4.8578593057227` | `4.8578635438193` | `+8.724206e-07` |
| `tests/qnm/potential_qnm_survey.nml` | `root 4 Im` | `1.4042455099918e-8` | `1.4040986225684e-8` | `-1.046024e-04` |
| `tests/qnm/potential_qnm_survey_rational.nml` | `root 1 Re` | `1.6617245354789` | `1.6617263946849` | `+1.118841e-06` |
| `tests/qnm/potential_qnm_survey_rational.nml` | `root 1 Im` | `8.2222264342492e-4` | `8.2221708029277e-4` | `-6.765968e-06` |
| `tests/qnm/potential_qnm_survey_rational.nml` | `root 2 Re` | `2.4863238532981` | `2.4863255841022` | `+6.961298e-07` |
| `tests/qnm/potential_qnm_survey_rational.nml` | `root 2 Im` | `1.0055760909963e-7` | `1.0055758855678e-7` | `-2.042894e-07` |
| `tests/qnm/potential_qnm_survey_rational.nml` | `root 3 Re` | `3.5738174169553` | `3.5738218965131` | `+1.253438e-06` |
| `tests/qnm/potential_qnm_survey_rational.nml` | `root 3 Im` | `1.9763234954894e-4` | `1.9762945829215e-4` | `-1.462947e-05` |
| `tests/qnm/potential_qnm_survey_rational.nml` | `root 4 Re` | `4.8578593057227` | `4.8578635438193` | `+8.724206e-07` |
| `tests/qnm/potential_qnm_survey_rational.nml` | `root 4 Im` | `1.4042455099918e-8` | `1.4040986225684e-8` | `-1.046024e-04` |
| `tests/qnm/qnm_sampled_roots.nml` | `root 1 Re` | `1.6617245354789` | `1.6617263946849` | `+1.118841e-06` |
| `tests/qnm/qnm_sampled_roots.nml` | `root 1 Im` | `8.2222264342492e-4` | `8.2221708029277e-4` | `-6.765968e-06` |
| `tests/qnm/qnm_sampled_roots.nml` | `root 2 Re` | `2.4863238532981` | `2.4863255841022` | `+6.961298e-07` |
| `tests/qnm/qnm_sampled_roots.nml` | `root 2 Im` | `1.0055760909963e-7` | `1.0055758855678e-7` | `-2.042894e-07` |
| `tests/qnm/qnm_sampled_roots.nml` | `root 3 Re` | `3.5738174169553` | `3.5738218965131` | `+1.253438e-06` |
| `tests/qnm/qnm_sampled_roots.nml` | `root 3 Im` | `1.9763234954894e-4` | `1.9762945829215e-4` | `-1.462947e-05` |
| `tests/qnm/qnm_sampled_roots.nml` | `root 4 Re` | `4.8578593057227` | `4.8578635438193` | `+8.724206e-07` |
| `tests/qnm/qnm_sampled_roots.nml` | `root 4 Im` | `1.4042455099918e-8` | `1.4040986225684e-8` | `-1.046024e-04` |
| `tests/qnm/test_qnm_band_survey.f90` | `F Re` | `1.1097233770636092` | `1.1097250201327831` | `+1.480611e-06` |
| `tests/qnm/test_qnm_band_survey.f90` | `F Im` | `-2.9943815180144962e-5` | `-2.9880381198938997e-5` | `-2.118434e-03` |
| `tests/qnm/test_qnm_band_survey.f90` | `H1 Re` | `3.0414570070203024` | `3.0414592545117527` | `+7.389522e-07` |
| `tests/qnm/test_qnm_band_survey.f90` | `H1 Im` | `-4.6647282234280388e-6` | `-4.6632516669965306e-6` | `-3.165364e-04` |
| `tests/qnm/test_qnm_band_survey.f90` | `H2 Re` | `4.5496593337368436` | `4.5496623479156559` | `+6.625065e-07` |
| `tests/qnm/test_qnm_band_survey.f90` | `H2 Im` | `-3.6172757916747071e-6` | `-3.6189067485226529e-6` | `+4.508799e-04` |
| `tests/qnm/potential_qnm_rotating.nml` | `Re 401×8` | `1.4156535154903` | `1.4154196516676` | `-1.651985e-04` |
| `tests/qnm/potential_qnm_rotating.nml` | `Im 401×8` | `3.4344692076869e-4` | `3.4312717111824e-4` | `-9.310017e-04` |
| `tests/qnm/m0_rotating_qnm.nml` | `im_floor` | `5.0e-6` | `4.9e-6` | `-2.000000e-02` |

## Cowling seed in the displacement fixture

The original seed failed at the second Müller iteration. Holding Re ω at
`1.8833938787603011`, an Im ω of `4.96624675938365e-25` made complex QZ return
status 4, while the real frequency returned status 0 and |μ| `1.37e-15`.
See `logs/cowling_trace_real_control.out` and the real-frequency fallback guard in
`src/qnm/quasiradial/displacement_qnm_mod.f90:899`.

`start_from_kelvin` in `tests/qnm/test_displacement_qnm.f90:145` now obtains the
real Cowling seed from the existing `real_generalized_eigenpairs` body
(`src/perturbation/f_mode_continuation_mod.f90:148`, searched with
`rg -n '\b(real_generalized_eigenpairs|start_from_kelvin)\b' src tests`).
The existing Cowling fallback solves a pencil at one frequency. The fixture
also uses its analytic `-omega**2 G` shift to reach the root from the first
scan dip. The seed residual was `1.0531e-14`. The full displacement solve,
matter-off and incoming-phase checks keep their existing bars.

Single final suite: `ctest --test-dir build --parallel 1 --output-on-failure`
passed 57/57 in 456.84 s. Peak RSS was 2.269 GiB, with zero host swapouts.
