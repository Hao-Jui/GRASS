# Radial equilibrium error at MDIV 41

2026-11-21. Scratch export of dev `79ba591`, a docs-only descendant of `607776c`, with gama product weights `6a8248c`. GR, uniform rotation, Legendre–Lobatto MDIV 41.
N1_K100 at epsilon-bar 0.144384, spherical and axis ratio 0.80. SLy_SRq at 2e15 g cm⁻³. EOS checksums match the controls.
The same executable first reproduced the SDIV 401 N1 mass error of −5.06907e−6 to within 3.75e−12.
SDIV 49, 65, 81, 97, 129, 193, 257, 401, 801 and 1601 all put the middle node at 0.4999999995. None place it at exactly 1/2 because SMAX=1−10⁻⁹ (`tests/CI/para_panel.f90:95,223`).
No radial region accounts for half the error across all SDIV 97 globals. The clearest field targets are the surface band for SLy R and the interior for rotating T/|W|. The spectral gate fails first at the innermost nonzero native radius in both spherical stars.

## R1. Global errors

Signed relative error is Q/Q_ref−1. The R/640000 TOV reruns return M/R of 0.05634322543802326/0.38573091144491267 (N1) and 0.08002225463888531/0.28418869127301560 (SLy).
SLy radius moves by +1.53959e−6 at R/2560000, so its 1e−6 estimate is reference-limited. SLy mass moves by 1.53e−13 between the TOV references, but the 2-D error changes sign twice above 401.
The rotating reference is (4Q₁₆₀₁−Q₈₀₁)/3. Changing to the 401/801 pair moves M, Rₑ, Ω, J and T/|W| by 0.94, 1.02, 0.65, 1.41 and 6.91 ppm in absolute terms.
Observed orders use absolute errors and exact spacing ratios. The grid estimates fit offset+a/(SDIV−1)². The budget includes the absolute offset, largest fit residual and fine-pair sensitivity, plus the SLy TOV radius split.
For SLy M the fit uses 129–401. Its forecast for 1e−4 is weak given the two late sign reversals. Other fits use 257–1601. A dash means the budget exceeds the tolerance.

| Model / global | SDIV 65 / 97 error (ppm) | Order 65→97 | Estimated SDIV at 1e−4 / 1e−5 / 1e−6 |
|---|---:|---:|---:|
| n1 M | -197.2 / -85.9 | 2.04 | 89 / 283 / 1047 |
| n1 R | -733.0 / -326.2 | 2.00 | 175 / 551 / 1781 |
| sly M | +1550.7 / +1112.7 | 0.97 | 997 / — / — |
| sly R | -656.6 / -300.5 | 1.94 | 173 / 731 / — |
| rot M | -470.2 / -227.2 | 1.85 | 155 / 548 / — |
| rot R | -832.9 / -387.1 | 1.94 | 195 / 687 / — |
| rot Omega | +1461.8 / +535.3 | 2.51 | 210 / 775 / — |
| rot J | -305.5 / -296.8 | 0.53 | 205 / 760 / — |
| rot T/W | +1511.8 / +429.1 | 3.10 | 150 / — / — |

[Full ladder and per-interval orders](../../../results/r1_globals.tsv) · [Fit coefficients and budgets](../../../results/r1_fits.tsv) · [Reference sensitivity](../../../results/r1_references.tsv) · [TOV runs and original references](../../../measure/inputs/)

## R2. Field errors along polar and equatorial rays

Compare the spherical models to the R/640000 TOV trace at matching compact radius, with the analytic exterior. For rotation restrict the MDIV 41, SDIV 1601 fields at fixed s and μ using `regrid_fields(...,2)`. The numerical-donor comparisons for the spherical models accompany the TOV comparisons.
Regions on the coarse rays are centre (s<0.05), surface (within 3 DS of that ray's native surface), interior and exterior outside the band, and tail (s>0.9). Surface bands narrow with resolution. Omega is exactly zero in spherical symmetry.
The table shows the largest error over both rays and all five fields at 97, with its corresponding RMS in code units. Rho sets every listed spherical maximum. Omega sets the rotating maxima except in the tail, where rho sets it.

| Model | Centre max / RMS | Interior | Surface | Exterior | Tail |
|---|---:|---:|---:|---:|---:|
| n1 | 2.58e-04 / 2.12e-04 | 2.03e-04 / 1.54e-04 | 2.36e-04 / 2.20e-04 | 2.00e-04 / 1.11e-04 | 2.41e-05 / 1.39e-05 |
| sly | 1.26e-03 / 1.13e-03 | 1.16e-03 / 9.96e-04 | 1.14e-03 / 1.06e-03 | 9.60e-04 / 5.34e-04 | 1.15e-04 / 6.66e-05 |
| rot | 2.13e-04 / 1.89e-04 | 2.35e-04 / 2.07e-04 | 9.36e-05 / 6.92e-05 | 5.10e-05 / 1.68e-05 | 4.97e-06 / 2.92e-06 |

N1 rho max orders are 1.80–2.01 (65→97) and 1.91–2.00 (97→401). SLy rho max orders are 2.45–2.67 and 2.57–2.97. At 401 the rotating interior rho leads at 1.48e−5. Peak field error and signed global contribution give different rankings.
[Spherical TOV field errors and orders](../../../results/r2_tov_profiles.tsv) · [1601 field errors and orders](../../../results/r2_profiles.tsv) · [Ray surfaces](../../../results/r2_surfaces.tsv)

## R3. Signed regional contributions

Swap rho, gama, alpha, omega, enthalpy, energy, pressure, velocity and fluid rotation jointly within one region on all 41 rays. Swap stored coordinate radius and spin in a separate replay. Use the donor ray cutoff for the surface band and the native cutoff for other swaps.
Recompute M, R, J and T/|W| with the production diagnostic. For Ω use the production radius and angular-velocity updates at fixed metric or scale as appropriate. The scalar row also carries the change in the difference between stored and recovered Ω.
Each entry divides a signed correction by Q_ref−Q_coarse. The interaction is the all-donor replay minus the sum of individual swaps. The remainder is Q_ref minus the all-donor replay on the coarse grid. The native replay matches the original globals within 1e−12 relative. Both closure identities held within 5.6e−18 relative to Q_ref.

| Model / global at 97 | Centre | Interior | Surface | Exterior | Tail | Scalars | Interaction | Remainder |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| n1 M | +0.1% | -594.7% | -22.2% | +0.0% | +0.0% | +716.6% | -0.4% | +0.7% |
| n1 R | +0.0% | -0.0% | +36.8% | +0.0% | +0.0% | +62.9% | +0.0% | +0.3% |
| sly M | -0.1% | -44.5% | +1.0% | -0.0% | -0.0% | +75.4% | +0.0% | +68.1% |
| sly R | +0.0% | -0.0% | +193.6% | +0.0% | +0.0% | -92.9% | -0.1% | -0.6% |
| rot M | -0.1% | -400.9% | +51.2% | +0.0% | +0.0% | +529.0% | -0.4% | -78.7% |
| rot R | +0.0% | -0.0% | -3.6% | -0.0% | +0.0% | +103.2% | -0.0% | +0.3% |
| rot Omega | +8.8% | -1.0% | +22.5% | -0.1% | -0.0% | +69.5% | -0.0% | +0.4% |
| rot J | -0.0% | -377.3% | +3.1% | +0.0% | +0.0% | +538.8% | -0.6% | -64.0% |
| rot T/W | -0.1% | +153.0% | +49.4% | -0.0% | -0.0% | -92.7% | +0.1% | -9.7% |

SLy R and rotating T/|W| clear the 50% regional criterion at both 65 and 97. At 97 the surface swap gives 51% of the rotating M correction, with a −79% remainder and large opposing contributions. Attribution of that M error to a single region is inconclusive.
SLy M and rotating J retain 68% and −64% remainders at 97. N1 M has +717% from scalars and −595% from the interior. The centre Green treatment isolated by R5 mainly limits field regularity in this test.
[Absolute and signed shifts at both 65 and 97](../../../results/r3_swaps.tsv)

## R4. Isolated scratch probes

The cut-cell probe extends the shared `surface_density_moments` implementation to energy and pressure and admits the polar endpoint. It reuses `surface_power_moments` for the analytic tail. Correct the local trapezoidal deposition with the difference from the EOS-cell moments, then scale the deposits by DS over the native Green weights. The final diagnostic integral is the original.
The centre probe sets the first source derivative row to zero and evaluates the second row with a reflected ghost in isotropic radius. The existing first derivative uses fourth-order one-sided closures at the first two nodes (`src/theory/spin_derivatives_mod.f90:45–50`). The Green split and second derivatives use the baseline.
The quadrature probe substitutes five-point Gauss integration of local degree-eight interpolants on the same nodes for the native four-point rule in the Green projection. The test polynomial moment error drops from 7.59e−8 to 8.77e−15 at 65. The Green split and final diagnostics use the baseline.

| Probe | N1 M / R | SLy M / R | Rotating M / Rₑ / Ω / J / T/W |
|---|---:|---:|---:|
| cut | -0.3% / +39.0% | +26.8% / +63.2% | +28.7% / +35.6% / +91.1% / -168.1% / +46.6% |
| centre | +38.7% / -4.9% | -4.6% / -10.7% | +19.0% / -6.1% / -11.0% / +22.8% / +0.6% |
| quad | -114.3% / +16.1% | +10.6% / +35.8% | -55.2% / +20.4% / +35.6% / -65.7% / -1.5% |

Entries are percent absolute global error removed at 97. A negative value means the probe increases error. The cut-cell change gives the strongest reductions in R and Ω, with J degradation at 65, 97 and 401. Neither centre parity nor the higher-order weights gives a uniform improvement.
[All three probes at 65, 97 and 401](../../../results/r4_probes.tsv)

## R5. Held-out Chebyshev fits and rotating surface

Interpolate odd-index SDIV 1601 samples onto N Lobatto nodes per domain. Evaluate on even indices. Keep training stencils on the respective side of each interface. Use EOS-floor enthalpy at the surface endpoint.
Domains span the whole ray, split at the surface, or split at s=0.05 and the surface. Test N=8, 12, 16, 24, 32, 48 and insert 40 where N≤32 misses 1e−8.
Entries give the largest error over the five fields and both rays in each domain.

| Model | One domain N=48 | Two, N=40 interior / exterior | Three, N=40 centre / interior / exterior | Three, N=48 centre / interior / exterior |
|---|---:|---:|---:|---:|
| n1 | 3.50e-03 | 4.98e-07 / 1.12e-09 | 5.28e-07 / 3.43e-13 / 1.12e-09 | 5.28e-07 / 3.33e-13 / 1.20e-09 |
| sly | 8.62e-03 | 1.30e-06 / 6.30e-09 | 1.37e-06 / 1.66e-08 / 6.30e-09 | 1.37e-06 / 2.37e-09 / 6.71e-09 |
| rot | 2.46e-03 | 6.86e-07 / 6.64e-06 | 7.04e-07 / 1.15e-07 / 6.64e-06 | 7.04e-07 / 1.06e-07 / 3.71e-06 |

The largest two-domain spherical errors occur in rho at s=0.000625. Local odd-to-even stencil discrepancies there are 5.28e−7 and 1.37e−6.
At 1601 the first transformed rho increment is ≤7.4e−14 in both spherical runs, while the second is 1.42e−6 and 2.37e−6. The native rho monopole sets `lp(1)=0` and `rs(1)=rs(2)` (`src/theory/spin_integration_mod.f90:291–305`), giving equality at the first two nodes to rounding. A smooth synthetic source has a nonzero quadratic increment in the continuum. Wolfram verified that distinction.
Separating the centre leaves N1 interior below the bar. SLy interior still reaches 1.66e−8 near s=0.495625 at 40 and 2.37e−9 at 48. The near-surface crust is a candidate interface if the 40-point limit persists on a centre-corrected reference.
At MDIV 41 the rotating radius shape has |a₂/a₀|=0.151, |a₁₀/a₀|=3.08e−4 and |a₂₀/a₀|=4.33e−7. Degrees 22–40 range from 4.55e−9 to 4.43e−7. The sum of the measured normalized coefficients above degree 20 is 1.08e−6 in modulus. The decay supports a compact map at the ppm scale. Accuracy at 1e−8 remains unverified. The polar-ray exterior omega fit still has 3.71e−6 maximum error near the equatorial surface radius at N=48.
The two-domain prototype gate misses on both spherical cases. Reopen it if correcting the first Green cell removes the centre discrepancy and both spherical held-out fits pass at ≤40 points per domain.
[Every domain, field and N](../../../results/r5_interpolation.tsv) · [Rotating Legendre coefficients](../../../results/r5_surface_shape.tsv) · [Centre witness](../../../results/r5_centre_witness.tsv)

## Reproduction and scope

[Commands, scripts and reuse search](../../../measure/REPRODUCE.md) · [Run logs](../../../logs/) · [Wolfram checks](../../wolfram/radial_error_probe.wls)
Scratch numerical helpers are `uniform_surface_cutoff`, `enthalpy_at_uniform_rotation`, `surface_matter_moments`, `surface_enthalpy` and `add_tail_moment` from the shared perturbation-grid routines. `impose_centre_parity` wraps the source derivative rows and `replace_radial_weights` composes native Gauss nodes with the interpolation stencil.
The reproduction list gives the `rg` search, nearest bodies and measurement adapters, including the snapshot reader, native diagnostic replay, Chebyshev validation and table reducers.
Thirty baseline models, 27 isolated probe models, two TOV trace reruns and three analysis replays. Zero host swapouts. Peak measured RSS 472 MiB including the build. Verified the unexpected-SDIV refusal.
Additional SDIV/MDIV ladders, combined probes, a multi-domain equilibrium solve and an independently resolved SLy radius beyond the archived pair were outside the run set.
