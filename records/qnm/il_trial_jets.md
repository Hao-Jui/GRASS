# Analytic IL trial jets and realistic-EOS baseline

## Old trial path

[M] Frozen N1 axis 0.99, donor SDIV 1601, MDIV 41, six perturbation rays, m=2, trials (8,1).
The Gauss error in each channel is `max(abs(old-exact))/max(abs(exact))` across all rays and Gauss nodes.
The independent values use a 50-digit binomial Jacobi sum and differentiated explicit Legendre polynomial.

| SDIV_p | l | Value | Radial derivative | Theta derivative |
| ---: | ---: | ---: | ---: | ---: |
| 101 | 2 | 9.219e-2 | 4.052e-1 | 9.325e-2 |
| 101 | 4 | 5.353e-1 | 1.408e0 | 5.378e-1 |
| 201 | 2 | 2.432e-4 | 5.294e-3 | 2.418e-4 |
| 201 | 4 | 1.400e-3 | 1.757e-2 | 1.398e-3 |
| 401 | 2 | 7.089e-7 | 7.904e-5 | 6.725e-7 |
| 401 | 4 | 3.613e-6 | 2.603e-4 | 3.845e-6 |

[M] Direct interpolation of the exact nodal radial derivative gives l=4 errors 6.064e-2 / 1.541e-4 /
4.000e-7. The already differentiated wet-node errors are 2.997 / 7.066e-2 / 6.334e-4.
The radial FD at `potential_qnm_mod.f90:534` dominates the radial Gauss error. Interpolation at :564
accounts for the value and theta errors. The reported 116% and 1.4% did not reproduce under this norm
(140.84% and 1.7565%). The external analysis's normalization is unspecified in the brief.

[M] Both archived m=+2 surveys have 11 roots. The 201 root 11 is within 5.51e-5 complex-relative
of the 401 root, but (5,4) versus (5,5) fails the reducer's equal-node criterion even within its 1% radius.
With the old code, one frozen-201 polish returned 10.13114729917558 − 6.68723476671436e-5 i,
residual 1.61e-16, counts (5,4) on wet grid nodes and (5,5) on the Gauss sample of the same vector.

Reproduce in `/tmp/grass-il-trial-jets.1WcOLi` with `bash run-s0.sh /Users/horay/ptmp/GRASS.wt/il_trials`
at e4dc6a3. Logs `old-jets-{101,201,401}.log` and `old-polish-11.log` contain the measurements.
The [TSV](il_trial_jets.tsv) also includes peak-normalized nodal and interpolation-only errors and
pointwise relative maxima (sensitive to zeros). The driver uses the archived error-split hook and snapshots.

## Analytic path and landing checks

`make_trial_functions` returns optional radial and theta slopes for m=2–5.
`prepare_potential_qnm` uses only the value and two first derivatives, dividing the dimensionless radial slope by
r_e at both the grid and direct Gauss evaluations. Counts retain the complex phase convention and now sample
wet Gauss nodes. Reuse search `rg -n 'radial_family|plgndr|make_trial_functions|sign_changes' src tests`.
Nearest bodies are `trial_functions_mod.f90:191` (`radial_family`), `toolkit_mod.f90:451` (`plgndr`),
`displacement_qnm_mod.f90:248,263` (direct evaluations), and `qnm_mode_mod.f90:181` (`sign_changes`).
No production functions added.

[M] Same Gauss samples and norm as above, worst of the three channels 7.46e-15 (bar 1e-12).
Near basis zeros the largest pointwise relative error was 1.85e-11. The independent basis grid
(m=2–5, j=0–8, k=0–2) gave value/radial/theta errors 2.51e-15 / 2.54e-15 / 2.70e-15.
Checked centre, equator, both poles, near-axis points, scalar and separate optional outputs, empty, negative,
NaN, Inf, and out-of-range arguments. `wolfram/verify_il_trial_jets.wls` passed 108 radial and 12 angular
identities with both axis limits under the watchdog.

[M] `cmp` of old and fixed raw streams passed all seven sentinels. The streams include the m=0 trial basis and
refusal, spherical and rotating displacement QNMs, radial and rotating axisymmetric neutral modes, nonaxisymmetric
stationary mode, and static tide. Baseline and fixed IL spherical CTest surveys each reported four roots per
surrogate with no incomplete windows. Both re-pinned surrogates and the sampled-root CTest pass. The spherical and
rotating direct CI cases pass with their external accuracy references.

| IL fixture | Old ω | Fixed ω |
| --- | --- | --- |
| Spherical survey 1 | 1.6617263946849 + 8.2221708029277e-4 i | 1.6617239655478 + 8.2228914687261e-4 i |
| Spherical survey 2 | 2.4863255841022 + 1.0055758855678e-7 i | 2.4863472506778 + 1.0401718585582e-7 i |
| Spherical survey 3 | 3.5738218965131 + 1.9762945829215e-4 i | 3.5738425603564 + 1.9707572491833e-4 i |
| Spherical survey 4 | 4.8578635438193 + 1.4040986225684e-8 i | 4.8580899212022 + 1.2290729140402e-8 i |
| Own-201 axis 0.99 CI f | 1.4149583987104 + 3.4340627138670e-4 i | 1.4149556038135 + 3.4345858779650e-4 i |

Reproduction scripts in the scratch directory are `run-fixed-gates.sh`, `run-sentinels.sh`, and
`run-repinned.sh`. Frozen-grid tests use the same nominal inputs and tolerances as S0.

## Frozen-donor IL survey and f-mode

[M] N1 axis 0.99, edge 11.5, six rays, SDIV 1601 donor. One-to-one assignment to each
version's p=401 list uses the archived 1% complex-gap and equal-node criteria. Entries give
found/missed/extra, ordered by m=+2 then −2. Every survey returned zero incomplete windows.

| SDIV_p | Old +2, −2 | Fixed +2, −2 |
| ---: | --- | --- |
| 101 | 1/10/11, 1/10/10 | 11/0/0, 11/0/0 |
| 201 | 10/1/1, 10/1/1 | 11/0/0, 11/0/0 |
| 401 | 11/0/0, 11/0/0 | 11/0/0, 11/0/0 |

[M] Complete at 201, so IL meets the refinement-knob survey criterion on this fixture.
The 1601→201 transfer plus survey took 23.896 s wall / 23.749 s CPU. Own-401 survey took
56.560 / 56.276 s (2.37× wall ratio). With archived equilibrium costs added, wall is 24.461 / 56.808 s.

| SDIV_p | Axis 0.99 f error (%) Re/Im, old → fixed | Spherical f error (%) Hz/ms, old → fixed |
| ---: | --- | --- |
| 201 | −.001916/.5206 → −.002113/.5359 | −.001890/−.44783 → −.002036/−.45654 |
| 401 | −.0003510/.09669 → −.0003525/.09676 | −.0002793/−.11458 → −.0002804/−.11462 |
| 801 | reference per version | +.0001468/−.02816 → +.0001468/−.02816 |

[M] Rotating f errors use each version's frozen-801 root. Spherical errors use OscillationTub
2160.241528 Hz / 149.396239 ms. The TSV also gives scores against Wolfram 2160.241319 Hz /
149.396104 ms. Run `bash run-s2.sh` and `node reduce-jets.mjs S2`. The old rotating logs
are from the archived error-split harness; the old spherical rows use the baseline binary.

## Realistic-EOS baseline

[M] Spherical m=+2, MDIV 41, eight rays, trials (8,1), frozen SDIV 1601, central densities
1e15 (MPA1_SR) and 2e15 (SLy_SRq) g/cm³. The GRASS tables were read from the main checkout.
The scratch OscillationTub 23ce16a copy used 8,000 log-spaced samples of the GRASS pressure
and adiabatic index, including the low-density tail. Its archived precision TOV writer and
matching reader were used with `make clean` before rebuilding. MPA1's pressure cutoff was
9.24e-12 km⁻² and SLy's was 1e-16 km⁻². Both known masses passed before `fmode` (−0.150 and
−1.118 ppm), both modes had zero radial nodes, and both residuals were below 4e-13.

| EOS | OscillationTub Hz/ms | Signed Hz/ms error % at 201 | 401 | 801 | Observed Hz/ms order, 201→401 / 401→801 |
| --- | --- | --- | --- | --- | --- |
| [M] MPA1_SR | 1930.496640/154.033036 | −.16529/−4.9272 | −.091953/−2.5562 | −.021111/−.63509 | .85/.95 / 2.12/2.01 |
| [M] SLy_SRq | 2395.367965/129.283379 | −.086338/−3.6679 | −.053775/−2.0855 | +.003440/+.08951 | .68/.81 / 3.97/4.54 |

Order is log₂ of the ratio of absolute errors on successive grids. Both SLy errors
cross zero on the last step, so those two orders are descriptive slopes across a sign reversal.

[M] At axis 0.80, frozen 1601→401 and m=+2, MPA1_SR gives +98.675519 Hz and a 39,734.8 s
damping time. SLy_SRq gives −104.610878 Hz and a 97,469.5 s growth time. These are single-grid results.
Use `bash run-s3.sh /Users/horay/ptmp/GRASS.wt/il_trials` and `node reduce-jets.mjs S3` in the
scratch directory. No extra EOS spin points, perturbation grids above 801, or full CTest suite were run.
All measured jobs used the shared lock. Maximum watched RSS was 1.34 GiB and new swapouts were zero.
