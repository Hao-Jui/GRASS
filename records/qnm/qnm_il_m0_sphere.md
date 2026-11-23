# IL potential closure on spherical stars

2026-11-23 · Detached HEAD `1bfb72201f94c56b5c2777de4ce02c3ada50f004` from `git rev-parse HEAD`. [Uncommitted scratch record](/Users/horay/ptmp/GRASS.wt/il_m0/records/qnm/qnm_il_m0_sphere.md).

[M] Both certified H1 modes are class C. IL leaves resolved nonzero Im at 401. Both F classes are **not established** because an extra first-shell crossing persists on the three own grids.

## Problem as run

[P] Stable spherical radial modes have real frequencies. The experiment compares the \(m=0\) IL potential closure with the archived \(m=0\) displacement poles on the same ten-helicity Lorenz metric system. The centre layout has three regular unknowns. The metric rows and outgoing exterior are shared. `records/qnm/qnm_lorenz_spurious_im.md:76`, `src/qnm/qnm_tensor_grid_mod.f90:20–61,135–172,224–250,448–469`, `src/qnm/qnm_metric_rows_mod.f90:21,72`, `src/qnm/potential/potential_qnm_mod.f90:1016–1018,1811`, `src/qnm/quasiradial/displacement_qnm_mod.f90:324,780`.

[M] Spherical N1 (`neutral_N1_K100`) and SLy_SRq at \(e_c=2\times10^{15}\) g cm\(^{-3}\), MDIV 41, eight perturbation rays, equilibrium tolerance \(10^{-12}\). Each star has own donors at 201, 401 and 801 radial nodes. The 1601-node equilibrium is read on receiver 401 with stride four and donor derivative jets. Both EOS hashes matched the archived fixtures. `tests/qnm/test_potential_qnm.f90:95–107`, `tests/qnm/potential_qnm.nml:2–7`, `src/perturbation/perturbation_grid_mod.f90:512–585`.

[P] The scratch opt-in extends the scalar Jacobi body to \(r^\ell q_j(r^2)P_\ell\), using \(r\) in units of \(r_e\), \(j=0,\ldots,8\), and \(\ell=0\) (radial) or \(\ell=0,2\) (mixed). The zero-power derivative is evaluated without the singular intermediate \(r^{-1}\) at the centre. The three trial call sites cover the native grid, fitted quadrature and surface products. The direct prepare and the landed root driver use the same weak form and rows, with step tolerance \(10^{-10}\), reduced residual bar \(10^{-8}\), and stagnation disabled. `src/perturbation/trial_functions_mod.f90:34–42,68–94,189–207`, `src/qnm/potential/potential_qnm_mod.f90:677,685–725,791,2168–2221`, `tests/qnm/test_potential_qnm.f90:125–144,421–468`.

[P] The direct solver admits nonzero frequencies at \(\kappa^2=0\). Its zero-frequency check refuses \(\omega=0\). The direct surface and root paths admitted \(m=0\). The separate survey has an explicit \(|m|<2\) refusal, a two-family \((8,1)\to(6,1)\) column selection, and a reflected branch. The seeded test bypasses these. The landed node counter counts the potential. Radial certification here counts reconstructed \(\xi^r=\mathrm{flux}^r/[(e+p)s]\). `src/qnm/potential/potential_closure_mod.f90:69,185–229`, `src/qnm/potential/potential_qnm_mod.f90:38,191–216,343–380,408–425,895–900,1184–1186`.

## K0 and K1

- [M] K0 passed unmodified. `ctest -V -j 1 -R '^test_potential_qnm$'` gave 139433 assertions passed, zero failed, with three CTest fixtures passed. N1 \(m=2\), 201×6, gave \(1.6617638088645+8.1912774728775\times10^{-4}i\). The landed `root 201 8` gave \(1.6617638088645+8.1912774728557\times10^{-4}i\), 5/5. The 1-D reference is \(1.66144677455371066+8.1934163269157647\times10^{-4}i\). `k0-ci.log`, `k0-m2-8.log`.
- [M] K1 passed at 201×8. N1 \(m=0\), \((8,1)\), gave \(1.6617638088645246+8.1912774728553814\times10^{-4}i\). Relative Re/Im differences from the printed eight-ray K0 pole were \(1.48\times10^{-14}\) and \(3.89\times10^{-14}\). The eigenvector's separate Gram norms were \(1.82\times10^{-14}\) for \(\ell=0\) and \(0.193086\) for \(\ell=2\), ratio \(9.44\times10^{-14}\). Reduced residual \(2.29\times10^{-17}\), outer TT ratio 0.560. The driver saw three centre unknowns and 480 surface product points. `k1.log`.
- [M] The constant trial stayed in the pencil. It had zero spatial derivatives, \(G_{11}=0.19423\) in K1 and \(0.11244\)–\(0.19427\) in M1. Gram \(\kappa_2\) was 8.066 in K1 and 1.562–1.613 in M1. The first pencil-column norm divided by the Frobenius norm was 0.0759 in K1 and 0.0274–0.1132 in M1. Its pressure, density and time terms survive at nonzero frequency. Zero frequency was refused on every setup. `IL_SETUP`, `IL_POLE`, `src/qnm/potential/potential_closure_mod.f90:185–196`.

## M1 radial poles

[M] Code units. Re error is relative to the OscillationTub frequencies N1 \(0.725193396/3.573388976\) and SLy_SRq \(1.405192440/5.204545543\). The 401 rows use the positive Re seed offset. The node columns give counts on each of the two sampled rays as one number when they agree. Outer TT is the amplitude ratio at the exterior endpoint. `records/qnm/background_error_split.tsv:3180,3262,3344,3418`, `src/qnm/qnm_tensor_grid_mod.f90:729–731,814`, `m1-*.log`.

| Model, mode | Donor → receiver | Re ω | Im ω | Re error, ppm | Reduced residual | Outer TT | Fitted / native nodes |
|---|---:|---:|---:|---:|---:|---:|---:|
| N1 F | 201 | 0.725623617235 | +1.2841640e−6 | +593.25 | 1.16e−16 | 4.44e−12 | 2 / 1 |
| N1 F | 401 | 0.725302151650 | +2.8019911e−7 | +149.97 | 9.08e−17 | 7.83e−12 | 2 / 1 |
| N1 F | 801 | 0.725220169661 | +5.2677915e−8 | +36.92 | 1.88e−16 | 4.66e−11 | 2 / 1 |
| N1 F | 1601 → 401 | 0.725198928730 | +3.6952050e−8 | +7.63 | 1.21e−16 | 1.13e−11 | 0 / 0 |
| N1 H1 | 201 | 3.574016710829 | +5.0935845e−6 | +175.67 | 7.24e−16 | 1.25e−12 | 3 / 1 |
| N1 H1 | 401 | 3.573545156927 | +1.1501271e−6 | +43.71 | 6.11e−16 | 1.62e−12 | 1 / 1 |
| N1 H1 | 801 | 3.573426419415 | +2.2757427e−7 | +10.48 | 2.85e−15 | 7.59e−12 | 1 / 1 |
| N1 H1 | 1601 → 401 | 3.573396270120 | +1.8004303e−7 | +2.04 | 1.85e−16 | 2.90e−12 | 1 / 1 |
| SLy_SRq F | 201 | 1.406080753032 | −1.6220497e−5 | +632.17 | 1.99e−16 | 2.59e−13 | 2 / 1 |
| SLy_SRq F | 401 | 1.405381387982 | −3.1867944e−6 | +134.46 | 1.28e−16 | 5.49e−13 | 2 / 1 |
| SLy_SRq F | 801 | 1.405237215606 | −7.3379480e−7 | +31.86 | 1.41e−15 | 7.05e−13 | 2 / 1 |
| SLy_SRq F | 1601 → 401 | 1.405200783833 | −6.5989052e−7 | +5.94 | 2.81e−16 | 1.21e−12 | 0 / 0 |
| SLy_SRq H1 | 201 | 5.205542424348 | −8.6710159e−5 | +191.54 | 2.09e−16 | 9.58e−13 | 1 / 1 |
| SLy_SRq H1 | 401 | 5.204698104760 | −1.7918547e−5 | +29.31 | 8.55e−15 | 3.06e−12 | 1 / 1 |
| SLy_SRq H1 | 801 | 5.204569198071 | −3.3110624e−6 | +4.55 | 7.81e−15 | 6.15e−12 | 1 / 1 |
| SLy_SRq H1 | 1601 → 401 | 5.204532562030 | +3.9359675e−7 | −2.49 | 7.77e−15 | 3.37e−11 | 1 / 1 |

[M] All outgoing poles returned status 0. The minimum adjacent-grid radial coefficient overlap was 0.9999999915 on the common Jacobi basis. For N1 H1 at 201 the two extra fitted crossings lie at \(s=0.00232\)–0.00351 and disappear on native reconstruction of the same eigenvector. Both F candidates have a native crossing between the first two wet shells on every own grid. The radius interval halves at each refinement, from \(s=0.005\)–0.010 to \(0.00125\)–0.00250. Starting at the first centred row gives zero nodes, and both frozen-donor solutions give zero with the full wet grid. Certification uses the full native count. `IL_XI_CROSS`, `IL_NATIVE_XI`, `IL_NATIVE_NODES`, `IL_CENTERED_NODES`, `src/core/ope_eq_mod.f90:243–276`.

[M] At 401 the two starts shift the tracked 201 seed by \(\pm10^{-4}\) relative in Re and each add \(10^{-6}i\). \(R\) is their absolute Im spread. In all cases \(10R < 10^{-3}D< D/3\), where \(D\) is the archived displacement magnitude. The A bar is \(\max(10^{-3}D,10R)\) with non-growing widths, and B requires a factor of three. Orders are \(\log_2\) of successive own-grid absolute Im ratios. The signed donor differences use own 401 minus 1601→401. `records/qnm/qnm_lorenz_spurious_im.md:29–40`, `IL_SEED`, `IL_POLE`.

| Model, mode | Displacement Im at 401 | \(R\) | IL \(\lvert\mathrm{Im}\rvert/D\) | Orders | Donor ΔRe | Donor ΔIm | Class |
|---|---:|---:|---:|---:|---:|---:|---|
| N1 F | −8.91323e−7 | 7.94e−14 | 0.3144 | 2.20, 2.41 | +1.0322e−4 | +2.4325e−7 | Not established |
| N1 H1 | −5.23501e−5 | 6.36e−15 | 0.02197 | 2.15, 2.34 | +1.4889e−4 | +9.7008e−7 | C |
| SLy_SRq F | −1.75168e−4 | 2.37e−14 | 0.01819 | 2.35, 2.12 | +1.8060e−4 | −2.5269e−6 | Not established |
| SLy_SRq H1 | +1.14518e−4 | 1.43e−14 | 0.1565 | 2.27, 2.44 | +1.6554e−4 | −1.8312e−5 | C |

[P] Freezing the donor cuts the H1 width magnitude by factors of 6.39 (N1) and 45.5 (SLy_SRq). SLy_SRq H1 reverses sign. The frozen remainder is the observed width at a fixed receiver and finite donor, with donor and receiver errors potentially coupled. The two certified H1 poles rule out both registered A and B readings for those modes.

## W phase and metric-response controls

[M] Own 401×8 throughout. `incoming_phase` uses the landed pointwise route and reverses all four signs. The largest \(\lvert\mathrm{Im}_{\rm in}+\mathrm{Im}_{\rm out}\rvert\) is \(9.76\times10^{-14}\) and the largest absolute Re change is \(1.74\times10^{-13}\). Cowling gives exactly zero printed Im and the expected zero or one native node in every case. Incoming residuals are ≤\(1.94\times10^{-14}\) and Cowling residuals ≤\(1.99\times10^{-16}\). `src/qnm/potential/potential_qnm_mod.f90:905–911,981–1030,2174–2179`, `w-*.log`.

| Model, mode | Incoming Re | Incoming Im | Cowling Re | Cowling Im | Cowling ΔRe |
|---|---:|---:|---:|---:|---:|
| N1 F | 0.725302151650 | −2.8019903e−7 | 2.518655491793 | 0 | +1.79335334 |
| N1 H1 | 3.573545156927 | −1.1501270e−6 | 4.258001962385 | 0 | +0.68445681 |
| SLy_SRq F | 1.405381387982 | +3.1867944e−6 | 3.502893589659 | 0 | +2.09751220 |
| SLy_SRq H1 | 5.204698104759 | +1.7918547e−5 | 6.008752502951 | 0 | +0.80405440 |

[M] The full-GR N1 F seed failed in the Cowling Müller search after 12 iterations. The same setup gave two positive dynamical seeds via the existing real QZ helper on \(\omega S_C=\omega^2 M-K\). The third sample verified the scaling to \(1.36\times10^{-14}\) or better on both stars. The existing root driver then converged to the zero-node N1 F. The N1 H1 pole had already converged and agreed with its QZ seed to printed precision. This isolated the missing F control to seed selection. `w-n1-cowling.log`, `w-n1-cowling-f.log`, `w-sly-cowling.log`, `tests/qnm/test_displacement_qnm.f90:145–174`.

## Resources and scratch evidence

[M] One job at a time under `/tmp/GRASS-suite.lock.d`, Release builds with `-j 2`, CTest with `-j 1`, one solver thread. Estimates preceded launches and used the band and per-node arrays at up to about 64,000 complex metric unknowns. Each watched job ran under `/usr/bin/time -l`. The sandbox denied its kernel query and `sysctl vm.swapusage`, so the table uses `wait4` and sampled aggregate RSS with a 10 GiB stop. Swapouts were 233160 before and after all 29 jobs with both samples. The manually interrupted job has its watchdog record. The watchdog bootstrap took a further 0.44 s wall and 0.36 s CPU with RSS unavailable. `job.sh`, `watch.cc`, `WATCH`, `watch-build.log`.

| Job group | Jobs | Max estimated GiB | Wall s | CPU s | Peak GiB |
|---|---:|---:|---:|---:|---:|
| Configure and builds | 8 | 1.20 | 86.93 | 117.76 | 0.626 |
| EOS generation | 1 | 0.25 | 0.15 | 0.04 | 0.008 |
| K0 | 2 | 1.20 | 16.67 | 16.23 | 0.441 |
| K1 and trial compatibility | 2 | 1.20 | 3.77 | 3.35 | 0.439 |
| Node diagnosis | 3 | 1.20 | 19.40 | 18.79 | 0.424 |
| Aborted seed-parser job | 1 | 2.20 | 175.95 | 174.51 | 0.560 |
| M1 own 201 | 2 | 1.20 | 13.40 | 13.04 | 0.426 |
| M1 own 401 | 2 | 2.20 | 43.02 | 42.70 | 0.835 |
| M1 own 801 | 2 | 5.00 | 48.74 | 48.34 | 1.641 |
| M1 frozen | 2 | 2.50 | 24.98 | 24.71 | 0.844 |
| W incoming | 2 | 4.50 | 67.21 | 66.68 | 0.804 |
| W Cowling, including failed seed | 3 | 2.50 | 10.33 | 9.89 | 0.230 |
| Watched total | 30 | 5.00 | 510.55 | 536.04 | 1.641 |

[M] Raw commands and stdout are in `build-test/il_m0/logs/`. Reduction is `ruby build-test/il_m0/reduce.rb`. `bash measure.sh m1 <n1|sly>` runs the ladder and `incoming` and `cowling` select W. The first N1 401 job received empty seeds because macOS awk required parentheses around a ternary in `print`. The corrected parser and `m1-resume` reused the successful 201 roots. Some early `IL_SETUP` maxima included unwritten dry cells. The final wet-mask readout gives \(\kappa^2=0\) on both 401 backgrounds. `invalid-seed-n1-401.log`, `w-{n1-cowling-f,sly-cowling}.log`, `src/qnm/potential/potential_qnm_mod.f90:1393–1405`.

[P] Reuse search was `rg -n 'make_trial_functions|radial_family|project_pointwise|sign_changes|dominant_trial_degree|real_generalized_eigenpairs|run_job|survey_seeds|root_match|aggregate_bytes|wait4|dot_product' src tests records/qnm/il_pert_ladder_evidence`. No new Fortran procedures. The scratch test branch extends the existing setup and `root_at`, QZ seeding follows `test_displacement_qnm.f90:145–174`, and the readout extends existing `project_pointwise` and `dominant_trial_degree`. Scratch `read_pole` and `run_case` adapt `dispatch.py:26,54–72`. Ruby `read_case` adapts `dispatch.py:21–33` and `reduce.py:33–47`, and `overlap` uses the normalized inner product in `tests/neutral/test_m0_radial.f90:251`. Watchdog `interrupt`, `tree_rss`, `seconds` and `main` port `watch.py:33–91` to C++ for the no-Python run. `scratch.patch` passes `git apply --check` and the ordinary trial-function CTest passed 265/265.

## Scope of the decision

[P] The spherical repair decision remains unresolved. The two F candidates fall between the width bars on magnitude alone. Phase reversal and Cowling establish sensitivity to the metric response. The donor dependence also establishes sensitivity to the background. Attribution within the shared metric, the IL projections and the background discretization remains open.

[H] The F crossing's location and sensitivity to the donor point to the near-centre donor/receiver interface. The experiment concerns repair routes on a sphere. Rotating damping, survey admission and reflected branches, the precise centre mechanism, and continuum extrapolation with independently refined donor and receiver remain unchecked.

## Dispatcher reading (2026-11-23)

[M] Table rows checked against the raw `IL_POLE` lines of `m1-*.log`, `k1.log`, `w-sly-incoming.log`: identical.

[M] Same frozen 1601 -> 401 donor, same radial modes, two closures (displacement values from
`records/qnm/qnm_lorenz_spurious_im.md:55`):

| Mode | Displacement Im | IL Im | Ratio |
|---|---:|---:|---:|
| N1 F | -1.142e-6 | +3.70e-8 | 31 |
| N1 H1 | -5.341e-5 | +1.80e-7 | 297 |
| SLy_SRq F | -1.733e-4 | -6.60e-7 | 263 |
| SLy_SRq H1 | +1.331e-4 | +3.94e-7 | 338 |

[P] Registered classes stand as the lane assigned them (H1: C; F: not established, because the own-donor
eigenfunction has one extra sign change inside the first two shells, absent on the frozen donor). Neither
registered A nor B occurred. The IL width falls at order 2.1-2.4 on own grids and drops further on the accurate
donor; the displacement width does not drop on the accurate donor. Reading: most of the displacement closure's
spurious Im is specific to that closure; the IL remainder behaves as a second-order discretisation error with a
large background share. Not shown: that the IL remainder converges to zero (three grids, one frozen donor), nor
anything about rotation.

Evidence: `qnm_il_m0_sphere_evidence.tar.zst` (logs, namelists, scripts, `scratch.patch`).
