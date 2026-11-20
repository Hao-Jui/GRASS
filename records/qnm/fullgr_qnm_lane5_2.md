# Full-GR QNM lane 5 — job costs and endpoint checks

[Continuation and method](fullgr_qnm_lane5.md). RSS from `/usr/bin/time -l`, except a killed job uses watched process-group peak.

## Continuation costs

| Job | Wall s | Peak RSS B | Swapouts delta | Exit |
|---|---:|---:|---:|---:|
| p_940000 | 94.45 | 2918924288 | 0 | 0 |
| m_940000 | 90.58 | 2918842368 | 0 | 0 |
| p_910000 | 93.30 | 2918858752 | 0 | 0 |
| m_910000 | 100.31 | 2918940672 | 0 | 0 |
| p_880000 | 105.26 | 2918875136 | 0 | 0 |
| m_880000 | 101.70 | 2918924288 | 0 | 0 |
| p_840000 | 104.91 | 2918907904 | 0 | 0 |
| m_840000 | 88.15 | 2918809600 | 0 | 1 |
| p_800000 | 92.88 | 2918891520 | 0 | 0 |
| p_760000 | 121.39 | 2918809600 | 0 | 0 |
| p_720000 | 204.69 | 2918793216 | 0 | 0 |
| p_680000 | 207.08 | 2918793216 | 0 | 0 |
| p_640000 | 242.27 | 2913107968 | 0 | 0 |
| p_600000 | 160.75 | 2918744064 | 0 | 0 |
| p_591875 | 203.52 | 2918891520 | 0 | 0 |

### G6 — Nonzero-frequency extrapolation and neutral comparison

Last three admitted m = +2 roots have Ω_e 0.9057940829218032,
0.9186331466411574, 0.9195414708246118 and Re omega -0.16671257339651,
-0.24953809859374, -0.25747975671725. In t = Ω_e − 0.9195414708246118,
the interpolating quadratic is -166.732871 t² - 8.89464543 t - 0.257479756717.
Its discriminant is -92.6066389, so the quadratic has no real zero.

Branch endpoint: equilibrium endpoint bracket [0.591250, 0.591875], Ω_e/Ω_K 0.98368787 at last admitted axis. The QNM solver was used at nonzero frequency.

A least-squares line through the same three Re roots crosses at Ω_e 0.8803019988480114.

Admitted roots bracket the sign change between axes 0.72 and 0.68, Ω_e 0.8435945490200378 and 0.880343664450099. Linear interpolation of this bracket gives Ω_e 0.863913402444153. Admission did not end the branch before that bracket.

Existing `physical_f_mode_driver.f90:29–43,57–63`, fixed-background 401 x MDIV 21, m = 2, trials (3,1). Its ε_bar is K_geo × (1.61930347e-18) × e_c for N=1. The printed Ω_bar is divided by √0.161930347 to return to QNM code units. After seeding with the built-in reference, subsequent candidates use the closest evaluated coefficient vector. Evidence: [neutral.log](fullgr_qnm_lane5_evidence/neutral.log).

| Job | Wall s | Peak RSS B | Swapouts delta | Exit |
|---|---:|---:|---:|---:|
| g6_neutral_1 | 1.91 | 215351296 | 0 | 0 |
| g6_neutral_2 | 1.76 | 215384064 | 0 | 0 |
| g6_neutral_3 | 1.75 | 215400448 | 0 | 0 |
| g6_neutral_4 | 1.73 | 215351296 | 0 | 0 |
| g6_neutral_5 | 1.79 | 215351296 | 0 | 0 |
| g6_neutral_6 | 1.75 | 215384064 | 0 | 0 |

| Axis | Ω_e | Signed neutral residual | Null residual | Max candidate overlap | Continuity | Surface |
|---:|---:|---:|---:|---:|---:|---:|
| 0.660000000000 | 0.895382113699 | 3.51064041e+01 | 1.828e-01 | 0.981661 | 4.226e-01 | 5.360e-02 |
| 0.680000000000 | 0.880344615919 | 1.42055912e+01 | 1.212e-01 | 0.983221 | 1.958e-01 | 3.063e-02 |
| 0.700000000000 | 0.863322365689 | 2.07850754e+00 | 1.478e-02 | 0.990745 | 6.739e-02 | 1.010e-02 |
| 0.704920232470 | 0.858735646724 | -2.72757544e-01 | 1.586e-03 | 0.999999 | 5.988e-02 | 1.748e-02 |
| 0.705118303867 | 0.858546556987 | -8.36734635e-02 | 4.924e-04 | 0.999632 | 6.008e-02 | 1.718e-02 |
| 0.720000000000 | 0.843611177217 | -6.04335310e+00 | 2.020e-02 | 0.995066 | 8.638e-02 | 4.806e-02 |

Neutral sign bracket Ω_e 0.8587356467236898–0.8633223656890794; secant
estimate 0.8592677271818315. This lies 0.00465 below the interpolation
between the measured QNM sign endpoints and 0.02103 below the last-three
linear extrapolation. The closest sampled stationary eigenvalue to zero
has continuity 0.06008. The production guard is 0.05
(`tests/CI/para_panel.f90:57`, `src/neutral/neutral_constraint_mod.f90:230`).
A production-qualified neutral point and its trial-space and grid shifts
remain unverified. The bracket used 10.69 s of measured wall time.

## Final-model checks

Use the fastest admitted m = +2 model (axis 0.591875, Omega_e 0.919541470824612), so G3–G5 and G7–G8 refer to the same root and the G8 comparison has a G4 scale. Evidence: [checks.log](fullgr_qnm_lane5_evidence/checks.log).

### G3 — QNM angular resolution

| n_mu pair | Refined omega | Relative Re change (bar 1e-4) | Relative Im change | Wall s | Peak RSS B | Swapouts delta | Exit |
|---|---|---:|---:|---:|---:|---:|---:|
| 10 vs 8 | -0.26641581845337 - 7.9647006911566e-08 i | 0.0347059 | 0.146655 | 307.04 | 4532977664 | 0 | 0 |
| 12 vs 10 | -0.27203796528813 - 8.564892795451e-08 i | 0.0211029 | 0.0753565 | 490.75 | 6516310016 | 0 | 0 |

Both refined roots converged in 8 Müller iterations. Isolation was
5.044e7 and 4.013e7, reduced residual 1.576e-12 at n_mu 12, with
real admission margins 0.3007 and 0.3018. The 12 vs 10 real shift
exceeds the registered bar by a factor of 211.

**STOP G3.** Proposed ruling: implement the P3 in-place complex band
solve and reopen the angular-resolution check on this matched background.
The fastest 401 x 8 frequency is provisional until it meets the angular bar.

G4 (matched radial pair), G5 (equilibrium angular comparison), G7 (exact
conjugation) and G8 (naive surface weight) remain unverified after the
registered stop. The rapid-rotation radial order remains undetermined.

## Scan job accounting

First batch before parser recovery. Retries and remaining probes are in the main costs table.

| Job | Wall s | Peak RSS B | Swapouts delta | Exit |
|---|---:|---:|---:|---:|
| shedding_1 first | 0.45 | 16056320 | 0 | 0 |
| shedding_2 first | 0.20 | 15761408 | 0 | 0 |
| shedding_3 first | 0.20 | 15777792 | 0 | 0 |
| shedding_4 first | 0.21 | 15761408 | 0 | 0 |
| shedding_5 first | 0.21 | 15777792 | 0 | 0 |
| shedding_6 first | 0.22 | 16531456 | 0 | 1 |

Usable equilibrium bracket 0.591875 vs failed diagnostic 0.591250. Measured sub/super-Kepler values at 0.591875/0.560000; linear interpolation through those values gives axis 0.584255. A surface diagnostic failure inside the physical bracket leaves the exact shedding model unverified.

## Scope and resources

Maximum time(1) peak RSS 6516310016 B, total reported swapouts delta 0. The QNM driver reports isolation at each computed root; the frequency census for neighboring roots remains unverified. Physical mass shedding, continuum admission, and the rapid-rotation radial order are unverified. Lorenz ratio, TT ratio and rcond were recorded as measurements.

New Fortran procedures: none. Reuse search and nearest bodies are in the main record. Source edits are confined to `tests/qnm/test_potential_qnm.f90` and `tests/qnm/potential_qnm_rapid.nml`.

## Dispatcher runs after the stop (2026-11-19) [M]

Same binary (8317f10), `single`/`conjugate`/`naive` modes, m = +2, 401 x 8 unless stated, one job at a time.
Angular resolution at intermediate models (n_mu 10 against 8, seeded with the n_mu 8 root):

| Axis | Omega_e/Omega_K | n_mu 10 root | Re change | Im change | Wall s | Peak B |
|---:|---:|---|---:|---:|---:|---:|
| 0.88 | 0.4595 | 0.69402650728261 + 8.7507529e-06 i | 1.4e-6 relative | 1.3e-3 relative | 161.4 | 4535189504 |
| 0.72 | 0.7512 | 0.068867932513375 + 3.867e-11 i | 1.9e-7 absolute (2.8e-6 relative) | not resolved (1.30e-10 -> 3.9e-11) | 204.8 | 4523540480 |

Re omega is angularly converged up to 0.75 Omega_K; the G3 miss (3.5 %, 2.1 %) is confined to 0.75-0.98 Omega_K (not
located). Ruling on the proposed complex band solve: not funded (error x0.61 per +2 in n_mu at 0.984 Omega_K).

Remaining registered checks, run at axis 0.72 (Omega_e 0.8435945490, Re omega 0.068867741, the last model with a
verified angular resolution) instead of the fastest model:

| Check | Setting | Root | Result |
|---|---|---|---|
| G4 | 201 x 8, axis 0.72005638 (Omega_e 0.8435945120, matched to 4.4e-8) | 0.069069109150 - 6.34e-10 i | Re change 2.01e-4 absolute = 2.9e-3 of the local Re omega: MISS of the 5e-4 relative bar; 1.2e-4 of the nonrotating frequency (stage 4 at axis 0.99: 1.19e-4 relative, 1.7e-4 absolute). 163 s, 1.46 GB |
| G5 | MDIV 41, axis 0.72007104 (Omega_e 0.8435945335, matched to 1.8e-8) | 0.068951942465 + 7.0e-11 i | Re change 8.4e-5 absolute, 0.42 of the G4 change: the equilibrium's angular grid is not the limiting error. 244 s, 2.92 GB |
| G7 | `conjugate`, Muller 1e-12 | +2: 0.068867741600597 + 9.93648e-11 i; -2: -0.068867741244826 + 9.93806e-11 i | gap 5.17e-9 of abs(omega): MISS of the 1e-9 bar; 3.6e-10 absolute, 60 x the stagnation spreads (6.1e-12, 1.7e-12). 367 s, 2.91 GB |
| G8 | `naive` surface weight | 0.073731982012 + 1.30e-8 i | Re change 4.86e-3 absolute (7.1 %), 24 x the G4 change: PASS |

Both misses are relative bars applied where Re omega is 4 % of the nonrotating frequency; the absolute changes are at
the slow-rotation level. They stay recorded as misses. Im omega at axis 0.72 takes +1.3e-10, +3.9e-11, -6.3e-10,
+7.0e-11, +9.9e-11 across these settings: the growth/damping rate near the zero crossing is below the solver's
resolution; only its smallness is established. Order of radial convergence at rapid rotation: undetermined (ruling).
