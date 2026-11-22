# Angular resolution floor measurements

2026-11-21. Measured on GRASS `d2b3340` with gama product quadrature, frozen CI panel, Release gfortran, Accelerate, one thread.
Scratch inputs and commands are in `/private/tmp/grass-gamma-g4.oVITZ81M/floor.sh`, with per-job output in `logs/floor`.
At LMAX 10, projecting a polynomial source of degree ≤20 against the even basis requires quadrature through degree 40. Gauss–Lobatto reaches that degree at MDIV 22. The gama rule represents sources of degree ≤20 at MDIV 21. These polynomial statements give no bound on the higher multipoles of a rotating model.

## Equilibria

Each pair or tuple reads (M, Rₑ) at axis 1 and (M, Rₑ, Ω, J, T/|W|) at the rotating axes. Angular ppm are signed against MDIV 101 at the same SDIV. Radial ppm are signed 801/401 minus one at fixed MDIV.
N1 uses ε̄ = 0.144384. SLy_SRq uses e_c = 2e15 g cm⁻³, with EOS table MD5 `ce6cc60a31ca995b20888d2f55ba76ce`. Both use uniform rotation and `SHOOT_FIX2_RP`. The spherical reference at R/640000 (`/tmp/grass-tide-offset.cmfTLmzV/mdiv_logs/s1_ref_640000.log`) is M = 0.0563432254380232603, R = 0.385730911444912672 in code units.

| EOS | Axis | MDIV | Angular ppm 401 | Angular ppm 801 | Radial ppm | Spherical vs TOV ppm 401 → 801 |
|---|---:|---:|---:|---:|---:|---:|
| N1 | 1.00 | 23 | +6.66134e-10/+0 | +6.66134e-10/+2.22045e-10 | +3.59427/+14.1106 | -5.06907/-18.7657 → -1.47481/-4.65528 |
| N1 | 1.00 | 27 | +1.9984e-09/+2.22045e-10 | +4.44089e-10/+2.22045e-10 | +3.59427/+14.1106 | -5.06907/-18.7657 → -1.47481/-4.65528 |
| N1 | 1.00 | 31 | +1.9984e-09/+4.44089e-10 | +8.88178e-10/+6.66134e-10 | +3.59427/+14.1106 | -5.06907/-18.7657 → -1.47481/-4.65528 |
| N1 | 1.00 | 41 | +0/-3.33067e-10 | -1.55431e-09/-3.33067e-10 | +3.59427/+14.1106 | -5.06907/-18.7657 → -1.47481/-4.65528 |
| N1 | 1.00 | 101 | +0/+0 | +0/+0 | +3.59427/+14.1106 | -5.06907/-18.7657 → -1.47481/-4.65528 |
| N1 | 0.99 | 23 | +0.00857173/+0.0123985/+1.3509/+1.37777/+2.71414 | +0.0148825/+0.0326799/-0.421621/-0.406802/-0.653663 | +6.38649/+17.3157/-242.554/-210.6/-463.095 | — |
| N1 | 0.99 | 27 | +0.00208447/+0.00453393/+0.487255/+0.494905/+0.979655 | -0.00544579/-0.00673736/+0.654528/+0.651532/+1.24651 | +6.37265/+17.2841/-240.614/-208.659/-459.462 | — |
| N1 | 0.99 | 31 | -0.0020035/-0.000442886/-0.0593154/-0.0637458/-0.117968 | +0.00459934/+0.0120797/-0.400325/-0.399818/-0.718392 | +6.38678/+17.3079/-241.123/-209.151/-460.329 | — |
| N1 | 0.99 | 41 | -0.00257743/-0.00196588/-0.214256/-0.220903/-0.429676 | -0.00280814/-0.00321089/+0.0978056/+0.0935737/+0.175141 | +6.37995/+17.2941/-240.47/-208.501/-459.125 | — |
| N1 | 0.99 | 101 | +0/+0/+0/+0/+0 | +0/+0/+0/+0/+0 | +6.38018/+17.2954/-240.782/-208.815/-459.729 | — |
| N1 | 0.80 | 23 | -0.515132/+1.44401/+2.37899/+0.0704953/+7.76721 | -1.57826/+0.751668/-1.17604/-4.7913/-2.70992 | +10.2001/+16.6611/-21.5051/+16.7138/-14.3738 | — |
| N1 | 0.80 | 27 | -1.13995/+0.856055/-0.875901/-3.03811/-2.16463 | -0.400865/+1.16008/+2.25944/+0.798231/+5.8879 | +12.0024/+17.6575/-14.8149/+25.4122/+4.1557 | — |
| N1 | 0.80 | 31 | +0.216004/+1.07015/-3.81805/-5.37352/+2.43468 | -0.316686/+0.846382/+0.527091/-0.546478/+2.88243 | +10.7306/+17.1297/-13.6051/+26.4029/-3.44906 | — |
| N1 | 0.80 | 41 | -1.21807/-0.989744/+4.32492/+3.36291/-1.53754 | +0.0390155/+0.533218/+1.21309/+0.75262/+3.92025 | +12.5204/+18.8765/-21.062/+18.9654/+1.56097 | — |
| N1 | 0.80 | 101 | +0/+0/+0/+0/+0 | +0/+0/+0/+0/+0 | +11.2633/+17.3535/-17.9502/+21.5757/-3.89681 | — |
| SLy_SRq | 0.80 | 23 | +0.185056/+0.554909/+2.38173/+2.9546/+7.99646 | -2.36628/+1.30112/+2.4618/-4.71804/+7.12092 | +6.91457/+12.3759/-11.0586/+12.9574/+13.494 | — |
| SLy_SRq | 0.80 | 27 | -0.805741/+1.04878/+8.59364/+3.02123/+14.6616 | -1.34139/+1.06839/+0.671398/-3.94314/+4.03988 | +8.93028/+11.6493/-19.0608/+13.6657/+3.7478 | — |
| SLy_SRq | 0.80 | 31 | +2.25275/+0.662179/+0.586739/+2.95207/+5.01652 | -0.892527/+0.649859/+0.827832/-2.13734/+3.45115 | +6.32063/+11.6174/-10.8976/+15.5407/+12.8042 | — |
| SLy_SRq | 0.80 | 41 | -3.75183/+1.19819/-4.70855/-12.519/-3.61812 | -0.488324/+0.324795/+0.270789/-1.30958/+1.42669 | +12.7295/+10.7563/-6.15941/+31.84/+19.4145 | — |
| SLy_SRq | 0.80 | 101 | +0/+0/+0/+0/+0 | +0/+0/+0/+0/+0 | +9.46593/+11.6297/-11.1387/+20.6302/+14.3695 | — |

## Static tide

Two-amplitude k₂ at the primary match (s = 0.6), with an outer node at s = 0.7 and MDIV−1 rays. Wolfram TOV reference k₂ = 0.0738907404656207. The signed difference is computed k₂ minus reference k₂.

| MDIV | SDIV | k₂ | Δk₂ | Relative error | Wall s | Peak GiB |
|---:|---:|---:|---:|---:|---:|---:|
| 23 | 401 | 0.0739027549368635 | +1.2014471e-05 | +1.6259779e-04 | 1.30 | 0.187 |
| 23 | 801 | 0.0738937004218662 | +2.9599562e-06 | +4.0058554e-05 | 1.90 | 0.367 |
| 31 | 401 | 0.0739027549368577 | +1.2014471e-05 | +1.6259779e-04 | 1.88 | 0.319 |
| 31 | 801 | 0.0738937004218543 | +2.9599562e-06 | +4.0058554e-05 | 2.87 | 0.636 |
| 41 | 401 | 0.0739027549368403 | +1.2014471e-05 | +1.6259779e-04 | 2.71 | 0.537 |
| 41 | 801 | 0.0738937004218469 | +2.9599562e-06 | +4.0058554e-05 | 4.34 | 1.075 |

| MDIV | k₂ (801−401) | Relative radial change | Relative error of (4k₂₈₀₁−k₂₄₀₁)/3 |
|---:|---:|---:|---:|
| 23 | -9.0545150e-06 | -1.2251932e-04 | -7.8785813e-07 |
| 31 | -9.0545150e-06 | -1.2251932e-04 | -7.8785831e-07 |
| 41 | -9.0545150e-06 | -1.2251932e-04 | -7.8785837e-07 |

## Rotating IL f-mode

Used the rotating fixture settings at SDIV 401, axis 0.99, m = 2, n_mu = 6, j_max = 8, k_max = 1. Each solve starts from the fixture seed (1.6617129003, 8.2220573e−4). Relative changes divide each frequency component by its own MDIV 101 value. All roots were admitted with equatorial and polar node counts (0,0), and reduced residuals ≤2.818e−16.

| MDIV | Re ω | Im ω | Relative Re | Relative Im | Wall s | Peak GiB |
|---:|---:|---:|---:|---:|---:|---:|
| 23 | 1.415419371148 | 0.0003431267715511 | -1.7301060e-07 | -1.0042868e-06 | 8.58 | 0.554 |
| 31 | 1.415419627096 | 0.0003431271168802 | +7.8174698e-09 | +2.1306681e-09 | 8.64 | 0.554 |
| 41 | 1.415419653928 | 0.0003431271588465 | +2.6774533e-08 | +1.2443604e-07 | 8.55 | 0.556 |
| 101 | 1.415419616031 | 0.0003431271161491 | +0.0000000e+00 | +0.0000000e+00 | 8.69 | 0.562 |

## Floor

| MDIV | Largest B1 angular ppm at 801 | Absolute B2 error at 801 (≤1e−6) | Max. B3 relative change (≤1e−7) |
|---:|---:|---:|---:|
| 23 | 7.12092 (SLy_SRq 0.80) | 2.9599562e-06 | 1.0042868e-06 |
| 27 | 5.887897 (N1 0.80) | — | — |
| 31 | 3.45115 (SLy_SRq 0.80) | 2.9599562e-06 | 7.8174698e-09 |
| 41 | 3.920249 (N1 0.80) | 2.9599562e-06 | 1.2443604e-07 |
| 101 | 0 (SLy_SRq 0.80) | — | 0.0000000e+00 |

None of the jointly tested MDIV values meets all three bars. MDIV 27 has equilibrium data only. The IL fixture was measured only at SDIV 401.
Equilibrium peak RSS 0.058 GiB, tide 1.075 GiB, IL 0.562 GiB.

At SDIV 801 the largest equilibrium discrepancy at MDIV 41 is +3.920249 ppm in N1 T/|W| at axis 0.80. The SLy_SRq J and T/|W| differences at that grid are −1.30958 and +1.42669 ppm. The spherical angular differences are at roundoff, while the SDIV 401 → 801 changes are +3.59427 and +14.1106 ppm in M and Rₑ.

The tide varies by at most 2.33e−14 in k₂ across MDIV at fixed SDIV. Its 801 error is +2.960e−6 in k₂ or +4.006e−5 relative. The observed radial change accounts for the much larger difference between the two resolutions. The Richardson value is descriptive. The floor criterion uses the measured 801 value.

All 50 jobs returned status 0. The locked batch took 57.48 s with zero host swapouts.
