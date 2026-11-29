# χ = .55 displacement pole grid discriminator

[M] 2026-11-29, GRASS bedea6e, MPA1_SR, GR, uniform rotation, GREEN_CELL, M_b target 2 M☉. The 801 × 8 control at (8,3) reproduced every printed digit of the ladder direct and survey Re and Im.
[M] RAYS used 801 × 16 on the archived 801 × 41 equilibrium, χ = 0.5499993777500881. RADIAL used 1601 × 8 on a new 1601 × 41 equilibrium, v3 χ=.50 warm start, χ achieved 0.5499993777483529, final update 9.184e−13, a marginal pass at the 1e−12 equilibrium tolerance. Both used refinement 1.
[M] RADIAL restart SHA-256 **4e50f52807be8476c87d9361d71e0db9007f596f6cc280e3ae44498a554b4193**. Input and donor manifests, including Green hashes, are in the evidence.

[M] Six direct Müller solves with their set's archived root, seed × (1, 1.001, .999), 1e−10 tolerance and 30-iteration cap. Six production ellipse-3 surveys for Re [2.25, 2.36], Im [−0.05, 0.02]. Each restart round-tripped byte for byte.
[M] Seeded-root departure d = |Im − TT|/TT. The registered d₀ was 21.6%, 105%, 227% for (7,3), (8,3), (10,2). Signed changes use the matching ladder row and are in code units.

| Grid | Set | d | d/d₀ | ΔRe | ΔTT | Leading ℓ | In-window roots |
|---|---|---:|---:|---:|---:|---:|---:|
| RAYS | (7,3) | 0.5433% | 0.02515 | −3.51972e−5 | −7.60524e−8 | 4 | 2 |
| RAYS | (8,3) | 0.5672% | 0.00540 | −8.27231e−5 | +3.91479e−7 | 0 | 1 |
| RAYS | (10,2) | 0.5782% | 0.00255 | −1.82448e−4 | +1.12215e−6 | 0 | 1 |
| RADIAL | (7,3) | 22.4485% | 1.03928 | +1.46923e−6 | −2.70268e−9 | 0 | 1 |
| RADIAL | (8,3) | 105.8359% | 1.00796 | +1.43489e−6 | −2.62329e−9 | 0 | 1 |
| RADIAL | (10,2) | 228.1465% | 1.00505 | +1.36707e−6 | −2.34810e−9 | 2 | 1 |

[M] The extra RAYS (7,3) root was 2.326191576196 + 2.075246506e−7 i, ℓ=4 led, with four equatorial nodes. It passed the production survey certificate. All six seeded roots passed the direct certificate and matched a survey root within 1.113e−12. Surveys reported zero incomplete windows and 591–1402 model-polish refusals.
[D] **RAYS-RESOLUTION.** All three RAYS ratios were ≤0.5 on the fixed equilibrium. All three RADIAL ratios exceeded 1. The RAYS (7,3) seeded root's ℓ=0 Gram fraction fell from 0.746 to 0.256, qualifying its identification as F. Survey completeness is unverified.

[M] Variant jobs used 664.155 s wall and 660.480 s CPU in total. Peak RSS was 5.850 GiB RAYS and 5.141 GiB RADIAL, with zero swapouts. No new Fortran procedures. The archived ladder driver, direct solve, survey and TT routines were reused.

[Root TSV](trial_grid_high_spin.tsv) · [Evidence and replay](trial_grid_high_spin_evidence.tar.zst) · [MD5](trial_grid_high_spin_evidence.md5)
