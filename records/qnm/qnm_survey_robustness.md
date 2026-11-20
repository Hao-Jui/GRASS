# Robustness of the 401×8 m=0 band survey

_Detached base `7e052c7`, 2026-11-20. [M] measured, [P] arithmetic, interpretation or fixed protocol._

[M] Known answer from `rg '^DRV_SURVEY root|^Q5_TOTAL|^Q5_CERT|^ *197.77 real' "$D/followup401/survey8.log"`. F through H5, 152 true evaluations, 197.77 s total, no incomplete windows. Highest root 10.592500593 + 2.0537805e-5 i with estimate 1.096e-8 against 1.200e-8. [401×8 record](qnm_survey_diagnosis.md#4018-follow-up-2026-11-20)

[P] Rule R uses 401×8 and the stored quadratic coefficient form. Use (8,0) when spherical and (8,3) initially when rotating. If Gram cond₂ exceeds 1e15, try (8,2) then decrement the radial order. Never exceed radial order 8. Use 12 equal windows on [0.3,11.6], nested degrees 6/12 with cap 12, candidate matching in both directions within 0.02 half-width and held-out limit 0.02. Certify with at most three true evaluations and locality 1e-3 half-width, no stagnation. Use max(1e-10,4n) with the prior log-linear anchors, n = (4.22644e-11, 6.90792e-12, 7.39509e-11, 3e-9). Bisect once on failure and flag failed children. [Q5 and follow-up](qnm_survey_diagnosis.md#q5-noise-aware-survey-and-cost)

The disposable source and logs live in `$S`, with `D=/private/tmp/claude-501/-Users-horay-ptmp-GRASS/7b9f980c-6b04-4847-963a-de3beb916ebc/scratchpad/survey_diag` and `S="$D/robust401"`. Commands run from `$S`, serially, under `/usr/bin/time -l` with `VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 GFORTRAN_UNBUFFERED_ALL=1`. Build with `/bin/zsh ./build_diagnostics.zsh`.

[M] The reference setup guard compared both the Gram condition and the small-pencil residual at archived roots. The initial harness also needed a scratch `Cont/` (`src/core/sphere_mod.f90:217`). Reusing the prior `model_at` restored Gram cond₂ from 6.917e11 to 8.645e11 and reduced max |μ| at the six frequencies from 11.35 to 5.262e-6. See `refs_missing_cont.log`, `refs_background_mismatch.log`, `old_setup.log` and `refs.log`. The stopped trial used the mismatched setup and contributes no survey result.

## S1. Rotation on the stable side

[M] `./qnm_diag ref neutral_N1_K100 2e15 1` reconstructed the six archived vectors with one true evaluation at each logged root. `./qnm_diag band neutral_N1_K100 2e15 0.99` and `./qnm_diag band neutral_N1_K100 2e15 0.80` used those vectors and the trial-set fallback. Logs `refs.log`, `s1_axis099.log`, `s1_axis080.log`.
[P] The supplied `mode_overlap` uses target-model weights and evaluates the archived monopole trial combination on the target fitted grid. Associate each reference with the root with largest overlap among roots for which that reference is dominant, requiring overlap ≥0.7 for an assignment. The other roots and their largest overlaps are listed separately. Δ is fractional change in Re ω versus that same reference.
[P] ξʳ counts use the existing `sign_changes` on the normalised real analytic trial profile at μ=1 and μ=0, on the pole and equator through their physical surfaces. The first diagnostic attempt passed eight angular points to the nine-point interpolator (`src/tool/toolkit_mod.f90:19,208–219`) and refused before sampling. The driver now uses the axis ratio and unit equatorial radius directly for these endpoints.
### Axis 0.99

[M] 17 certified roots, 6 radial representatives and 11 without an assigned radial partner, of which 0 lie below 2Ωₑ = 0.341182656. Gram path (8,3) 1.322e+17, (8,2) 6.340e+15, (7,2) 1.804e+14. Final (7,2), nt 42, Gram 1.804e+14.
[M] 187 true evaluations, 316.276 s survey and 334.46 s total. Incomplete windows [0.300000000, 0.770833333]. Highest root 10.56304316, 1.791e-6i, estimate 3.122e-9 / tolerance 1.165e-8, 73.2% headroom.

| Radial representative | Re ω | Im ω | Nodes pole/equator | Overlap | ΔRe ω (%) |
|---|---:|---:|---:|---:|---:|
| F | 0.719124562 | -6.875e-6 | 0/0 | 1.00000 | -0.850 |
| H1 | 3.544249390 | 6.128e-5 | 0/1 | 0.84584 | -0.819 |
| H2 | 5.427581535 | 4.148e-6 | 2/2 | 0.94002 | -0.387 |
| H3 | 7.178943803 | 5.884e-7 | 3/3 | 0.91913 | -0.370 |
| H4 | 8.882915312 | 1.074e-5 | 4/4 | 0.87672 | -0.330 |
| H5 | 10.563043162 | 1.791e-6 | 5/5 | 0.82688 | -0.278 |

| Re ω without assigned partner | Im ω | Nodes pole/equator | Largest radial overlap | Inertial edge |
|---:|---:|---:|---|---|
| 1.665365183 | 8.266e-4 | 0/0 | F, 0.01141 | above |
| 2.484440620 | 1.948e-7 | 0/1 | H1, 0.00021 | above |
| 3.576857968 | 1.185e-4 | 1/0 | H1, 0.58777 | above |
| 4.843438122 | 4.128e-7 | 1/2 | H2, 0.00188 | above |
| 5.358623678 | 9.115e-6 | 2/2 | H2, 0.35525 | above |
| 6.765322281 | 3.811e-7 | 2/3 | H3, 0.00625 | above |
| 7.099180520 | 2.065e-6 | 3/3 | H3, 0.39815 | above |
| 8.549446996 | 1.745e-7 | 3/4 | H4, 0.01470 | above |
| 8.799904939 | 7.806e-6 | 4/4 | H4, 0.48067 | above |
| 10.271067343 | -4.685e-7 | 4/5 | H5, 0.02755 | above |
| 10.475438680 | -8.904e-6 | 5/5 | H5, 0.55772 | above |

### Axis 0.80

[M] 6 certified roots, 2 radial representatives and 4 without an assigned radial partner, of which 0 lie below 2Ωₑ = 1.476263162. Gram path (8,3) 2.282e+17, (8,2) 9.870e+15, (7,2) 2.784e+14. Final (7,2), nt 42, Gram 2.784e+14.
[M] 505 true evaluations, 844.640 s survey and 862.19 s total. Incomplete windows [0.300000000, 0.770833333], [0.770833333, 1.241666667], [1.241666667, 1.712500000], [3.595833333, 4.066666667], [5.008333333, 5.479166667], [5.479166667, 5.950000000], [5.950000000, 6.420833333], [6.891666667, 7.362500000], [7.362500000, 7.833333333], [7.833333333, 8.304166667], [8.304166667, 8.775000000], [8.775000000, 9.245833333], [9.245833333, 9.716666667], [9.716666667, 10.187500000], [10.187500000, 10.658333333], [10.658333333, 11.129166667], [11.129166667, 11.600000000]. Highest root 5.47462150, 7.600e-7i, estimate 2.727e-11 / tolerance 1.000e-10, 72.7% headroom.

| Radial representative | Re ω | Im ω | Nodes pole/equator | Overlap | ΔRe ω (%) |
|---|---:|---:|---:|---:|---:|
| H1 | 2.956685337 | 6.006e-5 | 0/1 | 0.85373 | -17.261 |
| H2 | 4.531657560 | 1.295e-5 | 1/2 | 0.75439 | -16.830 |

| Re ω without assigned partner | Im ω | Nodes pole/equator | Largest radial overlap | Inertial edge |
|---:|---:|---:|---|---|
| 1.715885071 | 9.001e-4 | 0/0 | F, 0.22051 | above |
| 2.357645978 | 5.326e-5 | 0/1 | H1, 0.11916 | above |
| 3.645602553 | 9.582e-5 | 1/2 | H1, 0.52516 | above |
| 5.474621499 | 7.600e-7 | 2/3 | H3, 0.60156 | above |

[P] All six representatives at 0.99 lie within 2% of their nonrotating partners. The two strong counterparts at 0.80, H1 and H2, move down 17.261% and 16.830%, compared with 0.819% and 0.387% at 0.99. F and H3–H5 have no assigned counterpart at 0.80. Lower model error alone cannot certify this case: the child [6.891666667, 7.362500000] has held-out error 1.75325e-9, yet both candidates exhaust certification above tolerance.

## S2. F inside the inertial band

[M] `./qnm_diag lowest neutral_N1_K100 2e15 0.80` (`s2_lowest.log`) reran only the first window [0.3, 1.241666667] at bisection depth two. S1 returned 0 roots there with both children incomplete, which triggered S2. Stage 3c recorded Re ω = 0.60484430 and Re ω² = 0.36584 (`records/qnm/m0_rotating_qnm.md:117–125`). The inertial edge is 1.476263162.
[M] S2 returned 0 roots, used 127 true evaluations in 200.289 s survey and 217.60 s total. Incomplete [0.300000000, 0.535416667], [0.535416667, 0.770833333], [0.770833333, 1.006250000]. Highest root no certified root.
[P] No returned root clears the F overlap screen. A unique F could not be identified. Unresolved intervals limit the uniqueness test.
[M] The smallest certification estimate within 1% of archived F was 3.9911e-10 at 0.600127390, 2.4× its 1.6906e-10 tolerance (`rg '^Q5_CERT' s2_lowest.log`).

## S3. One per cent above neutral

[P] Nonrotating e_c = 1.01 × 2.590575300e15 = 2.616481053e15 g/cm³. The source is the 401-point radial neutral R_d root in `records/neutral/m0_radial.md:150`. At axis 0.80, e_c = 1.01 × 2.458308971187e15 = 2.48289206089887e15 g/cm³ from `records/qnm/m0_rotating_qnm.md:69–71`.
[M] `./qnm_diag unstable neutral_N1_K100 2.616481053e15 1` and `./qnm_diag unstable neutral_N1_K100 2.48289206089887e15 0.80` (`s3_nonrot.log`, `s3_rot.log`). Real windows as S1. The same window model uses centre and half-width rotated by ±i for search parameters [0.02,0.6]. The unchanged tolerance table uses Re ω, hence 1.690576e-10 near the imaginary axis. Only the nonrotating case also uses the seeded rule at the two imaginary radial-pencil locations.
[P] The classifier reuses the certification evaluation's metric response. Lorenz and TT ratios are those of `src/qnm/qnm_mode_mod.f90:697–700`. rcond is the metric solve's row-scaled real-embedding estimate (`src/perturbation/perturbation_grid_mod.f90:277–280,339–355`). Outer fraction is the fraction of squared transformed metric norm in the outer radial quarter. With λ = iω, the Q4 negative-real exterior poles are tested by the positive imaginary window.

### Nonrotating

[M] Gram path (8,0) 8.104e+11. Final (8,0), nt 9, Gram 8.104e+11. Radial pencil σ_F² = -2.3684831e-2 (status 0).
[M] `band` returned 5 roots in 174 true evaluations and 220.103 s. Incomplete [5.008333333, 5.479166667]. Highest root 11.11589988, 4.526e-5i, estimate 1.179e-8 / tolerance 1.200e-8, 1.8% headroom.
[M] `imag+` returned 1 root in 16 true evaluations and 19.434 s. Incomplete none. Highest root 0.00000000, 1.527e-1i, estimate 3.281e-11 / tolerance 1.691e-10, 80.6% headroom.
[M] `imag-` returned 1 root in 14 true evaluations and 16.073 s. Incomplete none. Highest root -0.00000000, -1.527e-1i, estimate 2.768e-11 / tolerance 1.691e-10, 83.6% headroom.
[M] `seed+` returned 1 root in 6 true evaluations and 7.116 s. Incomplete none. Highest root 0.00000000, 1.527e-1i, estimate 4.506e-11 / tolerance 1.691e-10, 73.3% headroom.
[M] `seed-` returned 1 root in 6 true evaluations and 7.463 s. Incomplete none. Highest root -0.00000000, -1.527e-1i, estimate 6.375e-12 / tolerance 1.691e-10, 96.2% headroom.

| Search | Related order | Re ω | Im ω | Nodes P/E | Stable ΔRe (%) | F overlap | Lorenz | TT | rcond(A) | Outer norm² fraction |
|---|---|---:|---:|---|---:|---:|---:|---:|---:|---:|
| band | H1 | 3.70214190e+0 | -7.08159842e-5 | 1/1 | +3.600 | 0.4292 | 3.93e-3 | 1.27e-12 | 1.88e-7 | 0.00000 |
| band | H2 | 5.69173229e+0 | -1.69038570e-5 | 2/2 | +4.461 | 0.1515 | 2.62e-3 | 4.53e-12 | 8.63e-8 | 0.00000 |
| band | H3 | 7.54683926e+0 | 2.61448036e-5 | 3/3 | +4.736 | 0.0415 | 3.25e-3 | 1.23e-10 | 4.61e-7 | 0.00000 |
| band | H4 | 9.34570015e+0 | -1.20216138e-5 | 4/4 | +4.863 | 0.0095 | 6.00e-3 | 3.06e-10 | 5.12e-7 | 0.00000 |
| band | H5 | 1.11158999e+1 | 4.52640524e-5 | 5/5 | +4.941 | 0.0017 | 9.73e-3 | 3.97e-9 | 6.39e-7 | 0.00000 |
| imag+ | F | 8.19015240e-21 | 1.52663842e-1 | 0/0 | — | 0.9994 | 6.77e-3 | 2.47e-11 | 1.04e-8 | 0.00000 |
| imag- | F | -6.51983137e-14 | -1.52663752e-1 | 0/0 | — | 0.9994 | 6.78e-3 | 7.81e-13 | 7.39e-7 | 0.00000 |
| seed+ | F | 4.10724342e-23 | 1.52663842e-1 | 0/0 | — | 0.9994 | 6.77e-3 | 2.56e-11 | 1.04e-8 | 0.00000 |
| seed- | F | -6.91413150e-13 | -1.52663752e-1 | 0/0 | — | 0.9994 | 6.78e-3 | 2.68e-11 | 7.39e-7 | 0.00000 |
[M] Real pencil references (σ, nodes): H1 3.70218016 found, H2 5.69147254 found, H3 7.54634207 found, H4 9.34409345 found, H5 11.11158763 found.
[M] Pencil seed magnitude 0.1538987681. Seed outcomes (status and roots): seed+ 0/1, seed- 0/1.
[P] Both nonrotating windows agreed with their seed roots to relative gaps 1.94e-11 and 4.90e-11. The only positive-imaginary certificate has zero nodes, F overlap 0.99936 and zero outer norm fraction at reported precision.

### Axis 0.80

[M] Gram path (8,3) 2.304e+17, (8,2) 9.728e+15, (7,2) 2.759e+14. Final (7,2), nt 42, Gram 2.759e+14. Inertial edge 1.607180381.
[M] `band` returned 4 roots in 499 true evaluations and 963.421 s. Incomplete [0.300000000, 0.770833333], [0.770833333, 1.241666667], [1.241666667, 1.712500000], [4.066666667, 4.537500000], [4.537500000, 5.008333333], [5.008333333, 5.479166667], [5.479166667, 5.950000000], [5.950000000, 6.420833333], [6.420833333, 6.891666667], [6.891666667, 7.362500000], [7.362500000, 7.833333333], [7.833333333, 8.304166667], [8.304166667, 8.775000000], [8.775000000, 9.245833333], [9.245833333, 9.716666667], [9.716666667, 10.187500000], [10.658333333, 11.129166667], [11.129166667, 11.600000000]. Highest root 3.79834811, 1.053e-4i, estimate 6.514e-12 / tolerance 1.000e-10, 93.5% headroom.
[M] `imag+` returned 0 roots in 39 true evaluations and 68.342 s. Incomplete [0.020000000, 0.310000000] in the positive magnitude parameter (statuses 0).
[M] `imag-` returned 0 roots in 39 true evaluations and 70.420 s. Incomplete [0.020000000, 0.310000000] in the positive magnitude parameter (statuses 0).

| Search | Related order | Re ω | Im ω | Nodes P/E | Stable ΔRe (%) | F overlap | Lorenz | TT | rcond(A) | Outer norm² fraction |
|---|---|---:|---:|---|---:|---:|---:|---:|---:|---:|
| band | largest H1 0.218 | 1.83381127e+0 | 9.54765873e-4 | 0/0 | — | 0.1964 | 2.77e-3 | 5.90e-1 | 2.91e-7 | 1.00000 |
| band | largest H1 0.131 | 2.51193046e+0 | 6.59023691e-5 | 0/1 | — | 0.0422 | 4.03e-3 | 4.68e-1 | 2.48e-7 | 1.00000 |
| band | H1 | 3.06826499e+0 | 7.06963322e-5 | 0/1 | +3.774 | 0.3677 | 4.28e-3 | 1.14e-1 | 2.14e-7 | 1.00000 |
| band | largest H2 0.513 | 3.79834811e+0 | 1.05252099e-4 | 1/2 | — | 0.2503 | 2.97e-3 | 1.27e-1 | 1.50e-7 | 1.00000 |
[P] 1 stable-order associations via the archived monopole overlaps. Δ is versus the S1 axis-0.80 representative when available.
[M] The rotating pair did not certify. The best estimates were 5.4191e-10 at +0.139743503i and 4.2568e-10 at -0.139742974i, against 1.6906e-10. Their Lorenz/TT ratios were 0.0246/0.0828 and 0.00820/0.0843.
[P] No extra positive-imaginary root certified on either model. The rotating interval +i[0.02,0.31] was incomplete. Pole locations at 401×8 and exclusion of roots inside incomplete intervals remain unverified. The near-unit outer fraction also appears at the negative-imaginary candidate and at rotating real-band roots, so it does not identify a pole by itself.

## S4. Second nonrotating polytrope

[M] `./qnm_diag band neutral_N1_K100 0.89164e15 1` (`s4.log`). The independent archived mass and first three frequencies are in `records/qnm/m0_radial_qnm.md:110`.
[P] For spherical comparisons, retain pencil roughness ≤0.1 in [0.3,11.6] as in the prior follow-up (`$D/followup401/qnm_survey_driver.f90:470`). Require both ray counts to match the pencil order and the real frequency gap to be ≤1%.
[M] Mass 1.40024174 M☉, pencil σ_F² = 1.2308492e+0 (status 0). (8,0), nt 9, Gram 1.050e+12. 5/5 pencil references found. 178 true evaluations in 210.457 s survey. Incomplete windows [11.129166667, 11.600000000].
[M] Highest root 10.11535314, 3.659e-6i, estimate 1.072e-9 / tolerance 7.138e-9, 85.0% headroom.

| Order | Pencil σ | Re ω | Im ω | Nodes pole/equator | ΔRe ω (%) | Estimate / tolerance |
|---|---:|---:|---:|---|---:|---|
| F | 1.109436425 | 1.109464805 | -7.902e-6 | 0/0 | +0.00256 | 1.045e-11 / 1.429e-10 |
| H1 | 3.041060812 | 3.041053865 | -1.135e-6 | 1/1 | -0.00023 | 2.971e-14 / 1.000e-10 |
| H2 | 4.549084205 | 4.549123018 | -9.087e-7 | 2/2 | +0.00085 | 1.553e-14 / 1.000e-10 |
| H3 | 5.978555297 | 5.978765693 | -3.650e-6 | 3/3 | +0.00352 | 1.228e-12 / 1.000e-10 |
| H4 | 7.373268164 | 7.373755413 | 1.325e-5 | 4/4 | +0.00661 | 5.920e-12 / 3.553e-10 |
[M] Other certified roots (Re ω, Im ω, pole/equator nodes): (8.750059410, -1.250e-5i, 5/5), (10.115353144, 3.659e-6i, 6/6).

## S5. Smooth tabulated SLy_SR

[M] `md5 /Users/horay/ptmp/GRASS/eos/SLy_SR.dat eos/SLy_SR.dat` gives `b410e54ed448987d4e0eb38f06e2e024` for both (`s5_md5.log`). `./qnm_diag band SLy_SR 2e15 1` (`s5.log`) uses `records/neutral/m0_realistic_evidence/sly_sr_radial_401.log:9` for e_c. The loader reported max adjacent Δln(dp/de) = 1.1955e-3 and no stiffness warning.
[M] Mass 1.988789605 M☉. (8,0), nt 9, Gram 9.664e+11. 4 certified roots in 149 true evaluations and 181.302 s, with no incomplete windows. Highest root 10.41621566, -2.161e-2i, estimate 5.751e-10 / tolerance 9.922e-9, 94.2% headroom.
[M] The inherited full-grid roughness cutoff 0.1 admitted no references, despite pencil status 0. One pencil-only diagnostic, `./qnm_diag pencil SLy_SR 2e15 1`, used no band evaluations. It reused the eigenpairs, full and interior node counts, and second differences from `src/qnm/quasiradial/radial_qnm_mod.f90:363–375,402–413`. The four positive in-band eigenpairs have their largest second difference at node 200 on the surface stencil, with smooth interior displacements after excluding the last four nodes (`s5_pencil.log:33–36`).
[M] The nodeless interior-supported F has σ_F² = 2.08681221457108 > 0, on the stable side. The 19 negative raw eigenvalues, down to −1.2694e14, all have their largest curvature at node 200 and interior peak at most 5.6931e-4 of the full peak. F retains 0.9155 of its full peak in the interior. These facts distinguish the F reference from the surface spikes (`s5_pencil.log:14–33`).

| Node order | Pencil σ | Roughness full / interior | Re ω | Im ω | Nodes pole/equator | Complex gap (%) | Estimate / tolerance |
|---|---:|---|---:|---:|---|---:|---|
| F | 1.444580290 | 2.548e-1 / 2.134e-3 | 1.394651796 | 2.911e-3 | 0/0 | 3.586 | 1.175e-10 / 1.261e-10 |
| H1 | 5.248321535 | 2.130e-1 / 9.254e-4 | 5.189413429 | -2.855e-3 | 1/1 | 1.136 | 1.446e-11 / 1.000e-10 |
| H2 | 7.977331814 | 1.875e-1 / 6.585e-3 | 7.888369330 | -1.862e-2 | 2/2 | 1.152 | 2.747e-10 / 6.240e-10 |
| H3 | 10.527358267 | 1.820e-1 / 2.187e-2 | 10.416215662 | -2.161e-2 | 3/3 | 1.087 | 5.751e-10 / 9.922e-9 |
[P] All four diagnostic pencil orders have a node counterpart, and 0/4 agree within the inherited 1% complex gap \(|ω−σ|/|ω|\). The surface-stencil roughness explains the filter refusal. The cause of the frequency differences remains unverified.

## S6. Verdict

[M] Derived from the commands and logs above. The 47 certificates include the two seeded repetitions of the nonrotating F pair.

| Criterion | Verdict | Deciding observation |
|---|---|---|
| Complete | FAIL | Axis 0.80 stable recovered two of six radial partners and left 17 incomplete windows. SLy_SR had zero of four pencil counterparts within 1%. |
| No false root | PASS in the returned set | All 47 passed the logged certificate. The only positive-imaginary window root was the nonrotating F (overlap 0.99936, equal to the seed result within 1.94e-11). No exterior-pole certificate was observed. |
| Trial-set rule | PASS | Spherical (8,0), nt 9, Gram 8.104e11–1.050e12. Rotating (7,2), nt 42, Gram 1.804e14, 2.784e14 and 2.759e14 for S1 0.99, S1 0.80 and S3 0.80. |
| Rotation | FAIL | All six at 0.99 within 2%. At 0.80 only H1/H2 paired and neither S1 nor the deeper S2 window returned F. |
| Unstable side | FAIL | Nonrotating five overtones and both F signs found. Rotating, 0/2 imaginary F roots and 18 incomplete real-band windows. |
| Second model | PASS against pencil | 5/5 roughness-filtered references recovered. Two extra node orders and one incomplete upper window. |
| Tabulated EOS | FAIL on frequency agreement | SLy_SR loaded, 4/4 node orders found, gaps 1.087%–3.586% against the diagnostic pencil. The standard roughness filter admitted none. |
| Failure reporting | PASS | 43 incomplete leaf windows reported with endpoints across S1–S5, including the S2 rerun. |

[P] Proposed Rule R parameters, untested. Keep degree cap 12, held-out 0.02 and the Gram limit 1e15. Estimate the relative floor per admitted trial set and model on each search direction. Use max(1e-10,4n), with the floor tabulated against Re ω on the real band and |Im ω| on the imaginary rays.
[P] Keep default bisection depth one. For an incomplete F window, test a single degree-4 seeded fallback with the existing 1% half-width, pencil or continuation seed and overlap ≥0.7. Keep the incomplete flag if the fallback cannot certify. Depth two alone recovered no F in S2.
[P] For the tabulated reference, test interior roughness ≤0.1 through the fourth node before the surface and an interior/full peak ratio ≥0.1 before applying the existing 1% agreement bar. The amplitude gap separating the four smooth profiles from the negative spikes motivates the second cut.
[P] Physical identity of unpaired roots, the origin of the SLy_SR frequency gaps, the exact 401×8 exterior poles, completeness inside flagged windows and the proposed parameters are unverified.

### Resources

[M] Timings from `ROB_TOTAL` and `/usr/bin/time -l` in the named logs. GB is decimal. An unstable model's process wall, CPU and peak cover its real, imaginary and seeded searches together.

| Step / search | True evaluations | Search wall (s) | Wall/eval (s) | Process wall (s) | CPU (s) | Peak GB |
|---|---:|---:|---:|---:|---:|---:|
| S1 0.99 | 187 | 316.276 | 1.691 | 334.46 | 333.69 | 3.173 |
| S1 0.80 | 505 | 844.640 | 1.673 | 862.19 | 861.56 | 3.421 |
| S2 lowest | 127 | 200.289 | 1.577 | 217.6 | 217.34 | 3.545 |
| S3 nonrotating band | 174 | 220.103 | 1.265 | 280.15 | 280.05 | 2.676 |
| S3 nonrotating imag+ | 16 | 19.434 | 1.215 | — | — | — |
| S3 nonrotating imag- | 14 | 16.073 | 1.148 | — | — | — |
| S3 nonrotating seed+ | 6 | 7.116 | 1.186 | — | — | — |
| S3 nonrotating seed- | 6 | 7.463 | 1.244 | — | — | — |
| S3 rotating band | 499 | 963.421 | 1.931 | 1120.21 | 1119.93 | 2.918 |
| S3 rotating imag+ | 39 | 68.342 | 1.752 | — | — | — |
| S3 rotating imag- | 39 | 70.420 | 1.806 | — | — | — |
| S4 polytrope | 178 | 210.457 | 1.182 | 220.77 | 220.68 | 2.646 |
| S5 SLy_SR | 149 | 181.302 | 1.217 | 191.26 | 191.16 | 2.646 |
| Setup build (`build_ray.log`) | — | — | — | 4.16 | 4.11 | 0.170 |
| Archived vectors (`refs.log`) | 6 | — | — | 13.90 | 13.71 | 2.345 |
| S5 diagnostic build (`build_pencil.log`) | — | — | — | 4.04 | 3.91 | 0.167 |
| S5 pencil only (`s5_pencil.log`) | 0 | — | — | 4.37 | 4.20 | 0.091 |

[P] Driver reuse check: `rg -n 'function mode_overlap|subroutine survey|subroutine model_at|function displacement_root_tolerance' "$D" -g '*.f90'` finds the archived harness and Rule R. `model_at`/`background` are copied verbatim. `survey`/`disp_pencil`/`print_roots` adapt the old window, cache and output wrappers. `mode_overlap` retains the integrand in `tests/qnm/test_m0_rotating_qnm.f90:156–178` and evaluates the archived reference on the target quadrature. `initialise_profiles` reuses trial evaluation for the two rays and reference lift. `gauge_at` and `radial_reference` call the tracked classifier and pencil. `real_arg`/`start_survey`/`finish_survey` handle arguments and accounting. Sources and logs remain in `$S`.
