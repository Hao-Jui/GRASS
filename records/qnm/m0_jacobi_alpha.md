# m=0 Jacobi alpha identity test

2026-11-20. Input dev tree `4514912f4c8373fcf6601ce876c2067d512914eb`.
401×8 displacement grid, 21 equilibrium angular points, GR, coefficient-form closure,
central density `2.0e15 g/cm³`. Only the radial Jacobi parameter varies within each row.
The fixed gradient leads and the radial and polar family ordering give an invertible
triangular basis transform within each family. In exact arithmetic this applies the
same congruence to the pencil and Gram matrix, preserving roots.

## Reproduction and A0

Scratch evidence and harness under `/private/tmp/grass-m0-jacobi-alpha.TX2TCf`.
`jacobi-alpha.patch` applies with `git apply` to the input tree. It uses the standard
three-term recurrence in `x=2r²-1`, differentiates it in place, and normalizes
`r^p P_j` under `r²(1-r²)^alpha dr` using the beta integral and successive norm
ratios. The two scratch recurrence specializations share the three update lines.
`shifted_jacobi_zero` retains the landed arithmetic
(`trial_functions_mod.f90:151–180`). The reuse search
`rg -ni 'jacobi|three.term.{0,25}recurrence|orthogonal polynomial' src tests`
found the nearest other body at `spectral_hub_mod.f90:13`, Legendre only.
The scratch patch adds a C binding to libm lgamma for the general norm. No tracked functions added.

```sh
cd /private/tmp/grass-m0-jacobi-alpha.TX2TCf
/bin/zsh ./locked.zsh ./measure_base a0
/bin/zsh ./locked.zsh ./measure_alpha poly 1 2 0
/bin/zsh ./locked.zsh ./measure_alpha poly 1 2 1
/bin/zsh ./locked.zsh ./measure_alpha SLy_SR
/bin/zsh ./locked.zsh ./measure_alpha SLy_SRq
/bin/zsh ./locked.zsh ./measure_alpha rot
cmp logs/a0-base.root logs/a0-patched.root
awk -f compare.awk logs/{poly,SLy_SR,SLy_SRq,rot}.log
```

A0 prints `7.25291648075852335E-001 -1.45456150460178337E-006` in both builds.
The first scratch build changed native FMA contraction in the Jacobi value path
(`trial_functions_mod.f90:164–173`). The zero-alpha trial dump first differed
at degree 2, r=0.12 (byte 51425) and was identical with `-ffp-contract=off`.
`diag/compare-second.zsh` verifies byte-identical landed zero and unchanged matched
trial dumps under the same native flags. The final A1 table retains the first
polytrope alpha=1 results and replaces the affected two alpha=0 settings.
`check_alpha` gave maximum span defects 2.58e-15 and 2.37e-15, flat Gram
defect 2.45e-15 and derivative defect 3.66e-15. All meet 1e-12.
The landed trial unit test passed 250/250.

Scratch EOS MD5s `ce6cc60a31ca995b20888d2f55ba76ce` (SLy_SRq) and
`b410e54ed448987d4e0eb38f06e2e024` (SLy_SR) give loaded
`N=2.9999989024937967` and `1.2500001405704630`.
Use `N=1` for the polytrope. SLy H3 seeds come from OscillationTub
at 13530.771151426836 Hz (SRq) and 13521.094305545841 Hz (SR).
The SRq scratch run extends the archived output to four modes at the same
cutoff and exactly reproduces the archived first mode and mass
(`logs/ot-SLy_SRq.key`, `ot/Dat/SLy_SRq_radial.dat`).
The archived polytrope and GRASS SLy F roots supply the F seeds, and
the rotating H1 seed comes from `qnm_survey_robustness_2.md:85`.

## A1 and A2

The common driver uses Muller with identical seeds per pair, offsets ±1e-7,
relative step tolerance 1e-12 and stagnation handling. The five-point floor
uses `qnm_mode_mod.f90:900–931` at the fitted complex root, with relative
shift 1e-9. Let `d=abs(omega_N-omega_0)/abs(omega_0)` and
`q=d/(4 max(floor_0,floor_N))`. The mode passes the identity test for `q<=1`.

| Model | Trials | Mode | cond(G), 0 → N | omega(0) | omega(N) | Floors, 0 → N | d | q | Verdict |
|:--|:--|:--|--:|--:|--:|--:|--:|--:|:--|
| poly | (8,0) | F | 1.7882e+03 → 2.8733e+01 | 7.2529164807585234e-01-1.4545615046017834e-06i | 7.2529164807586755e-01-1.4545615039750122e-06i | 4.8977e-13 → 4.7914e-13 | 2.0989e-14 | 0.01071 | PASS |
| poly | (8,0) | H3 | 1.7882e+03 → 2.8733e+01 | 7.2055690906847776e+00+6.9447886585159406e-06i | 7.2055690906850689e+00+6.9447887188780724e-06i | 3.1239e-14 → 1.1928e-15 | 4.1289e-14 | 0.3304 | PASS |
| poly | (16,0) | F | 7.8811e+03 → 3.6940e+01 | 7.2529165657805117e-01-1.4571891282252809e-06i | 7.2529165657801287e-01-1.4571891317664092e-06i | 6.2843e-13 → 7.4532e-13 | 5.3035e-14 | 0.01779 | PASS |
| poly | (16,0) | H3 | 7.8811e+03 → 3.6940e+01 | 7.2055679043531615e+00+6.9663564978770772e-06i | 7.2055679043533640e+00+6.9663565148537587e-06i | 1.2615e-14 → 1.7598e-15 | 2.8203e-14 | 0.5589 | PASS |
| SLy_SR | (8,0) | F | 5.1688e+02 → 5.4888e+00 | 1.3946517961397014e+00+2.9112006267844309e-03i | 1.3946517961395133e+00+2.9112006267905150e-03i | 3.6892e-13 → 4.4929e-13 | 1.3492e-13 | 0.07507 | PASS |
| SLy_SR | (8,0) | H3 | 5.1688e+02 → 5.4888e+00 | 1.0416215658672058e+01-2.1605903404847086e-02i | 1.0416215658671986e+01-2.1605903404990353e-02i | 2.0386e-14 → 3.6218e-15 | 1.5429e-14 | 0.1892 | PASS |
| SLy_SR | (16,0) | F | 2.6511e+03 → 6.4765e+00 | 1.3946113629749921e+00+2.9204538643414694e-03i | 1.3946113629752785e+00+2.9204538643638265e-03i | 1.1480e-13 → 1.7327e-13 | 2.0601e-13 | 0.2972 | PASS |
| SLy_SR | (16,0) | H3 | 2.6511e+03 → 6.4765e+00 | 1.0413630235262763e+01-2.3190188622986767e-02i | 1.0413630235262771e+01-2.3190188622981962e-02i | 9.7189e-15 → 2.5943e-15 | 8.2370e-16 | 0.02119 | PASS |
| SLy_SRq | (8,0) | F | 6.0728e+02 → 1.0982e+02 | 1.3999478311447731e+00+1.4525345280952170e-03i | 1.3999478311447384e+00+1.4525345280899430e-03i | 3.1334e-13 → 2.6300e-13 | 2.5028e-14 | 0.01997 | PASS |
| SLy_SRq | (8,0) | H3 | 6.0728e+02 → 1.0982e+02 | 1.0416072072395771e+01-1.2215225995675434e-02i | 1.0416072072395904e+01-1.2215225995838313e-02i | 2.2524e-14 → 5.9625e-15 | 2.0202e-14 | 0.2242 | PASS |
| SLy_SRq | (16,0) | F | 4.9300e+03 → 5.3052e+02 | 1.3999190493899103e+00+1.4591941022337946e-03i | 1.3999190493895111e+00+1.4591941022269316e-03i | 1.5296e-13 → 3.2467e-13 | 2.8523e-13 | 0.2196 | PASS |
| SLy_SRq | (16,0) | H3 | 4.9300e+03 → 5.3052e+02 | 1.0414342638457859e+01-1.3419045755357580e-02i | 1.0414342638457903e+01-1.3419045754945373e-02i | 3.6177e-14 → 7.2323e-15 | 3.9810e-14 | 0.2751 | PASS |
| rot | (5,2) | F | 1.0890e+07 → 1.5080e+06 | 5.9984924976282727e-01-3.6410583866631525e-06i | 5.9984924976276299e-01-3.6410584066853524e-06i | 2.1762e-13 → 2.3003e-13 | 1.1224e-13 | 0.122 | PASS |
| rot | (5,2) | H1 | 1.0890e+07 → 1.5080e+06 | 2.9566884044605186e+00+5.9747330744992215e-05i | 2.9566884044605350e+00+5.9747330748557444e-05i | 7.9588e-15 → 9.6291e-15 | 5.6866e-15 | 0.1476 | PASS |
| rot | (8,3) | F | 1.8552e+10 → 1.2799e+09 | 5.9707120125414448e-01-7.8536266144198631e-06i | 5.9707120138540393e-01-7.8536253717201672e-06i | 1.9513e-10 → 1.9836e-10 | 2.1985e-10 | 0.2771 | PASS |
| rot | (8,3) | H1 | 1.8552e+10 → 1.2799e+09 | 2.9578207071677882e+00+5.3963907766155374e-05i | 2.9578207071677753e+00+5.3963907754856212e-05i | 1.7253e-14 → 3.0985e-15 | 5.7923e-15 | 0.08393 | PASS |

## A3

All 16 root pairs satisfy the four-floor limit. The largest ratio is 0.559
(polytrope H3 at (16,0)). The largest relative gap is 2.20e-10 (rotating F at
(8,3)), where the F floor stays near 2e-10. The rotating F branch at (8,3)
has 0.98957 physical displacement overlap with (5,2) at alpha=0
(threshold 0.70, `logs/rot-overlap.log`). Both (8,3) bases give ray node counts 3/1.
Gram conditioning improves 5.53–409-fold. Seven floors fall by more than 3-fold:
all six spherical H3 floors and the rotating (8,3) H1 floor. The measurements
support retaining alpha=0 as the default. Reopen if Gram conditioning or
overtone rounding limits a needed trial set.

A production option would route one EOS-derived alpha through the QNM grid,
quadrature and ray reconstruction (`displacement_qnm_mod.f90:141,156,796`)
and the neutral grid and quadrature (`axisymmetric_neutral_mod.f90:193,214`).
Order enrichment currently copies coefficients by family and degree
(`axisymmetric_neutral_mod.f90:65–82`, `neutral_constraint_mod.f90:264–267`).
That works at fixed alpha. References across alpha changes need a triangular
coefficient transform or regeneration because the reader uses the coefficients
directly to reconstruct the physical overlap reference
(`axisymmetric_neutral_mod.f90:535–539`). The v1 tag now identifies only the
landed basis (`trial_functions_mod.f90:9`). The writer and exact-match reader
would need to carry and validate the basis version and alpha
(`axisymmetric_neutral_mod.f90:790–793`, `neutral_constraint_mod.f90:147–171`).
Revalidate root, floor and selected-order pins on adoption. Rule F selects
by measured floor (`qnm_mode_mod.f90:819–832`) and the band test compares
roots with shooting (`test_qnm_band_survey.f90:70–74`).

Scope is the fixed-grid seeded roots above. Unverified items include full-band
selection, rotating tabulated EOS, changes across grid or trial resolutions,
and a production continuation-file migration. The verbose OT log was reduced
from 632280757 to 234040730 bytes with zstd and the round-trip MD5
`7290c5d230841799fedea0b338558965` verified before removing the raw copy.
