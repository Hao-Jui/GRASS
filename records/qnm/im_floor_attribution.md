# Spherical MPA1 F-pole error after the cell Green rule

2026-11-26 · Keep the MPA1 spin sequence at 801 perturbation nodes. At 1601, the absolute spherical error rises 34% to 5.791e-8 (3.86 times the low-spin signal). The largest term is the mapped-TOV perturbation error, 7.098e-8 (4.73 times the signal) at 1601 and 3.002e-8 (2.00 times) at 801.
The raw CELL pole moves −1.009927e-7 (A3 − A0), while mapped TOV moves −1.009994e-7 (A1 − T0). The CELL–TOV offset changes +6.68e-12 and stays near +1.308e-8. Prior work isolated the receiver error in the metric surface rows. Those rows are the next target for the TOV-side floor. [Prior surface-row attribution](qnm_m0_im_residual.md#L3)
A2 is +1.538e-9 above A3 with the same receiver, 0.103 times the signal. Doubling the CELL donor from 401 to 801 moves the absolute error further from zero on this receiver.
For the same CELL 801 donor, QNM wall rises 22.187 → 46.623 s (2.10×) and peak RSS 1.714 → 3.392 GiB (1.98×).

Base `47b8a02`, GR sphere, MPA1_SR, central density 8.6622797046284025e14 g cm⁻³, strict 1e-12 radius and active-field stop, Legendre MDIV 41, LMAX 10, displacement (5,3), eight rays and production Müller defaults unless varied.
A0 is CELL 801 → 801 nested and reproduces the archived R1 pole exactly in both components. A1 is mapped TOV at 1601. A2 and A3 evaluate CELL 401 and 801 onto 1601, respectively. T0 is the archived 1601 → 801 mapped TOV reference. The two rebuilt OscillationTub inputs match their archived SHA-256 values.
Scale = 1.5e-8 code units. The absolute spherical error is |Im|. The signed difference uses the TOV row with the same perturbation settings when available. Eq time on TOV rows is sphere initialization plus mapping. [R1 reference](green_rule_im.md#L13)

| Row | Re | Im × 10⁹ | Im / scale | (Im − TOV) × 10⁹ | Eq s | QNM s | RSS GiB |
|---|---:|---:|---:|---:|---:|---:|---:|
| A0 | 2.4385840254 | +43.087 | +2.872 | +13.071 | 0.675 | 22.187 | 1.714 |
| T0 | 2.4385839653 | +30.016 | +2.001 | +0.000 | 0.182 | 24.125 | 1.715 |
| A1 | 2.4385842174 | -70.983 | -4.732 | +0.000 | 0.112 | 46.118 | 2.775 |
| A2 | 2.4385842502 | -56.367 | -3.758 | +14.616 | 0.402 | 46.576 | 2.458 |
| A3 | 2.4385842775 | -57.905 | -3.860 | +13.078 | 0.686 | 46.623 | 3.392 |
| B1 | 2.4385840254 | +43.088 | +2.873 | — | 0.998 | 22.635 | 1.721 |
| B2 | 2.4385840254 | +43.087 | +2.872 | — | 0.747 | 22.931 | 1.733 |
| B3 | 2.4385114993 | +114.493 | +7.633 | +13.070 | 0.695 | 24.093 | 1.998 |
| B4 | 2.4385840254 | +43.085 | +2.872 | +13.070 | 0.694 | 42.433 | 3.353 |
| B5-trials | 2.4385114391 | +101.423 | +6.762 | +0.000 | 0.127 | 24.206 | 1.981 |
| B5-rays | 2.4385839653 | +30.015 | +2.001 | +0.000 | 0.125 | 42.618 | 3.358 |
| B1-1601 | 2.4385842775 | -57.903 | -3.860 | — | 1.011 | 46.910 | 3.410 |
| B2-1601 | 2.4385842775 | -57.905 | -3.860 | — | 0.750 | 48.102 | 3.379 |
| B3-1601 | 2.4385117608 | +9.962 | +0.664 | — | 0.714 | 50.631 | 3.951 |
| B4-1601 | 2.4385842774 | -57.900 | -3.860 | — | 0.710 | 87.742 | 4.813 |
| C1-801 | 5.6306739739 | -19.959 | -1.331 | — | 0.731 | 22.585 | 1.379 |
| C1-1601 | 5.6306745078 | -2.090 | -0.139 | — | 0.722 | 45.807 | 2.688 |

B1 (MDIV 61) moves Im +1.13e-12 at 801 and +1.94e-12 at 1601. B2 (LMAX 14) reproduces both baseline poles exactly.
B3 (trials 8,3) moves Im +7.14053e-8 at 801. B5-trials moves the mapped-TOV term +7.14069e-8, leaving the CELL–TOV offset changed by −1.61e-12.
B3-1601 moves Im +6.787e-8 and crosses zero to +9.962e-9 (0.664 times the signal). The TOV reference for that receiver and trial pair is unmeasured, so the smaller net error leaves the attribution open.
B4 (12 rays) moves Im −2.01e-12 at 801 and +5.76e-12 at 1601. B5-rays moves mapped TOV −1.00e-12 at 801, leaving the matched offset changed by −1.01e-12.
A3 exceeds 3e-9 in |Im|, so all fine controls ran. C1 H1 (10,0) falls 9.55× in |Im| to 2.090e-9 at 1601. The H1 TOV contribution and rotating 1601 poles remain unchecked.

| Job class | Jobs | Peak RSS GiB | Sum wall s | Sum CPU s | Swapout pages |
|---|---:|---:|---:|---:|---:|
| Build and link | 15 | 0.803 | 66.088 | 106.053 | 0 |
| TOV profile generation | 2 | 0.008 | 2.133 | 1.837 | 0 |
| 801-node pole cases | 8 | 3.358 | 229.851 | 228.211 | 0 |
| 1601-node pole cases | 8 | 4.813 | 424.655 | 423.353 | 0 |
| Evaluator shape refusal | 1 | 0.036 | 0.408 | 0.396 | 0 |

Jobs ran serially with one thread. Locked library builds used −j 2. The first 1601 job (A1) ran alone under `/usr/bin/time -l` and the 10 GiB watchdog. Host and wait4 peaks agree at 2,980,167,680 bytes.
The initial A2 invocation stopped before the pole solve. The archived harness allocated five matter columns, and the current evaluator requires six. Changing that allocation in scratch cleared the refusal. [Evaluator shape guard](../../src/theory/green_matter_mod.f90#L37)
Functions added: zero. `rg -n 'green_evaluate_matter|prepare_displacement_qnm|solve_displacement_qnm|perturbation_radial_nodes|apply_tov_profile' src build-test/im_floor/measure.f90 build-test/im_floor/tov_map.f90` locates the reused receiver, solver and map bodies.
Evidence 20792 bytes, MD5 `3f2a9bf79370fd954a9c064c162f37db`. [Full precision TSV](im_floor_attribution.tsv) · [Logs, inputs and replay](im_floor_attribution_evidence.tar.zst)
