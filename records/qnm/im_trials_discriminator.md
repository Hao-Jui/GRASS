# Spherical F pole versus radial trial order at 1601 nodes

2026-11-26 · The pre-registered reading supports H. |Im| fell at both steps and D2 reached 3.048 × 10⁻⁹, below 15 × 10⁻⁹. D2 improved on D1 by 0.069 × 10⁻⁹ (2.2%). The continuum limit and the cause of the remaining Im are unverified.

GRASS `f75cb087`, mapped TOV, MPA1_SR, spherical m = 0 displacement F, 1601 radial nodes and eight rays. The authenticated profile, solver settings and namelist were identical across all three runs. [A1 reference](im_floor_attribution.md#L16)

| Row | Trials | Re | Im × 10⁹ | Max radial nodes across 8 rays | Reduced residual | QNM wall (s) | Peak RSS (GiB) |
|:---|:---:|---:|---:|---:|---:|---:|---:|
| K0 | (5,3) | 2.4385842174 | −70.983261 | 0 | 4.026e−15 | 48.225 | 2.753 |
| D1 | (8,3) | 2.4385117007 | −3.116297 | 0 | 3.212e−15 | 66.825 | 3.555 |
| D2 | (10,3) | 2.4385076991 | −3.047579 | 0 | 6.895e−16 | 85.901 | 4.129 |

K0 matched the archived A1 Re and Im at full logged precision. All three solves returned status 0 with zero nodes on each ray and zero swapouts. RSS is the larger of the archived watchdog's wait4 and sampled tree peaks.

The pre-registered refutation conditions were D2 |Im| above 40 × 10⁻⁹ or an increase from D1 to D2. Both were checked.

Functions added 0. `rg -n 'prepare_displacement_qnm|solve_displacement_qnm|ray_nodes|apply_tov_profile' src/qnm/quasiradial/displacement_qnm_mod.f90` located the reused setup, solver and all-ray node check. The same search in the archived scratch driver and map is saved in `reuse.log`. [Setup](../../src/qnm/quasiradial/displacement_qnm_mod.f90#L190) · [Solve](../../src/qnm/quasiradial/displacement_qnm_mod.f90#L1442) · [All-ray check](../../src/qnm/quasiradial/displacement_qnm_mod.f90#L1247)

Evidence includes raw logs, full-precision TSV and replay instructions. 20,365 bytes, MD5 `ed1dff7ce92fd0796e854f686d6c75e8`. [Evidence archive](im_trials_discriminator_evidence.tar.zst)
