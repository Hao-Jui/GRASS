# Blind SLy_HP 401 by 16 contour pilot

Plan recorded before source extraction. Archive b91b7fb and copy the frozen panel, EOS and restart.
1. Add phase capture at the native metric LU and reuse the endpoint driver and accessors. Stream archived A data; refuse a chart, scale, determinant or Schur mismatch before the other nodes.
2. Keep both raw quadratures and node telemetry. Extract independently with LAPACK at each Hankel order and multiple ranks. Resolve shell, trial chord, detour and collar diagnostics; add the outer midpoint as specified.
3. Buy additional nodes only for a named discriminator and within the price ceiling. Freeze all blind candidates, counts and statuses with MD5 and UTC time before opening native frequencies.
4. Score after the same-build frozen-EOS native replay. Check the weakest seed and then the rest only as the gates warrant. Instrument timings through TT only if complete with all bars.
5. Summarize costs, memory and verified limits here. No production changes or suite run.

UTC start 2026-12-02T18:56:58Z

git archive b91b7fb | tar -x -C "$pilot/source"
MD5 (/private/tmp/grass-contour-float.LJoFXd/source/para_panel.f90) = f5f4daa0a2a4d041726db809cb61afdb
MD5 (/private/tmp/grass-contour-float.LJoFXd/contour/eos/SLy_HP.dat) = 579eaef5cccd8a128f9c55a43d577f21
MD5 (/private/tmp/grass-contour-float.LJoFXd/contour/Res/res.rst) = cfbffa2e986105adc9214259a5a683fc
MD5 (/private/tmp/grass-contour-float.LJoFXd/reference/eos/SLy_HP.dat) = 579eaef5cccd8a128f9c55a43d577f21
MD5 (/private/tmp/grass-contour-float.LJoFXd/reference/Res/res.rst) = cfbffa2e986105adc9214259a5a683fc
MD5 (/private/tmp/grass-contour-float.LJoFXd/proof/driver.f90) = 57a7fb50967d296c6a8d8e170f4179d5
MD5 (/private/tmp/grass-contour-float.LJoFXd/proof/scratch_timing_mod.f90) = d473937660563665f03972d63fefc450
MD5 (/private/tmp/grass-contour-float.LJoFXd/proof/survey_time_timed.f90) = a4948d143d94cf2507ce155cfb315dfb
MD5 (/private/tmp/grass-contour-float.LJoFXd/proof/displacement-access.inc) = 3bdf1dbeebb3cfa8e35b388756cecd6b
MD5 (/private/tmp/grass-contour-float.LJoFXd/run-locked.zsh) = 89f8db11b2487241f855d4dac3888f43
MD5 (/private/tmp/grass-contour-endpoint.q4N3MV/proof/endpoint.f90) = d1caa9fe579a02ff7ca9e4fb4a00d87b
MD5 (/private/tmp/grass-contour-endpoint.q4N3MV/proof/factor.f90) = ddbafab5a9433043e75474ef9f8f836a
MD5 (/private/tmp/grass-contour-endpoint.q4N3MV/run-a/endpoint-a-factors.stream) = fc20076b80ec9ebef33d786bcea7004f

## Blind freeze


Build commands and resources

build-grass
/bin/zsh -f /private/tmp/grass-contour-float.LJoFXd/build-grass.zsh
0
       72.88 real        66.37 user         3.91 sys
           507019264  maximum resident set size
max_swap_used_growth_bytes 0

build-contour
/bin/zsh -f /private/tmp/grass-contour-float.LJoFXd/build-contour.zsh
0
       13.52 real        12.95 user         0.45 sys
           496893952  maximum resident set size
max_swap_used_growth_bytes 0

contour401
/private/tmp/grass-contour-float.LJoFXd/contour/../contour_float SLy_HP 0.100 1.0 2.0 401
0
       32.88 real        30.13 user         2.05 sys
          3005366272  maximum resident set size
max_swap_used_growth_bytes 0

Frozen at 2026-12-02T19:04:54Z before running the reference.
MD5 (contour/frozen-blind.txt) = 9e3e61261e3ab5eaeb968d6c308a6861
MD5 (contour/nodes.bin) = 71f262e7377caf63a9fc9075c145b9f8
SURVEY_SETUP SDIV refinement rays surrogate   401    1   16  2  1.0000E-01
TRIALS grid metric trial orders gram setup 401 16 64003 67 12 2   3.1665703410919476E+008   8.7707278728485107E+000
A_PARITY abs_phase scaled_log unscaled_log rel_S archive_SR shell_phase shell_log seconds   5.0137671792072069E-013   2.2555468603968620E-010   2.3283064365386963E-010   2.0607255218902166E-014   5.1531202378391759E-011   1.3500311979441904E-012   1.0359713087382261E-011   2.0881414413452148E-001
A_DETERMINANTS scaled_native_log scaled_archive_log native_phase archive_phase log_divisors  -3.6281793772093857E+004  -3.6281793772094083E+004   2.5051971956700356E+000   2.5051971956705374E+000   6.9077986050216772E+005
PILOT_AFTER_WARM_SECONDS   3.1601475000381470E+001
J=14 total=21.042169 mean=1.503012 min=1.353446 max=1.824219 s
RANK_THRESHOLD inner 1 1 67   7.1710275313595396E-012
RANK_THRESHOLD inner 1 2 67   7.1710275313595390E-011
RANK_THRESHOLD inner 1 3 67   7.1710275313595387E-010
LARGEST_GAP inner 1 40 67   6.4866500401855580E+000
RANK_THRESHOLD inner 2 1 134   2.9133245575223569E-011
RANK_THRESHOLD inner 2 2 134   2.9133245575223566E-010
RANK_THRESHOLD inner 2 3 134   2.9133245575223567E-009
LARGEST_GAP inner 2 26 134   6.4505841768805743E+000
RANK_THRESHOLD inner 3 1 177   6.6582688375855844E-011
RANK_THRESHOLD inner 3 2 169   6.6582688375855839E-010
RANK_THRESHOLD inner 3 3 161   6.6582688375855837E-009
LARGEST_GAP inner 3 26 169   7.9435674602371096E+000
RANK_THRESHOLD outer 1 1 67   6.0284173201894013E-014
RANK_THRESHOLD outer 1 2 67   6.0284173201894008E-013
RANK_THRESHOLD outer 1 3 67   6.0284173201894010E-012
LARGEST_GAP outer 1 40 67   1.3224757586729496E+001
RANK_THRESHOLD outer 2 1 134   2.3976164232342956E-013
RANK_THRESHOLD outer 2 2 134   2.3976164232342953E-012
RANK_THRESHOLD outer 2 3 134   2.3976164232342952E-011
LARGEST_GAP outer 2 41 134   6.4480571735853234E+000
RANK_THRESHOLD outer 3 1 192   5.3584476175564760E-013
RANK_THRESHOLD outer 3 2 182   5.3584476175564758E-012
RANK_THRESHOLD outer 3 3 172   5.3584476175564758E-011
LARGEST_GAP outer 3 41 182   4.8143755007246725E+000
 J_INITIAL           13
COUNT 1 619 F   8.3999999999992951E+001   7.0485839387401938E-012   3.1414468433069271E+000
COUNT 7 635 F   7.0999999999999702E+001   2.9842794901924208E-013   3.1414468433069271E+000
COUNT 7 665 F   7.0999999999999702E+001   2.9842794901924208E-013   3.1414468433069271E+000
COLLAR raw_outer raw_inner slope   6.5597591523624037E+005   6.5592520990968321E+005   1.0881852063316612E+003
 J_COMPLETE           14
 PHASE_RESOLVED  F F

Largest shell phase 3.141446843307 rad, largest trial phase 3.132179864180 rad. Threshold exceeded by shells on 27/27 distinct edges and trial phases on 23/27. On the 13 direct edges both channels failed on 13/13. No single arc can decide the count. No 26-node schedule funded, because phase failures span both meshes and their detours, the mandatory midpoint did not resolve its outer arc, and the raw ranks/candidate counts remain unreconciled. Reopen only for a concrete phase-resolution mechanism and an end-to-end price within the native benchmark.
peak_rss_bytes 3005366272
max_swap_used_growth_bytes 0

## Weakest-width check

After scoring, choose the closest raw seed to mode 1 from each order-3 central-rank list: inner 169/125 and outer 182/138. Both direction overlaps are 0.999775. Use the inner seed as the common physical key, with two independent projected corrections, one native all-trial update on the resident LU, and one fresh checked endpoint. Use the native key exclusively for original-equation residual control. Correction timing instrumentation remains off.
MD5 (weak/eos/SLy_HP.dat) = 579eaef5cccd8a128f9c55a43d577f21
MD5 (weak/Res/res.rst) = cfbffa2e986105adc9214259a5a683fc
MD5 (weak/weak_seeds.dat) = 776aa533f008da69fa8f1bdb8ca65fc0

Weak build failure isolated to a missing closing parenthesis generated by proof/add_checked_access.pl:11 (compiler at displacement_qnm_checked.f90:1167). The absent checked module symbols were downstream of the syntax error, not missing native linkage. Corrected the generator and enabled errexit.

## Frozen-EOS reference and raw scoring

The reference was launched after the blind freeze, from its own run directory with the frozen EOS and original donor checksums recorded above. Native survey result and retained log:
/private/tmp/grass-contour-float.LJoFXd/reference/../survey_time SLy_HP 0.100 1.0 2.0 401
0
SURVEY_SETUP SDIV refinement rays surrogate   401    1   16  2  1.0000E-01
SURVEY_SECONDS grid status trials counts      101.866   401    16     0    12     2    19     0 
      103.04 real       101.97 user         0.73 sys
          4021960704  maximum resident set size
peak_rss_bytes 4021960704
max_swap_used_growth_bytes 0
MD5 (reference/eos/SLy_HP.dat) = 579eaef5cccd8a128f9c55a43d577f21
MD5 (logs/native401.log) = 10b9827914c5948820c16682356f65fc
MD5 (contour/frozen-blind.txt) = 9e3e61261e3ab5eaeb968d6c308a6861
MD5 (/private/tmp/grass-solver-cost.5knLNT/survey/run.log) = 70bd4656131cb3f7d6f17bb53210a3ea
MD5 (/private/tmp/grass-solver-cost.5knLNT/survey/eos/SLy_HP.dat) = ca03260a9b88f700e2cef9a919b69256
SURVEY_SECONDS grid status trials counts       91.294   401    16     0    12     2    19     0 
MD5 (/private/tmp/grass-solver-cost.5knLNT/production-rows-a072664/row4-fixed-release/survey/run.log) = f5dd28e6e3b11d23c26d22415cf6f1e1
MD5 (/private/tmp/grass-solver-cost.5knLNT/production-rows-a072664/row4-fixed-release/survey/eos/SLy_HP.dat) = ca03260a9b88f700e2cef9a919b69256
SURVEY_SECONDS grid status trials counts       90.080   401    16     0    12     2    19     0 

Scoring commands and key lines
/bin/zsh -f /private/tmp/grass-contour-float.LJoFXd/build-score.zsh
/private/tmp/grass-contour-float.LJoFXd/score_candidates /private/tmp/grass-contour-float.LJoFXd/contour/frozen-blind.txt /private/tmp/grass-contour-float.LJoFXd/logs/native401.log 0.00076910239597752358
0
0
DIAGNOSTIC Only raw seed proximity, guard 0.0025000000000000001 normalized frequency units. Union repeats reductions and is an upper bound.
MATCH inner 1 40 9/19 missed 2 3 4 5 6 7 8 9 10 12 duplicated unassigned_in_band 6 unassigned_outside_band 15 exterior 10
MATCH inner 1 41 9/19 missed 2 3 4 5 6 7 8 9 10 12 duplicated unassigned_in_band 6 unassigned_outside_band 15 exterior 11
MATCH inner 1 66 9/19 missed 2 3 4 5 6 7 8 9 10 12 duplicated unassigned_in_band 6 unassigned_outside_band 15 exterior 36
MATCH inner 1 67 9/19 missed 2 3 4 5 6 7 8 9 10 12 duplicated unassigned_in_band 6 unassigned_outside_band 15 exterior 37
MATCH inner 2 26 1/19 missed 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 duplicated unassigned_in_band 0 unassigned_outside_band 15 exterior 10
MATCH inner 2 27 1/19 missed 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 duplicated unassigned_in_band 1 unassigned_outside_band 15 exterior 10
MATCH inner 2 133 14/19 missed 6 7 8 9 10 duplicated 1(3) 2(2) unassigned_in_band 5 unassigned_outside_band 10 exterior 103
MATCH inner 2 134 14/19 missed 6 7 8 9 10 duplicated 1(3) 2(2) unassigned_in_band 5 unassigned_outside_band 10 exterior 104
MATCH inner 3 26 0/19 missed 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 duplicated unassigned_in_band 0 unassigned_outside_band 16 exterior 10
MATCH inner 3 27 0/19 missed 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 duplicated unassigned_in_band 1 unassigned_outside_band 16 exterior 10
MATCH inner 3 161 17/19 missed 7 10 duplicated 1(3) 2(2) unassigned_in_band 5 unassigned_outside_band 10 exterior 128
MATCH inner 3 168 16/19 missed 7 9 10 duplicated 1(3) 2(2) unassigned_in_band 6 unassigned_outside_band 10 exterior 135
MATCH inner 3 169 16/19 missed 7 9 10 duplicated 1(3) 2(2) unassigned_in_band 6 unassigned_outside_band 10 exterior 136
MATCH inner 3 170 16/19 missed 7 9 10 duplicated 1(3) 2(2) unassigned_in_band 6 unassigned_outside_band 10 exterior 137
MATCH inner 3 177 16/19 missed 7 9 10 duplicated 1(3) 2(2) unassigned_in_band 6 unassigned_outside_band 10 exterior 144
MATCH outer 1 40 9/19 missed 1 2 3 4 5 6 7 9 10 12 duplicated unassigned_in_band 31 unassigned_outside_band 0 exterior 0
MATCH outer 1 41 9/19 missed 1 2 3 4 5 6 7 9 10 12 duplicated unassigned_in_band 31 unassigned_outside_band 0 exterior 1
MATCH outer 1 66 9/19 missed 1 2 3 4 5 6 7 9 10 12 duplicated unassigned_in_band 31 unassigned_outside_band 0 exterior 26
MATCH outer 1 67 9/19 missed 1 2 3 4 5 6 7 9 10 12 duplicated unassigned_in_band 31 unassigned_outside_band 0 exterior 27
MATCH outer 2 41 9/19 missed 1 2 3 4 5 6 7 8 9 10 duplicated unassigned_in_band 31 unassigned_outside_band 0 exterior 1
MATCH outer 2 42 9/19 missed 1 2 3 4 5 6 7 8 9 10 duplicated unassigned_in_band 31 unassigned_outside_band 0 exterior 2
MATCH outer 2 133 14/19 missed 6 7 8 9 10 duplicated 1(3) 2(2) unassigned_in_band 7 unassigned_outside_band 16 exterior 95
MATCH outer 2 134 14/19 missed 6 7 8 9 10 duplicated 1(3) 2(2) unassigned_in_band 7 unassigned_outside_band 16 exterior 96
MATCH outer 3 41 9/19 missed 1 2 3 4 5 6 7 8 9 10 duplicated unassigned_in_band 32 unassigned_outside_band 0 exterior 0
MATCH outer 3 42 9/19 missed 1 2 3 4 5 6 7 8 9 10 duplicated unassigned_in_band 32 unassigned_outside_band 0 exterior 1
MATCH outer 3 172 16/19 missed 6 7 10 duplicated 1(3) 2(2) unassigned_in_band 5 unassigned_outside_band 17 exterior 133
MATCH outer 3 181 17/19 missed 6 7 duplicated 1(3) 2(2) unassigned_in_band 4 unassigned_outside_band 17 exterior 142
MATCH outer 3 182 17/19 missed 6 7 duplicated 1(3) 2(2) unassigned_in_band 4 unassigned_outside_band 17 exterior 143
MATCH outer 3 183 17/19 missed 6 7 duplicated 1(3) 2(2) unassigned_in_band 4 unassigned_outside_band 17 exterior 144
MATCH outer 3 192 17/19 missed 6 7 duplicated 1(3) 2(2) unassigned_in_band 4 unassigned_outside_band 17 exterior 153
MATCH inner_best_single 3 161 17/19 missed 7 10 duplicated 1(3) 2(2) unassigned_in_band 5 unassigned_outside_band 10 exterior 128
MATCH inner_all_variants 0 0 17/19 missed 7 10 duplicated 1(27) 2(18) 3(7) 4(7) 5(7) 6(5) 8(5) 11(11) 12(7) 13(11) 14(11) 15(11) 16(11) 17(11) 18(11) 19(11) unassigned_in_band 65 unassigned_outside_band 192 exterior 1021
MATCH outer_best_single 3 181 17/19 missed 6 7 duplicated 1(3) 2(2) unassigned_in_band 4 unassigned_outside_band 17 exterior 142
MATCH outer_all_variants 0 0 17/19 missed 6 7 duplicated 1(21) 2(14) 3(7) 4(7) 5(7) 8(9) 9(5) 10(4) 11(15) 12(11) 13(15) 14(15) 15(15) 16(15) 17(15) 18(15) 19(15) unassigned_in_band 285 unassigned_outside_band 117 exterior 964
MATCH both_all_variants 0 0 18/19 missed 7 duplicated 1(48) 2(32) 3(14) 4(14) 5(14) 6(5) 8(14) 9(6) 10(4) 11(26) 12(18) 13(26) 14(26) 15(26) 16(26) 17(26) 18(26) 19(26) unassigned_in_band 350 unassigned_outside_band 309 exterior 1985
WEAKEST_NATIVE 1 (0.23129920856078259,1.1407210189767666e-10) (-0.99989943400643833,2.0179385664120384e-11)
WEAKEST_RAW inner 1 67 42 (-0.99842746654959103,-3.3530936624199312e-09) 0.0014719674568511659
WEAKEST_RAW inner 2 134 113 (-1.0000539843997291,-1.9529500474789407e-05) 0.00015577941533889819
WEAKEST_RAW inner 3 169 125 (-0.99989694655534656,-5.3412373965232219e-06) 5.8920663120975109e-06
WEAKEST_RAW outer 1 67 52 (-0.99697277837776366,-0.026011352900450969) 0.026175480777445873
WEAKEST_RAW outer 2 134 115 (-0.99981567209865918,-0.000579244525242832) 0.00058526942564616645
WEAKEST_RAW outer 3 182 138 (-0.9999043070617587,1.083469278096816e-05) 1.1880100948179049e-05

The matching uses the native 0.02 half-window guard (18.375 Hz, 0.0025 in x) and maximum one-to-one raw complex-distance assignment. No pair is promoted to a physical pole by the scorer. Best single-order overlaps were 17/19 on either ring. All recorded variants together reached 18/19, missing mode 7 at omega=2.0130013371616484 + 8.7345678609336635e-7 i. The best reductions each produced two redundant seeds near mode 1 and one near mode 2. The remaining off-guard Ritz values are classified geometrically in logs/score.log, including band extension and contour exterior. No original-equation classification of those values was available after the stop.

Observed contour work: setup 8.770728 s + 14 values and phase 21.042169 s + dense work, A stream and I/O 1.788578 s = 31.601475 s after warm shoot. Native baseline 101.866 s after warm shoot. At J=26, substituting the observed setup and node mean into the design doubling case gives 8.770728 + 26*1.503012 + 12.412 + 19*2 + 3 = 101.261 s before additional candidates or retries. TT, correction and dense terms in that projection are design assumptions. At 1 s per correction, the optimistic projection is 82.261 s. Neither projection establishes that another sampling schedule will resolve the observed edges or extra values. Full route timing requires completeness and the per-mode bars.

First weak run reached both directions, then refused the all-trial slope. Considered a true degenerate slope and an accessor error. The generated accessor had left take_slope uninitialized at displacement_qnm_checked.f90:2182 while the native derivative call had succeeded. Explicitly initialize it in checked_access.inc and leave the native evaluators unchanged.
WEAK_DIRECTION ring keys seed common_key step eta transverse rcond 1 1   2.3131326987955250E-001  -3.0193494821758082E-005   2.3131326987955250E-001  -3.0193494821758082E-005  -1.4627534591692007E-005   3.0645543350786241E-005   1.8690658406587987E-014   6.9078252290881703E-006   6.8914643262718717E-006   6.9502963546621387E-007
WEAK_DIRECTION ring keys seed common_key step eta transverse rcond 2 0   2.3127166165364157E-001   6.1247463104793966E-005   2.3131326987955250E-001  -3.0193494821758082E-005  -1.0645362154755844E-005   3.2374931434427429E-005   2.5897146520079812E-014   2.4905780891147514E-005   2.4909934697714391E-005   6.9502963546621387E-007
WEAK_DIRECTION_STEP_DIFFERENCE   3.9821724369361630E-006   1.7293880836411878E-006
ERROR STOP unresolved directional slope

## Cross-contour direction comparisons

awk -f proof/compare_frozen_directions.awk contour/frozen-blind.txt > logs/directions.log
Central ranks only, normalized frequency guard 0.0025, right and left overlap threshold 0.99 used for this diagnostic. Near pairs and ambiguous many-to-one links retained in logs/directions.log.
DIRECTION_SUMMARY order=1 near=8 overlap_ge_0.99=7 ambiguous_inner=0 ambiguous_outer=0
DIRECTION_SUMMARY order=2 near=186 overlap_ge_0.99=39 ambiguous_inner=0 ambiguous_outer=0
DIRECTION_SUMMARY order=3 near=220 overlap_ge_0.99=76 ambiguous_inner=0 ambiguous_outer=0

## Checked weakest mode result

/bin/zsh -f /private/tmp/grass-contour-float.LJoFXd/build-weak.zsh
0
        8.28 real         7.91 user         0.27 sys
           492421120  maximum resident set size
max_swap_used_growth_bytes 0
/private/tmp/grass-contour-float.LJoFXd/weak/../check_weakest SLy_HP 0.100 1.0 2.0 401
1
       12.46 real        11.81 user         0.45 sys
          3571138560  maximum resident set size
max_swap_used_growth_bytes 0
/bin/zsh -f /private/tmp/grass-contour-float.LJoFXd/build-weak.zsh
0
        8.46 real         7.80 user         0.40 sys
           494288896  maximum resident set size
max_swap_used_growth_bytes 0
/private/tmp/grass-contour-float.LJoFXd/weak/../check_weakest SLy_HP 0.100 1.0 2.0 401
0
       18.76 real        17.78 user         0.61 sys
          3265773568  maximum resident set size
max_swap_used_growth_bytes 0
WEAK_DIRECTION ring keys seed common_key step eta transverse rcond 1 1   2.3131326987955250E-001  -3.0193494821758082E-005   2.3131326987955250E-001  -3.0193494821758082E-005  -1.4627534591692007E-005   3.0645543350786241E-005   1.8690658406587987E-014   6.9078252290881703E-006   6.8914643262718717E-006   6.9502963546621387E-007
WEAK_DIRECTION ring keys seed common_key step eta transverse rcond 2 0   2.3127166165364157E-001   6.1247463104793966E-005   2.3131326987955250E-001  -3.0193494821758082E-005  -1.0645362154755844E-005   3.2374931434427429E-005   2.5897146520079812E-014   2.4905780891147514E-005   2.4909934697714391E-005   6.9502963546621387E-007
WEAK_DIRECTION_STEP_DIFFERENCE   3.9821724369361630E-006   1.7293880836411878E-006
WEAK_ALL_TRIAL keys key step target eta transverse 0   2.3131326987955250E-001  -3.0193494821758082E-005  -1.4062861032046274E-005   3.0191774023944913E-005   2.3129920701852047E-001  -1.7207978131688587E-009   9.7857450420485648E-010   1.4505647520134362E-007   2.6223479958163127E-009
WEAK_CHECK keys nodes omega step eta rcond err_re err_im rel_im tt rel_tt 2 7 6   2.3129920701852047E-001  -1.7207978131688587E-009   1.5429863891415161E-009   1.8356399659261890E-009   1.5623419792399291E-014   2.6228270784880867E-009   6.9503847252381600E-007   1.5422621235661182E-009   1.8348699150665353E-009   1.6085176695634349E+001  -1.0000000000000000E+000   1.7976931348623157E+308 F F F F
NATIVE_WEAK_CONTROL keys nodes eta rcond 1 7 6   1.4338915423768042E-009   1.5497719411729283E-015   6.9503847172352614E-007
SURVEY_MODE    1   2.3129920856078259E-01   1.1407210189767666E-10   2.1924743266845185E-15   7   6

At mode 1 the two directional updates disagreed by 3.982e-6 in Re and 1.729e-6 in Im. The all-trial update reused the LU and the second fresh key recovered the native node labels. The complex Im remained negative, with absolute Im discrepancy 1.835e-9, Im relative discrepancy 16.085, and a weak residual of 2.623e-9. The reference mode has Im +1.1407210e-10, limiting absolute Im error to 1.141e-16. The weak residual on the native control was 1.550e-15. Its metric residual was 1.434e-9 with the native eigenvector and the all-trial reconstructed metric, above the proposed 1e-10 bar. This control used the frozen native key for evaluation only. Stop on the wrong signed width at the two-key limit. TT and other-mode physical checks remain unverified.

First-pass candidate lists were incomplete and both counts were unresolved. Mode 1 also failed signed-width recovery. No refinement, native fallback substitution, full route timing or speed claim.

## Source and reproducibility

Library archived from b91b7fb. Scratch copies of perturbation_grid_mod.f90 and displacement_qnm_mod.f90 expose the native metric LU and trial return. The weakest-width copy adds same-key use of the resident native factor and the directional return. Native LAPACK solve, assembly, projection, trial selection, eigenvector, and TT equations are reused. No production functions added.
Reuse search: rg -n 'assemble_qnm_field_band|factor_block_banded|apply_block_inverse|displacement_projection_matrix|select_.*trial|hermite_band|barycentric_spectrum|zgesvd|zggev' src
Closest owners on b91b7fb are P:1155/1235 (metric factor and solve), D:904/941/1065/1238–1347/1808 (phase, assembly, value, derivative, TT), Q:273/1884 (vectors and trial selection), and endpoint proof/displacement-access.inc (native operator access).
MD5 (build-contour.zsh) = 267aff789b0126f8baa1774585567f2e
MD5 (build-score.zsh) = ce54cc42f6fdf1706a4046bbd7a61126
MD5 (build-weak.zsh) = 2538158f99aa0d70fdcddbca7d13e224
MD5 (proof/instrument_owners.pl) = 69f7a1b9d23ae3cb23c5b2e87632588b
MD5 (proof/contour_phase_capture.f90) = 4eae4959181e04ff9411d377d8b9a9df
MD5 (proof/contour_dense.f90) = 006ea4b314ee2390602f9e6e89556ccf
MD5 (proof/contour_float.f90) = 1430af8d279d6b622b3d333a1528425d
MD5 (proof/score_candidates.cpp) = ec9779531338fb00107743f679bcadbe
MD5 (proof/add_checked_access.pl) = 9ad8a541d5f977cdf4283f9c3eb0f085
MD5 (proof/checked_access.inc) = 5fc9b737ee563418574761be46fb334f
MD5 (proof/weak_check.f90) = 684b130b8d1cd3a8182449e9b94db1f4
MD5 (proof/compare_frozen_directions.awk) = 73f4b9b3c7753a86f3a67b63fd70d307
MD5 (contour/frozen-blind.txt) = 9e3e61261e3ab5eaeb968d6c308a6861
MD5 (contour/nodes.bin) = 71f262e7377caf63a9fc9075c145b9f8
MD5 (logs/native401.log) = 10b9827914c5948820c16682356f65fc

No new synthetic controls run. Physical decision limited to this pinned donor, resolution, two contour schedules and local correction budget.

UTC stop 2026-12-02T19:14:32Z
919321a655eaaf70798fe80c3a8ff29e1d2b10c7
MD5 (/Users/horay/ptmp/GRASS/src/para_panel.f90) = f5f4daa0a2a4d041726db809cb61afdb
