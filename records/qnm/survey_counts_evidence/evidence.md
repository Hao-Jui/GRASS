# SLy_HP production m = 0 survey call counts, 2026-12-02

Source a157f97b4795fe1ac91fd6f30b2aa086a2d1d99a. Scratch Release, copied owner panel MD5 f5f4daa0a2a4d041726db809cb61afdb. No original source edits or Git changes. The live rows-only EOS and donor copies were verified before either run (input.md5).

Reproduction from this directory, with the Mac process and swap queries available:
```sh
/bin/zsh baseline-lane.zsh
/bin/zsh instrumented-lane.zsh
rg '^SURVEY_MODE ' baseline/run.log > baseline/modes.txt
rg '^SURVEY_MODE ' instrumented/run.log > instrumented/modes.txt
cmp baseline/modes.txt instrumented/modes.txt
cut -c 1-66,92- baseline/modes.txt > baseline/modes.frequency-nodes.txt
cut -c 1-66,92- instrumented/modes.txt > instrumented/modes.frequency-nodes.txt
cmp baseline/modes.frequency-nodes.txt instrumented/modes.frequency-nodes.txt
/usr/bin/ruby hooks/summarize.rb
```
The first build configuration stopped before compiling because the scratch tree lacked the three EOS builder/converter files named by tests/CMakeLists.txt:45,47,51. They were copied before the successful serial build. No test target was built or run. Both surveys used the warm shoot in survey_time_timed.f90 at SLy_HP 0.100 1.0 2.0 401. The timing-only driver calls were stripped for both executables. The instrumented link substitutes exactly three scratch module objects. run-locked.zsh supplies the PID lock, single-thread environment, process timing and RSS/swap cap.

Both surveys completed with status 0, trial set (12,2), 19 modes and 0 incomplete windows. Survey times 95.120/100.885 s; process walls 96.32/102.02 s. Peak RSS 4,170,858,496/3,920,150,528 bytes, zero swap growth. Warm-shoot output restart streams were byte-identical (cmp exit 0, MD5 c8ee4319143cabb3887925813954373d).

The full SURVEY_MODE rows failed cmp at char 83, line 1. Frequencies (Re and Im) and the two node counts with their original formatting passed cmp (cut -c 1-66,92-). All 19 TT widths differed, with maximum absolute difference 5.684e-17 and maximum relative difference 1.282e-9. The equal restart streams exclude a different warm equilibrium. The numerical origin within the scratch-compiled TT/evaluator path was not isolated. No additional builds or surveys were launched to change this result. The counts below describe the instrumented execution.

## Call records

- tt_calls.tsv has all 23 TT invocations in order, with exact round-trip precision for both frequency components, exact vector identity, anchor, fresh LU count, width and wall time. Vector identities compare all real and imaginary coefficients as in displacement_qnm_mod.f90:217. The mode and keep events in instrumented/run.log record the selected mode and the duplicate refusal at qnm_mode_mod.f90:1337.
- factorisations.tsv has all 33 factorisations in order. For this one donor, selected setup, assembly site and trial set, lambda = i*omega is the operator key. Each row contains the factor's purpose, derivative order requested, LU wall time, count and wall time of inverse applications, KASE order, norms and returned rcond. COUNT_INVERSE in instrumented/run.log gives individual time and KASE for each request. The sum of those individual times was checked against each estimate's aggregate.
- summary.txt gives the checked totals and the four surplus TT call IDs. Raw run.log, run.log.time, run.log.watch, and run.log.exit files are in baseline/ and instrumented/.

## TT accounting

qnm_mode_mod.f90:1273–1283 sets accepted and the corrected step before calling transport_certified_tt. That routine calls TT at displacement_qnm_mod.f90:1854. It can decline to store a non-finite width at :1856 or store the exact root/vector and width at :1857–1859. Final readout matches the key at :214–218 and falls back at :220. The latter consumes a missing or non-finite diagnostic, not a search criterion. miscellaneous_mod.f90:165–168 formats the width. No root accept/reject/refine decision consumes it.

The 18 inline TT calls used 7.910003168 s, with 17 evaluator entries, 14 directional assemblies and zero fresh factors. All 14 computed widths were used in the final list. The 5 final-readout TT calls used 6.166771000 s, with 5 evaluator entries, 5 directional assemblies and 5 fresh factors. 20 calls matched an exact final root/vector. Three near-identical candidates were rejected as duplicates by qnm_mode_mod.f90:1337 (TT IDs 6,7,13). They had the same (Re omega, vector, anchor) as previous TT calls, but differed in the corrected Im omega. They entered the evaluator but were refused before assembly when the requested factor had been overwritten (displacement_qnm_mod.f90:1151–1154). Exact root/vector key retry ID 20 was for mode 6, after ID 11 declined transport before calling the evaluator (displacement_qnm_mod.f90:1825–1827). There was no repeated successful evaluation at either key.

Once per accepted root removes the four surplus measured invocations, 0.000006043 s gross with the successful transported widths preserved. There is no affected certification decision. Literal all-post-certification dispatch removes 7.910003168 s from the certification phase but loses 14 working anchor reuses. The existing unanchored final path would make 14 additional real-frequency LUs (:1221–1228, :1828–1830). Its net wall change and replacement widths were not measured.

The seeded solver searches with expensive checks skipped on nonterminal evaluations (displacement_qnm_mod.f90:1759–1766,:1787–1798), checks the converged root at :1729–1735,:1775–1779 and classifies its metric at :1741–1749. The cost-map seeded driver separately requests the width from its diagnostic readout after a successful root (overtone_roots_timed.f90:222–229,:333–337).

## Condition-estimator accounting

Training jets 9 LUs and 0 estimator inverse applications. Polish is surrogate-only (qnm_mode_mod.f90:1148–1165), so 0 LUs or estimator applications. Final checks 19 LUs, 19 estimates, 179 applications and 6.465216411 s in inverse applications. TT 5 fresh LUs and 0 estimator applications (displacement_qnm_mod.f90:1828–1830). No training-value-only or floor-stencil LU. No repeated exact operator key among all 33 factorizations.

perturbation_grid_mod.f90:1007–1016 enables condition estimation only with an original row assembler and requested rcond. The row-scaled matrix norm is accumulated at :1037–1040. :1058–1067 runs one DLACN2 reverse-communication loop for the inverse norm on the real 2N embedding of that matrix. KASE=1 applies the inverse and KASE=2 the adjoint inverse (:1065,:1230–1233); they are steps of the same 1-norm estimate. The 19 loops requested 5–11 applications each (one 5, five 7, two 9, eleven 11). No factor saw a second estimate. :1068–1073 gates the checked solve on the finite/conditioning tests, and qnm_mode_mod.f90:1222–1226 rejects an unsuccessful check. No test would lose a distinct value from deduplication because there are zero duplicate probes of a completed estimate. Removable repeat work is 0 s.
