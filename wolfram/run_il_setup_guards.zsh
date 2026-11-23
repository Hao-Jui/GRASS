#!/bin/zsh
set -euo pipefail

script_dir=${0:A:h}
watchdog="$HOME/ptmp/Formosa/developer/wolfram_run.sh"
# The Formosa watchdog launches /Applications/Wolfram.app/Contents/MacOS/wolframscript.
if [[ ! -x "$watchdog" ]]; then
  print -u2 -r -- "Wolfram watchdog unavailable: $watchdog"
  exit 2
fi
if ! wall_limit=$(command -v gtimeout || command -v timeout); then
  print -u2 -r -- 'GNU timeout required for the 120 s Wolfram wall limit'
  exit 2
fi

lock=/tmp/GRASS-suite.lock.d
while ! mkdir "$lock" 2>/dev/null; do
  owner=$(cat "$lock/pid" 2>/dev/null || true)
  if [[ "$owner" == <1-> ]] && ! kill -0 "$owner" 2>/dev/null; then
    reclaim="$lock/reclaim"
    if mkdir "$reclaim" 2>/dev/null; then
      if [[ $(cat "$lock/pid" 2>/dev/null || true) == "$owner" ]] && ! kill -0 "$owner" 2>/dev/null; then
        rm -f "$lock/pid"
        rmdir "$reclaim" "$lock" 2>/dev/null || true
      else
        rmdir "$reclaim"
      fi
    fi
  fi
  sleep 3
done
log=''
driver=''
cleanup() {
  if [[ -n "$log" ]]; then rm -f "$log"; fi
  if [[ -n "$driver" ]]; then rm -f "$driver"; fi
  rm -f "$lock/pid"
  rmdir "$lock"
}
trap cleanup EXIT
trap 'exit 130' INT
trap 'exit 143' TERM
print -r -- $$ > "$lock/pid"
log=$(mktemp -t grass-il-setup)
driver=$(mktemp -t grass-il-setup-driver)
cat > "$driver" <<'WOLFRAM'
$HistoryLength = 0;

If[Length[$ScriptCommandLine] =!= 3, Print["IL_SETUP_IDENTITY=FAIL expected source directory and proof"]; Exit[2]];
{root, proof} = Rest[$ScriptCommandLine];
manifest = <|
  "egal_il_setup_guards.wl" -> {"ilOutgoingTransform", "ilJetProduct", "ilFourierJets", "ilDegreeAtMost",
    "ilMetricUnitJets", "ilFluidJetDegrees", "ilVacuumFit", "ilVacuumDegree", "ilCodedInverse", "ilFluidForce",
    "ilResponseDegrees", "ilSamplePoleForm", "ilSourcePoleForm", "ilWeakPoleForm"}
|>;

(* Resolve every held definition before releasing any of them. *)
resolved = {};
valid = True;
KeyValueMap[Function[{file, keys},
  path = FileNameJoin[{root, file}];
  definitions = If[FileExistsQ[path], Quiet[Check[ReadList[path, HoldComplete[Expression]], {}]], {}];
  Do[
    matches = With[{head = Symbol[key]}, Cases[definitions,
      definition : HoldPattern[HoldComplete[Verbatim[SetDelayed][head[___], _]]] :> definition]];
    If[Length[matches] === 1, AppendTo[resolved, First[matches]],
      Print["IL_SETUP_IMPORT=FAIL file=", file, " key=", key, " count=", Length[matches]];
      valid = False],
    {key, keys}]], manifest];
If[!TrueQ[valid], Exit[2]];
ReleaseHold /@ resolved;
Print["IL_SETUP_IMPORT=PASS"];

prefix = Switch[proof, "vacuum", "IL_VACUUM_DEGREE", "source", "IL_SOURCE_POLE_FORM",
  "weak", "IL_WEAK_POLE_FORM", _, Print["IL_SETUP_IDENTITY=FAIL unknown proof ", proof]; Exit[2]];
checks = Check[Switch[proof, "vacuum", ilVacuumDegree[], "source", ilSourcePoleForm[], "weak", ilWeakPoleForm[]],
  $Failed];
If[AssociationQ[checks], KeyValueMap[Print[prefix, " ", #1, "=", If[TrueQ[#2], "PASS", "FAIL"]]&, checks]];
If[AssociationQ[checks] && Length[checks] > 0 && AllTrue[Values[checks], TrueQ],
  Print[prefix, "=PASS"]; Exit[0], Print[prefix, "=FAIL"]; Exit[1]];
WOLFRAM

export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
/usr/sbin/sysctl vm.swapusage
recent_jetsam=(/Library/Logs/DiagnosticReports/JetsamEvent-*.ips(N.om[1,3]))
if (( ${#recent_jetsam} > 0 )); then /bin/ls -lt "${recent_jetsam[@]}"; fi

checks=(vacuum source weak)
markers=(IL_VACUUM_DEGREE IL_SOURCE_POLE_FORM IL_WEAK_POLE_FORM)
failed=0
for i in {1..3}; do
  proof=${checks[i]}
  marker=${markers[i]}
  print -r -- "Wolfram $proof: estimated peak <1.5 GiB, cap 2 GiB, wall 120 s"
  run_code=0
  /usr/bin/time -l "$wall_limit" -s KILL 120s "$watchdog" -m 2 \
    "$driver" "$script_dir" "$proof" > "$log" 2>&1 || run_code=$?
  cat "$log"
  if /usr/bin/grep -Fq 'LICENSE-BLOCKED' "$log"; then exit 1; fi
  if /usr/bin/grep -Fq 'IL_SETUP_IMPORT=FAIL ' "$log"; then exit 1; fi
  if (( run_code != 0 )) || ! /usr/bin/grep -Fxq "$marker=PASS" "$log"; then
    print -u2 -r -- "Wolfram $proof failed (exit $run_code or missing exact $marker=PASS)"
    failed=1
  fi
done
exit "$failed"
