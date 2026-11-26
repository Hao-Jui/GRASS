(* NOT RUN here. Dispatcher wall 30 s under the RSS watchdog. *)
$HistoryLength = 0;
path = FileNameJoin[{DirectoryName[DirectoryName[$InputFileName]], "egal_m0_im_budget.wl"}];
source = ReadList[path, HoldComplete[Expression]];
section = Cases[source, HoldPattern[If[SameQ[budgetIdentity, "compression_group"], body_]] :>
  HoldComplete[body], Infinity];
If[Length[section] != 1, Print["COMPRESSION_SECTION_COUNT=", Length[section]]; Exit[2]];
ReleaseHold[First[section]];
