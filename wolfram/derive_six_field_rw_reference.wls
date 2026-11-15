(* W7 independent static reference; reuse the existing areal derivation only,
   no stellar integration. Registered600 s, estimated RSS <2 GiB. *)
$HistoryLength = 0;
If[FileExistsQ[FileNameJoin[{DirectoryName[$InputFileName],"stage","six_field_rw_areal.wl"}]],
  Print["SIX_FIELD_RW_REFERENCE=PASS existing stage reused"];Exit[0]];
SixFieldAudit`exportRW = True;
Get[FileNameJoin[{DirectoryName[$InputFileName],"verify_static_tide_limit.wls"}]];
