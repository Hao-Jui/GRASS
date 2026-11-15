(* W3: independent full-tensor covariant Euler check, reusing the existing
   SF/canonical/direct-Euler discriminator. Estimate <1 GiB; registered600 s.
   All six amplitudes nonzero; flat/curved backgrounds, m=2,3,4,5. *)
$HistoryLength = 0;
SixFieldAudit`fullTensor = True;
Get[FileNameJoin[{DirectoryName[$InputFileName],"verify_sf_velocity_discriminator.wls"}]];
If[!TrueQ[fullSixFieldAudit] || failures != 0,
  Print["SIX_FIELD_COVARIANT_EULER=FAIL"];Exit[1]];
Clear[SixFieldAudit`fullTensor];
Print["SIX_FIELD_COVARIANT_EULER=PASS"];
ClearSystemCache[];
